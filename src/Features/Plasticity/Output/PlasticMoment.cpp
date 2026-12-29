// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticMoment.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/PreProcessorMacros.h"
#include "Core/Common/Real.h"
#include "Core/Common/Unit.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/Quadrature.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Output/EnergyQuadrature.h"
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <array>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <optional>
#include <string_view>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::kernels {

namespace {

constexpr std::string_view PlasticMomentName = "plastic_moment";
// the moment of the faults, if the run has the energies of faults (see dr::output::FaultEnergies)
constexpr std::string_view SeismicMomentName = "seismic_moment";

// (the energy output prints it in a block of its own, with its equivalent magnitude and its share
// of the total moment, see printEnergies(); so its descriptor carries no label)
constexpr std::array PlasticMomentDescriptors{
    model::EnergyDescriptor{.name = PlasticMomentName,
                            .unit = model::EnergyUnit::Moment,
                            .group = {},
                            .groupLabel = {},
                            .shortLabel = {}},
};
static_assert(model::detail::descriptorsWellFormed(PlasticMomentDescriptors),
              "energy descriptors must be named, unique, and grouped consistently");

/// Adds the plastic moment of the cells of `layer`, which compute in the configuration `Cfg`; for
/// the `simulationCount` simulations of the run, which the copies of the cells hold.
template <typename Cfg>
void addPlasticMoment(const LTS::Layer& layer,
                      const seissol::geometry::MeshReader& mesh,
                      const std::vector<Element>& elements,
                      const std::vector<Vertex>& vertices,
                      std::size_t simulationCount,
                      writer::EnergiesStorage& energies) {
  using real = Real<Cfg>;
  constexpr auto Variant = configIdOf<Cfg>();
  constexpr auto SimCount = Cfg::NumSimulations;

  constexpr auto QuadPolyDegree = Cfg::ConvergenceOrder + 1;
  constexpr auto NumQuadraturePointsTet = QuadPolyDegree * QuadPolyDegree * QuadPolyDegree;

  const auto quadratureTet = seissol::quadrature::simplexRule<3>(QuadPolyDegree);
  const auto& quadratureWeightsTet = quadratureTet.second;

  const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* materialData = layer.var<LTS::MaterialData>(Cfg());
  const auto* pstrainData = layer.var<LTSPlasticity::PStrain>(Cfg());
  // where the material varies inside a cell, the plastic strain is weighted with the shear modulus
  // at each point of the quadrature, which the energies are integrated at as well
  const auto* nodalMaterialData =
      NodalMaterial<Cfg> ? layer.var<LTS::NodalMaterialData>(Cfg()) : nullptr;
  const auto energyQuadrature = NodalMaterial<Cfg>
                                    ? std::optional<writer::EnergyQuadrature<Cfg>>(std::in_place)
                                    : std::nullopt;

  // the fused simulations of all copies; the copy c holds the simulations from c * SimCount on
  const auto copyCount = (simulationCount + SimCount - 1) / SimCount;
  const auto allCount = copyCount * SimCount;

  std::vector<double> localPlasticMomentData(allCount);
  auto* localPlasticMoment = localPlasticMomentData.data();

#if !NVHPC_AVOID_OMP
#pragma omp parallel for schedule(static) reduction(+ : localPlasticMoment[ : allCount])           \
    shared(elements, vertices, quadratureWeightsTet)
#endif
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    if (secondaryInformation[cell].duplicate > 0) {
      // skip duplicate cells
      continue;
    }
    if (cellInformation[cell].spongeEnabled) {
      // what yields in the sponge is no part of the event
      continue;
    }
    const auto elementId = secondaryInformation[cell].meshId;
    const double volume = MeshTools::volume(elements[elementId], vertices);
    const auto offset = secondaryInformation[cell].copyId * SimCount;

    // the layer holds materials of exactly this type
    // NOLINTNEXTLINE(bugprone-pointer-arithmetic-on-polymorphic-object)
    const auto& material = materialData[cell];

    // Needed to weight the integral. A curved cell weighs every point of the quadrature with the
    // Jacobian determinant there instead.
    auto jacobiDet = 6 * volume;
    std::array<double, NumQuadraturePointsTet> jacobians{};
    jacobians.fill(1.0);
    if (mesh.geometryOrder() > 1) {
      const auto transform = seissol::geometry::cellTransformOf(elementId, mesh);
      for (std::size_t qp = 0; qp < NumQuadraturePointsTet; ++qp) {
        jacobians[qp] =
            std::abs(transform
                         ->refToSpaceJacobian(Eigen::Vector3d(quadratureTet.first[qp][0],
                                                              quadratureTet.first[qp][1],
                                                              quadratureTet.first[qp][2]))
                         .determinant());
      }
      jacobiDet = 1.0;
    }

    // plastic moment
    const real* pstrainCell = pstrainData[cell];
    const double mu = material.getMuBar();
    const bool pointwise = nodalMaterialData != nullptr;
    std::array<double, NumQuadraturePointsTet> shearModulus{};
    if (pointwise && energyQuadrature.has_value()) {
      static_assert(writer::EnergyQuadrature<Cfg>::Points == NumQuadraturePointsTet);
      for (std::size_t qp = 0; qp < NumQuadraturePointsTet; ++qp) {
        shearModulus[qp] = energyQuadrature->materialAt(nodalMaterialData[cell], qp).getMuBar();
      }
    }

    // integrating over all collocation points suffices
    const real* __restrict qEta = &pstrainCell[tensor::QStressNodal<Cfg>::size()];

    alignas(Alignment) double qEtaQuad[tensor::QEtaNodalProject<Cfg>::size()]{};

    runtime::kernel::plProject krnl;
    krnl.QEtaNodal = runtime::init::QEtaNodal::view(Variant, qEta);
    krnl.QEtaNodalProject = runtime::init::QEtaNodalProject::view(Variant, qEtaQuad);
    krnl.execute(Variant);

    // go through the view: QEtaNodalProject is padded (at order 6, its 343 points take up 344
    // entries), and for fused simulations the simulation index leads and may be padded as well
    static_assert(tensor::QEtaNodalProject<Cfg>::Shape[multisim::BasisDim<Cfg>] ==
                  NumQuadraturePointsTet);
    auto qEtaQuadView = init::QEtaNodalProject<Cfg>::view::create(qEtaQuad);
    for (size_t sim = 0; sim < SimCount; ++sim) {
      const auto qEtaQuadSim = multisim::simtensor<Cfg>(qEtaQuadView, sim);
      double pMoment = 0;
      for (size_t qp = 0; qp < NumQuadraturePointsTet; ++qp) {
        pMoment += quadratureWeightsTet[qp] * jacobians[qp] * qEtaQuadSim(qp) *
                   (pointwise ? shearModulus[qp] : 1.0);
      }
      localPlasticMoment[offset + sim] += (pointwise ? 1.0 : mu) * jacobiDet * pMoment;
    }
  }

  // the fused simulations past the last simulation of the run only fill up the last copy
  for (std::size_t sim = 0; sim < simulationCount; ++sim) {
    energies.energy(PlasticMomentName, sim) += localPlasticMoment[sim];
  }
}

} // namespace

PlasticMoment::PlasticMoment(LTS::Storage& cells, const geometry::MeshReader& mesh, bool enabled)
    : cells_(cells), mesh_(mesh), enabled_(enabled) {}

void PlasticMoment::addEnergies(writer::EnergiesStorage& energies, std::size_t simulationCount) {
  simulationCount_ = simulationCount;
  for (const auto& descriptor : PlasticMomentDescriptors) {
    energies.addEnergy(descriptor);
  }
}

void PlasticMoment::addHostData(initializer::HostData& hostData) {
  hostData.add<LTSPlasticity::PStrain>(cells_);
}

void PlasticMoment::computeEnergies(writer::EnergiesStorage& energies, bool volume) {
  if (!enabled_ || !volume) {
    return;
  }
  for (const auto& layer : cells_.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      addPlasticMoment<decltype(cfg)>(
          layer, mesh_, mesh_.getElements(), mesh_.getVertices(), simulationCount_, energies);
    });
  }
}

void PlasticMoment::printEnergies(const writer::EnergiesStorage& energies,
                                  std::size_t sim,
                                  const writer::EnergyPrinting& printing,
                                  bool volume) const {
  if (!volume) {
    return;
  }
  const auto plasticMoment = energies.energy(PlasticMomentName, sim);
  if (std::abs(plasticMoment) > 1.e-20) {
    const auto seismicMoment =
        energies.has(SeismicMomentName) ? energies.energy(SeismicMomentName, sim) : 0.0;
    const auto ratioPlasticMoment = 100.0 * plasticMoment / (plasticMoment + seismicMoment);
    logInfo() << std::setprecision(printing.precision) << printing.prefix.c_str()
              << "Plastic moment:"
              << UnitMoment.formatScientific(plasticMoment, {}, printing.precision).c_str()
              << ", equivalent Mw:" << 2.0 / 3.0 * std::log10(plasticMoment) - 6.07
              << ", of total moment:" << ratioPlasticMoment << "%";
  }
}

} // namespace seissol::kernels
