// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "EnergyOutput.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/PreProcessorMacros.h"
#include "Core/Common/Real.h"
#include "Core/Common/RunId.h"
#include "Core/Common/Unit.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/IO/Writer/File/RunFiles.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Modules/Modules.h"
#include "Core/Numerical/ExactSum.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/Energies.h"
#include "WavePropagation/Output/EnergyQuadrature.h"
#include "WavePropagation/Output/SurfaceQuadrature.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Energy.h" // IWYU pragma: keep
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <optional>
#include <ostream>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::writer {

namespace {

// The energy of the free surfaces with gravity, which does not come from the EnergyCompute
// specialization of a material; the features add theirs (EnergyContribution). The momentum triple
// is printed by a bespoke block in printEnergies, so its descriptors carry no label.
constexpr std::string_view GravitationalPotentialEnergy = "gravitational_potential_energy";

constexpr std::array GlobalEnergies{
    model::EnergyDescriptor{.name = GravitationalPotentialEnergy,
                            .unit = model::EnergyUnit::Energy,
                            .group = "gravitational",
                            .groupLabel = "Gravitational potential energy:",
                            .shortLabel = {}},
};
static_assert(model::detail::descriptorsWellFormed(GlobalEnergies),
              "energy descriptors must be named, unique, and grouped consistently");

// The cells of the sponge lose their waves on purpose. Their energies are therefore quantities of
// their own, behind this name, and the others are those of the medium (see docs/sponge.rst).
constexpr std::string_view Sponge = "sponge";

constexpr std::array MomentumComponents{
    std::string_view{"momentumX"}, std::string_view{"momentumY"}, std::string_view{"momentumZ"}};

/// How many values the second moments of what a cell of the configuration `Cfg` transports take,
/// weighted with its column `WeightColumn` (model::EnergyWeightColumn); one, unused, where the
/// material of the configuration names no such column.
template <typename Cfg, std::size_t WeightColumn>
constexpr std::size_t WeightedMomentSize = [] {
  if constexpr (WeightColumn == model::NoEnergyWeight) {
    return std::size_t{1};
  } else {
    return std::size_t{tensor::momentQQweighted<Cfg>::size()};
  }
}();

/// The second moments of what a cell of the configuration `Cfg` transports (`transported`),
/// weighted with its column `WeightColumn`: momentQQweighted(I, J) == \int_{T_ref} w I_I I_J, with
/// w the column, per fused simulation. The kernel integrates them exactly.
template <typename Cfg, std::size_t WeightColumn>
void computeWeightedMoments(const Real<Cfg>* transported,
                            double (&weighted)[WeightedMomentSize<Cfg, WeightColumn>]) {
  alignas(Alignment) double weightData[tensor::energyWeight<Cfg>::size()]{};
  auto weightView = init::energyWeight<Cfg>::view::create(weightData);
  const auto transportedView = init::I<Cfg>::view::create(transported);
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    auto weightSub = multisim::simtensor<Cfg>(weightView, sim);
    const auto transportedSub = multisim::simtensor<Cfg>(transportedView, sim);
    for (std::size_t basis = 0; basis < weightSub.shape(0); ++basis) {
      weightSub(basis) = transportedSub(basis, WeightColumn);
    }
  }
  kernel::momentQQweightedCompute<Cfg> krnl;
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  krnl.momentQQweighted = weighted;
  krnl.energyWeight = weightData;
  krnl.I = transported;
  krnl.execute();
}

/// The view of the weighted second moments of computeWeightedMoments.
template <typename Cfg>
auto weightedMomentView(double* weighted) {
  return init::momentQQweighted<Cfg>::view::create(weighted);
}

/// Adds the energies of the cells of `layer`, which compute in the configuration `Cfg`; for the
/// `simulationCount` simulations of the run, which the copies of the cells hold. `sponge` says
/// whether the run has one.
template <typename Cfg>
void addVolumeEnergies(const LTS::Layer& layer,
                       const BoundaryFacesOfLayer<Cfg>& boundaryFaces,
                       const seissol::geometry::MeshReader& mesh,
                       const std::vector<Element>& elements,
                       const std::vector<Vertex>& vertices,
                       double g,
                       std::size_t simulationCount,
                       bool sponge,
                       EnergiesStorage& energies) {
  using real = Real<Cfg>;
  using MaterialT = model::MaterialOf<Cfg>;
  using EnergyComputeT = model::EnergyCompute<MaterialT>;
  constexpr auto Variant = configIdOf<Cfg>();
  constexpr auto SimCount = Cfg::NumSimulations;

  // Note: Default(none) is not possible, clang requires data sharing attribute for g, gcc forbids
  // it
  const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
  const auto* cellInformationData = layer.var<LTS::CellInformation>();
  const auto* surfaceSlots = layer.var<LTS::SurfaceSlots>();
  const auto* materialData = layer.var<LTS::MaterialData>(Cfg());
  const auto* boundarySlots = layer.var<LTS::BoundarySlots>();
  const auto* dofsData = layer.var<LTS::Dofs>(Cfg());
  const auto* energyData = layer.var<LTS::EnergyData>(Cfg());
  // the material as the solver keeps it, with which a damaged cell forms what it transports
  [[maybe_unused]] const auto* localIntegrationData = layer.var<LTS::LocalIntegration>(Cfg());
  // only allocated for materials with anelastic variables
  const auto* dofsAneData = layer.var<LTS::DofsAne>(Cfg());
  // only where the material may vary inside a cell, whose energies are integrated point by point
  const auto* nodalMaterialData =
      NodalMaterial<Cfg> ? layer.var<LTS::NodalMaterialData>(Cfg()) : nullptr;
  const auto energyQuadrature =
      NodalMaterial<Cfg> ? std::optional<EnergyQuadrature<Cfg>>(std::in_place) : std::nullopt;
  // only where a face of a cell may be curved
  const auto surfaceQuadrature =
      Curvilinear<Cfg> ? std::optional<SurfaceQuadrature<Cfg>>(std::in_place) : std::nullopt;
  // the points of that quadrature, where a curved cell takes its Jacobian determinant
  const auto quadratureTet = seissol::quadrature::simplexRule<3>(Cfg::ConvergenceOrder + 1);

  constexpr auto EnergyCountSingle = EnergyComputeT::EnergyCount;

  // the fused simulations of all copies; the copy c holds the simulations from c * SimCount on
  const auto copyCount = (simulationCount + SimCount - 1) / SimCount;
  const auto simulationsPerPart = copyCount * SimCount;
  // all of them for the medium first, and then all for the sponge, if there is one
  const std::size_t partCount = sponge ? 2 : 1;
  const auto allCount = partCount * simulationsPerPart;
  const auto energyCount = EnergyCountSingle * allCount;

  numerical::ThreadSums energySums(energyCount);
  numerical::ThreadSums gravitationalPotentialEnergySums(allCount);

#if !NVHPC_AVOID_OMP
#pragma omp parallel for schedule(static)                                                          \
    shared(elements, vertices, energySums, gravitationalPotentialEnergySums)
#endif
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    if (secondaryInformation[cell].duplicate > 0) {
      // skip duplicate cells
      continue;
    }
    auto& energyValues = energySums.own();
    auto& localGravitationalPotentialEnergy = gravitationalPotentialEnergySums.own();
    const auto elementId = secondaryInformation[cell].meshId;
    const double volume = MeshTools::volume(elements[elementId], vertices);

    // the layer holds materials of exactly this type
    // NOLINTNEXTLINE(bugprone-pointer-arithmetic-on-polymorphic-object)
    const auto& material = materialData[cell];
    const auto& cellInformation = cellInformationData[cell];
    const auto offset = secondaryInformation[cell].copyId * SimCount +
                        (cellInformation.spongeEnabled ? simulationsPerPart : 0);

    // Needed to weight the integral. A curved cell weighs every point of the quadrature with the
    // Jacobian determinant there instead; its material varies inside it, so it takes the path of
    // such a material below. Only a configuration that computes curved cells takes their map (its
    // cells take that path); another one computes every cell as the straight one of its vertices,
    // also in a mesh of a higher order.
    const bool curved = MayBeCurved<Cfg> && mesh.geometryOrder() > 1;
    auto jacobiDet = 6 * volume;
    std::array<double, EnergyQuadrature<Cfg>::Points> jacobians{};
    jacobians.fill(1.0);
    if (curved) {
      const auto transform = seissol::geometry::cellTransformOf(elementId, mesh);
      for (std::size_t qp = 0; qp < jacobians.size(); ++qp) {
        jacobians[qp] =
            std::abs(transform
                         ->refToSpaceJacobian(Eigen::Vector3d(quadratureTet.first[qp][0],
                                                              quadratureTet.first[qp][1],
                                                              quadratureTet.first[qp][2]))
                         .determinant());
      }
      jacobiDet = 1.0;
    }

    // what the cell transports, of which the energies are taken: its state, where the flux of the
    // solver is linear; what a damaged cell transports is a function of its state -- the stress
    // above all -- and its material
    const real* transported = dofsData[cell];
    [[maybe_unused]] alignas(Alignment) real transportedData[tensor::I<Cfg>::size()];
    if constexpr (kernels::TransportsMoreThanState<Cfg>) {
      kernels::Time<Cfg>::stateToTransport(
          dofsData[cell], localIntegrationData[cell].specific, transportedData);
      transported = transportedData;
    }

    // For a material that does not vary, the moments below give what the quadrature does. A damaged
    // cell takes them then, for the one moment that the quadrature does not integrate exactly at
    // every order.
    const bool pointwise =
        nodalMaterialData != nullptr && energyQuadrature.has_value() &&
        (!NodalParameters<Cfg> || curved || energyQuadrature->varies(nodalMaterialData[cell]));
    if (pointwise) {
      // (only a configuration whose material may vary inside a cell has these)
      if constexpr (NodalMaterial<Cfg>) {
        using Samples = std::array<MaterialT, LTS::MaterialNodes<Cfg>>;
        std::conditional_t<NodalParameters<Cfg>, Samples, const Samples&> samples =
            nodalMaterialData[cell];
        if constexpr (NodalParameters<Cfg>) {
          // its solver takes the density of the cell at every point
          for (auto& sample : samples) {
            sample.rho = material.rho;
          }
        }
        std::array<double, EnergyQuadrature<Cfg>::Points> shearModulus{};
        const auto values =
            energyQuadrature->energies(samples,
                                       transported,
                                       dofsAneData != nullptr ? dofsAneData[cell] : nullptr,
                                       shearModulus,
                                       jacobians);
        for (std::size_t i = 0; i < values.size(); ++i) {
          energyValues[EnergyCountSingle * offset + i] += jacobiDet * values[i];
        }
      }
    } else {
      // The moments, and what follows from them, are in double precision in every
      // configuration: an energy can be small against the terms it is the sum of.
      alignas(Alignment) double linData[tensor::momentQ<Cfg>::size()];
      auto lin = init::momentQ<Cfg>::view::create(linData);
      // cell integral of what the cell transports: momentQ(0, J) == \int_{T_ref} I_J
      runtime::kernel::momentQCompute krnl;
      krnl.momentQ = runtime::init::momentQ::view(Variant, linData);
      krnl.I = runtime::init::I::view(Variant, transported);
      krnl.execute(Variant);

      alignas(Alignment) double quadData[tensor::momentQQ<Cfg>::size()];
      auto quad = init::momentQQ<Cfg>::view::create(quadData);
      // its second moments: momentQQ(I, J) == \int_{T_ref} I_I I_J
      runtime::kernel::momentQQCompute krnl2;
      krnl2.momentQQ = runtime::init::momentQQ::view(Variant, quadData);
      krnl2.I = runtime::init::I::view(Variant, transported);
      krnl2.execute(Variant);

      // and, for a material that names a column of what a cell transports to weigh them with,
      // the second moments with that column as the weight:
      // momentQQweighted(I, J) == \int_{T_ref} w I_I I_J
      constexpr auto WeightColumn = model::EnergyWeightColumn<EnergyComputeT>::Value;
      [[maybe_unused]] alignas(
          Alignment) double weightedData[WeightedMomentSize<Cfg, WeightColumn>];
      if constexpr (WeightColumn != model::NoEnergyWeight) {
        computeWeightedMoments<Cfg, WeightColumn>(transported, weightedData);
      }

      const auto moments = EnergyComputeT::template computeMoments<Cfg>(
          dofsData[cell], dofsAneData != nullptr ? dofsAneData[cell] : nullptr);

      for (size_t sim = 0; sim < SimCount; sim++) {

        const auto linSub = multisim::simtensor<Cfg>(lin, sim);
        const auto quadSub = multisim::simtensor<Cfg>(quad, sim);

        // the material is constant over the cell; one that varies inside it is integrated point
        // by point above
        // (not in a lambda: NVHPC 24.9 takes the address of the captured pointer `energyData` for
        // the pointer then)
        std::array<double, EnergyCountSingle> localValues{};
        if constexpr (WeightColumn != model::NoEnergyWeight) {
          const auto weighted = weightedMomentView<Cfg>(weightedData);
          const auto weightedSub = multisim::simtensor<Cfg>(weighted, sim);
          localValues = EnergyComputeT::template computeEnergies<Cfg>(
              material, energyData[cell], linSub, quadSub, weightedSub, moments, sim);
        } else {
          localValues = EnergyComputeT::template computeEnergies<Cfg>(
              material, energyData[cell], linSub, quadSub, moments, sim);
        }

        for (std::size_t i = 0; i < localValues.size(); ++i) {
          energyValues[localValues.size() * (offset + sim) + i] += jacobiDet * localValues[i];
        }
      }
    }

    constexpr auto UIdx = MaterialT::VelocityOffset;

    // Compute the gravitational potential energy
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation.faceTypes[face] != FaceType::FreeSurfaceGravity) {
        continue;
      }

      // the density the boundary condition reads, which is the cell's also where the material
      // varies inside it
      const auto rho = material.getDensity();

      if constexpr (Curvilinear<Cfg>) {
        const auto squared = surfaceQuadrature->squaredNormalDisplacement(
            *seissol::geometry::faceTransformOf(elementId, face, mesh),
            boundaryFaces.displacements[surfaceSlots[cell][face]]);
        for (std::size_t sim = 0; sim < SimCount; ++sim) {
          localGravitationalPotentialEnergy[offset + sim] += 0.5 * rho * g * squared[sim];
        }
        continue;
      }

      // Displacements are stored in face-aligned coordinate system.
      // We need to rotate it to the global coordinate system.
      const auto& boundaryFace = boundaryFaces.gravity[boundarySlots[cell][face]];
      auto tinv = init::Tinv<Cfg>::view::create(boundaryFace.dataTinv);
      alignas(Alignment)
          real rotateDisplacementToFaceNormalData[init::displacementRotationMatrix<Cfg>::Size];

      auto rotateDisplacementToFaceNormal =
          init::displacementRotationMatrix<Cfg>::view::create(rotateDisplacementToFaceNormalData);
      for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 3; ++j) {
          rotateDisplacementToFaceNormal(i, j) = tinv(i + UIdx, j + UIdx);
        }
      }

      const auto* curFaceDisplacementsData = boundaryFaces.displacements[surfaceSlots[cell][face]];

      // See for example (Saito, Tsunami generation and propagation, 2019) section 3.2.3 for
      // derivation.
      //
      // The rotation into the global frame has to happen *before* squaring, hence the
      // two-step approach: the kernel produces the modal coefficients of the rotated
      // displacement, and the quadratic form against M2 is evaluated here.

      alignas(Alignment) std::array<double, tensor::faceDisplacementSquared<Cfg>::Size>
          faceDisplacementSquared{};
      {
        runtime::kernel::faceDisplacementSquaredCompute evalKrnl;
        evalKrnl.rotatedFaceDisplacement =
            runtime::init::rotatedFaceDisplacement::view(Variant, curFaceDisplacementsData);
        evalKrnl.faceDisplacementSquared =
            runtime::init::faceDisplacementSquared::view(Variant, faceDisplacementSquared.data());
        evalKrnl.displacementRotationMatrix = runtime::init::displacementRotationMatrix::view(
            Variant, rotateDisplacementToFaceNormalData);
        evalKrnl.execute(Variant);
      }

      const auto squaredViewFused =
          init::faceDisplacementSquared<Cfg>::view::create(faceDisplacementSquared.data());

      const auto surface = MeshTools::surface(elements[elementId], face, vertices);

      for (size_t sim = 0; sim < SimCount; sim++) {
        const auto squaredView = multisim::simtensor<Cfg>(squaredViewFused, sim);

        // contains an elided 0.5 * 2.0 (1/2 due to energy; 2 due to surface)
        localGravitationalPotentialEnergy[offset + sim] += rho * g * surface * squaredView(0);
      }
    }
  }

  // the fused simulations past the last simulation of the run only fill up the last copy
  for (std::size_t part = 0; part < partCount; ++part) {
    const auto nameOf = [&](std::string_view name) {
      return part == 0 ? std::string(name) : EnergiesStorage::nameInPart(Sponge, name);
    };
    for (std::size_t sim = 0; sim < simulationCount; ++sim) {
      const auto local = part * simulationsPerPart + sim;
      for (std::size_t i = 0; i < EnergyComputeT::EnergyCount; ++i) {
        energies.add(nameOf(EnergyComputeT::Energies[i].name),
                     sim,
                     energySums.total(local * EnergyComputeT::EnergyCount + i));
      }

      energies.add(
          nameOf(GravitationalPotentialEnergy), sim, gravitationalPotentialEnergySums.total(local));
    }
  }
}

} // namespace

void EnergyOutput::init(const seissol::geometry::MeshReader& newMeshReader,
                        const LTS::Storage& newStorage,
                        const std::string& outputFileNamePrefix,
                        const seissol::initializer::parameters::EnergyOutputParameters& parameters,
                        const std::vector<EnergyContribution*>& contributions) {
  if (parameters.interval > 0) {
    isEnabled_ = true;
  } else {
    return;
  }
  const auto rank = Mpi::mpi.rank();
  logInfo() << "Initializing energy output.";

  isFileOutputEnabled_ = rank == 0;
  isTerminalOutputEnabled_ = parameters.terminalOutput && (rank == 0);
  terminalPrecision_ = parameters.terminalPrecision;
  computeVolumeEnergiesEveryOutput_ = parameters.computeVolumeEnergiesEveryOutput;
  outputFileName_ = outputFileNamePrefix + "-energy.csv";

  meshReader_ = &newMeshReader;
  ltsStorage_ = &newStorage;
  contributions_ = contributions;

  // the unknowns of the cells and the displacements of the free surfaces with gravity, and what
  // the features read, e.g. the friction energies
  auto& engine = seissolInstance_.engine();
  hostData_.add<LTS::Dofs>(engine.ltsStorage())
      .add<LTS::DofsAne>(engine.ltsStorage())
      .add<SurfaceLTS::DisplacementDofs>(engine.surfaceStorage());
  for (auto* contribution : contributions_) {
    contribution->addHostData(hostData_);
  }

  seissolInstance_.modules().registerHook(*this, ModuleHook::SimulationStart);
  seissolInstance_.modules().registerHook(*this, ModuleHook::SynchronizationPoint);
  setSyncInterval(parameters.interval);

  // Every rank registers the same energies, in the same order: those of the free surfaces, those
  // of the features, and those of the materials of the configurations the run has, each once, also
  // when several of these configurations share a material.
  const auto configs = ltsStorage_->configs();
  // the energies of every simulation of the run
  simulationCount_ = seissolInstance_.engine().simulationSettings().simulationCount;

  energiesStorage_.setSimcount(simulationCount_);

  const auto addVolumeEnergy = [&](const model::EnergyDescriptor& descriptor) {
    energiesStorage_.addEnergy(descriptor);
    if (seissolInstance_.parameters().sponge.enabled()) {
      energiesStorage_.addEnergyInPart(Sponge, descriptor);
    }
  };
  for (const auto& descriptor : GlobalEnergies) {
    addVolumeEnergy(descriptor);
  }
  for (auto* contribution : contributions_) {
    contribution->addEnergies(energiesStorage_, simulationCount_);
  }

  for (const auto config : configs) {
    dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      for (const auto& descriptor : model::EnergyCompute<model::MaterialOf<Cfg>>::Energies) {
        if (!energiesStorage_.has(descriptor.name)) {
          addVolumeEnergy(descriptor);
        }
      }
    });
  }
}

void EnergyOutput::processSyncPoint(double time) {
  assert(isEnabled_);
  logInfo() << "Writing energy output at time" << time;

  seissolInstance_.engine().dofSync().syncDofs(time);

  computeEnergies();
  energiesStorage_.sumOverRanks();
  for (auto* contribution : contributions_) {
    contribution->energiesSummed(energiesStorage_, time);
  }
  if (isTerminalOutputEnabled_) {
    printEnergies();
  }
  checkEnergies(time);
  // a feature may stop the run, e.g. once its faults are at rest (each decides on all ranks)
  bool stop = false;
  for (auto* contribution : contributions_) {
    stop = contribution->mayStop() || stop;
  }
  if (stop) {
    seissolInstance_.simulator().abort();
  }

  if (isFileOutputEnabled_) {
    writeEnergies(time);
  }
  ++outputId_;
  logInfo() << "Writing energy output at time" << time << "Done.";
}

void EnergyOutput::simulationStart(std::optional<double> checkpointTime) {
  if (isFileOutputEnabled_) {
    // a run resuming from a checkpoint keeps the energies up to it, as the other outputs do
    seissolInstance_.writtenFiles().add(outputFileName_,
                                        "energy",
                                        checkpointTime.has_value() ? io::EarlierFile::BackedUp
                                                                   : io::EarlierFile::Replaced);
    if (checkpointTime.has_value()) {
      io::writer::file::backUpFile(outputFileName_, seissolInstance_.backupTimeStamp());
    }
    std::size_t nameWidth = 0;
    for (const auto& descriptor : energiesStorage_.descriptors()) {
      nameWidth = std::max(nameWidth, descriptor.name.size());
    }
    table_.emplace("energy");
    table_->addColumn<double>("time");
    table_->addTextColumn("variable", nameWidth);
    table_->addColumn<std::uint64_t>("simulation_index");
    table_->addColumn<double>("measurement");
    table_->addTextColumn("runId", RunIdLength);
  }
  syncPoint(checkpointTime.value_or(0));
}

EnergyOutput::~EnergyOutput() = default;

void EnergyOutput::computeVolumeEnergies() {
  const std::vector<Element>& elements = meshReader_->getElements();
  const std::vector<Vertex>& vertices = meshReader_->getVertices();

  const auto g = seissolInstance_.parameters().wavePropagation.gravitationalAcceleration;
  const bool sponge = seissolInstance_.parameters().sponge.enabled();

  // the faces of the free surface with gravity, whose displacements hold energy
  auto& engine = seissolInstance_.engine();
  for (const auto& layer : ltsStorage_->leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      auto boundaryFaces = Boundary::facesOfLayer<Cfg>(
          engine.boundaryStorages(), layer.id(), initializer::AllocationPlace::Host);
      boundaryFaces.displacements = SurfaceLTS::displacementsOfLayer<Cfg>(
          engine.surfaceStorage(), layer.id(), initializer::AllocationPlace::Host);
      addVolumeEnergies<Cfg>(layer,
                             boundaryFaces,
                             *meshReader_,
                             elements,
                             vertices,
                             g,
                             simulationCount_,
                             sponge,
                             energiesStorage_);
    });
  }
}

void EnergyOutput::computeEnergies() {
  energiesStorage_.reset();
  const bool volume = shouldComputeVolumeEnergies();
  if (volume) {
    computeVolumeEnergies();
  }
  for (auto* contribution : contributions_) {
    contribution->computeEnergies(energiesStorage_, volume);
  }
}

void EnergyOutput::printEnergies() {
  const auto outputPrecision = terminalPrecision_;

  const auto shouldPrint = [](double thresholdValue) { return std::abs(thresholdValue) > 1.e-20; };
  for (size_t sim = 0; sim < simulationCount_; sim++) {
    const std::string fusedPrefix = simulationCount_ > 1 ? "[" + std::to_string(sim) + "]" : "";

    const auto printValue = [&](double value, const SIUnit& unit) {
      return unit.formatScientific(value, {}, outputPrecision);
    };

    // Energies sharing a group are summed and reported on one line, driven by the
    // member that carries the heading. A single-member group prints just the
    // total; a larger one appends each member's share. This is what lets the
    // viscoelastic branch energy join the elastic group -- reporting the
    // kinetic/potential split without it would understate the potential share.
    const auto printGroup = [&](const model::EnergyDescriptor& labelled) {
      const auto& descriptors = energiesStorage_.descriptors();
      double total = 0.0;
      for (const auto& member : descriptors) {
        if (member.group == labelled.group) {
          total += energiesStorage_.energy(member.name, sim);
        }
      }
      // guard before dividing, so an empty field does not produce 0/0
      if (!shouldPrint(total)) {
        return;
      }

      std::ostringstream shares;
      shares << std::setprecision(outputPrecision);
      for (const auto& member : descriptors) {
        if (member.group != labelled.group || member.shortLabel.empty()) {
          continue;
        }
        shares << " , " << member.shortLabel << " "
               << (energiesStorage_.energy(member.name, sim) / total * 100.0) << " %";
      }

      logInfo() << std::setprecision(outputPrecision) << fusedPrefix.c_str()
                << std::string(labelled.groupLabel).c_str()
                << printValue(total, siUnit(labelled.unit)).c_str() << shares.str().c_str();
    };

    const bool volume = shouldComputeVolumeEnergies();
    if (volume) {
      // Every group is printed generically, in descriptor registration order.
      // The momentum triple, which needs more than a total and per-member
      // shares, gets a bespoke block below; the features print theirs (e.g. the
      // plastic moment with its equivalent magnitude, or the frictional work).
      for (const auto& descriptor : energiesStorage_.descriptors()) {
        if (!descriptor.groupLabel.empty()) {
          printGroup(descriptor);
        }
      }

      if (std::ranges::all_of(MomentumComponents,
                              [&](std::string_view name) { return energiesStorage_.has(name); })) {
        logInfo()
            << std::setprecision(outputPrecision) << fusedPrefix.c_str() << " Total momentum: X"
            << printValue(energiesStorage_.energy(MomentumComponents[0], sim), UnitMomentum).c_str()
            << ", Y"
            << printValue(energiesStorage_.energy(MomentumComponents[1], sim), UnitMomentum).c_str()
            << ", Z"
            << printValue(energiesStorage_.energy(MomentumComponents[2], sim), UnitMomentum)
                   .c_str();
      }
    } else {
      logInfo() << "Volume energies skipped at this step";
    }

    // what the features print of their energies, e.g. the plastic moment or the frictional work
    for (const auto* contribution : contributions_) {
      contribution->printEnergies(
          energiesStorage_,
          sim,
          EnergyPrinting{.prefix = fusedPrefix, .precision = outputPrecision},
          volume);
    }
  }
}

void EnergyOutput::checkEnergies(double time) const {
  std::vector<std::pair<std::size_t, std::string>> infnan;
  for (std::size_t sim = 0; sim < simulationCount_; ++sim) {
    for (const auto& descriptor : energiesStorage_.descriptors()) {
      if (!std::isfinite(energiesStorage_.energy(descriptor.name, sim))) {
        infnan.emplace_back(sim, std::string(descriptor.name));
      }
    }
  }
  if (!infnan.empty()) {
    Mpi::mpi.leaveErrorToFirstRank();
    logError() << "Detected Inf/NaN in energies at time" << time
               << "s. Aborting. Inf/NaN values:" << infnan;
  }
}

void EnergyOutput::writeEnergies(double time) {
  auto& table = table_.value();
  // iterate the descriptors, not the name->handle map: the map is ordered
  // alphabetically, the descriptors in registration order
  const auto& descriptors = energiesStorage_.descriptors();
  // an energy that this output skips takes no row, rather than one with a zero
  for (const auto handle : energiesStorage_.computed(shouldComputeVolumeEnergies())) {
    for (size_t sim = 0; sim < simulationCount_; sim++) {
      table.addCell<double>(time);
      table.addText(std::string(descriptors[handle].name));
      table.addCell<std::uint64_t>(sim);
      table.addCell<double>(energiesStorage_.energy(handle, sim));
      table.addText(seissolInstance_.runId());
    }
  }
  table.appendFile(outputFileName_);
}

bool EnergyOutput::shouldComputeVolumeEnergies() const {
  return outputId_ % computeVolumeEnergiesEveryOutput_ == 0;
}

} // namespace seissol::writer
