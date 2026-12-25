// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COUPLEDCORRECTOR_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COUPLEDCORRECTOR_T_H_

// The corrector of the faces of a companion towards a medium of another kind
// (kernels::CoupledCorrector), against the volume form of the lift with the state at the face that
// the materials of both sides make of theirs (facecouplingtest::stateAtFace, which goes through the
// coordinates of the face): the traces of both sides read and rotated, the state at the points of
// the face and what it lifts, for every pair of configurations of the build that has such a face.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "FaceCorrector.t.h"
#include "FaceCoupling.t.h"
#include "FaceTraces.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "MaterialBuilders.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Setup/InterfaceFace.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/MaterialOperators.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <random>
#include <type_traits>

namespace seissol::unit_test {

namespace coupledcorrectortest {

/// The scale of the flux of the face.
constexpr double FluxScale = 0.37;

/// The quantities of the time integral of a cell of the configuration `Cfg` that its operator reads
/// (rows), and those it writes, with the ones of the relaxation.
template <typename Cfg>
constexpr std::size_t Read = tensor::star<Cfg>::Shape[0][0];
template <typename Cfg>
constexpr std::size_t Written = tensor::star<Cfg>::Shape[0][1];

/// The normal flux without material through a face with the scaled outward normal `normal`, as the
/// faces of a cell of the configuration `Cfg` lift it: applied from the right to a state, a row.
template <typename Cfg, typename MaterialT>
Eigen::MatrixXd normalFlux(const MaterialT& material, const Eigen::Vector3d& normal) {
  Eigen::MatrixXd flux = Eigen::MatrixXd::Zero(Read<Cfg>, Written<Cfg>);
  for (unsigned d = 0; d < Cell::Dim; ++d) {
    alignas(Alignment) std::array<Real<Cfg>, tensor::star<Cfg>::size(0)> star{};
    auto view = init::star<Cfg>::template view<0>::create(star.data());
    model::getTransposedUnweightedCoefficientMatrix<Cfg>(material, d, view);
    flux -= normal(d) * facecorrectortest::denseOf(view, Read<Cfg>, Written<Cfg>);
  }
  return flux;
}

/// What a state of the cell of the configuration `Cfg` (the first matrix) and one of its neighbor
/// (the second) make the face lift, each applied from the right to the state, a row: the normal
/// flux of the state at the face, less the one of the cell as far as its volume term has that
/// already: all of it, or where a cell may be curved that of the velocity alone. The memory
/// variables of a state, where the operator of the cell has them, lift nothing.
template <typename Cfg, typename MaterialT, typename NeighborT>
std::array<Eigen::MatrixXd, 2> liftedFlux(const MaterialT& own,
                                          const NeighborT& neighbor,
                                          const facecouplingtest::Face& face) {
  using Medium = model::RiemannMaterialOf<MaterialT>;
  using NeighborMedium = model::RiemannMaterialOf<NeighborT>;
  constexpr auto OwnQuantities = model::RiemannQuantitiesOf<Medium>::NumQuantities;
  constexpr auto NeighborQuantities = model::RiemannQuantitiesOf<NeighborMedium>::NumQuantities;
  static_assert(OwnQuantities <= Read<Cfg>);
  const auto stateAtFace = [&](const Eigen::VectorXd& ownState,
                               const Eigen::VectorXd& neighborState) -> Eigen::RowVectorXd {
    return facecouplingtest::stateAtFace(static_cast<const Medium&>(own),
                                         static_cast<const NeighborMedium&>(neighbor),
                                         face,
                                         ownState,
                                         neighborState)
        .transpose();
  };
  const Eigen::MatrixXd flux = normalFlux<Cfg>(own, FluxScale * face.n()).topRows(OwnQuantities);

  std::array<Eigen::MatrixXd, 2> lifted{Eigen::MatrixXd::Zero(Read<Cfg>, Written<Cfg>),
                                        Eigen::MatrixXd::Zero(NeighborQuantities, Written<Cfg>)};
  const Eigen::VectorXd noState = Eigen::VectorXd::Zero(OwnQuantities);
  const Eigen::VectorXd noNeighborState = Eigen::VectorXd::Zero(NeighborQuantities);
  for (std::size_t q = 0; q < OwnQuantities; ++q) {
    const Eigen::VectorXd state = Eigen::VectorXd::Unit(OwnQuantities, q);
    lifted[0].row(q) = stateAtFace(state, noNeighborState) * flux;
    for (std::size_t column = 0; column < Written<Cfg>; ++column) {
      if (!Curvilinear<Cfg> || !isVelocity<Medium>(column)) {
        lifted[0](q, column) -= flux(q, column);
      }
    }
  }
  for (std::size_t q = 0; q < NeighborQuantities; ++q) {
    lifted[1].row(q) = stateAtFace(noState, Eigen::VectorXd::Unit(NeighborQuantities, q)) * flux;
  }
  return lifted;
}

/// The trace that a cell writes on its face `side` of a field, a quantity after the other: read off
/// the kernel that writes it, as a matrix from the modes of the cell to those of the face.
template <typename Cfg>
Eigen::MatrixXd writtenTrace(std::size_t side) {
  using real = Real<Cfg>;
  constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t Basis = tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg>];
  Eigen::MatrixXd matrix(Modes, Basis);
  for (std::size_t mode = 0; mode < Basis; ++mode) {
    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    auto viewI = init::I<Cfg>::view::create(dofs.data());
    multisim::multisimWrap<Cfg>(viewI, 0, mode, 0) = 1;
    alignas(Alignment) FaceTraceT<Cfg> trace{};
    writeFaceTrace<Cfg>(dofs.data(), side, trace.data());
    auto viewTrace = init::faceTrace<Cfg>::view::create(trace.data());
    for (std::size_t row = 0; row < Modes; ++row) {
      matrix(row, mode) = multisim::multisimWrap<Cfg>(viewTrace, 0, row, 0);
    }
  }
  return matrix;
}

template <typename Cfg, typename NeighborCfg>
void checkCorrector() {
  using real = Real<Cfg>;
  using Material = model::MaterialOf<Cfg>;
  using NeighborMaterial = model::MaterialOf<NeighborCfg>;
  using FaceFlux = initializer::InterfaceFace<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr auto Family = kernels::FamilyOf<NeighborCfg>;
  constexpr std::size_t Basis = tensor::I<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>];
  // the trace of the neighbor: in the quantities of its Riemann problem, or in those of the cell
  constexpr std::size_t NeighborColumns =
      tensor::coupledTrace<Cfg>::Shape[Family][multisim::BasisDim<Cfg> + 1];
  static_assert(Written<Cfg> == Lifted::Quantities);

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261224);
  std::normal_distribution<double> gauss(0.0, 1.0);
  const facecorrectortest::VolumeForm<Cfg> volume;
  kernels::CoupledCorrectorT<Cfg> corrector{};
  corrector.bindGlobals(seissol::Pool<Cfg>::host());

  const auto face = facecouplingtest::generalFace();
  for (std::size_t sample = 0; sample < 2; ++sample) {
    const auto own = coefficients::configuredMaterial<Material>(rng);
    const auto neighbor = coefficients::configuredMaterial<NeighborMaterial>(rng);
    const auto [ownFlux, neighborFlux] = liftedFlux<Cfg>(own, neighbor, face);
    REQUIRE(static_cast<std::size_t>(neighborFlux.rows()) <= NeighborColumns);

    std::array<Material, FluxFaceNodes<Cfg>> ownAtFace{};
    std::array<NeighborMaterial, FluxFaceNodes<Cfg>> neighborAtFace{};
    ownAtFace.fill(own);
    neighborAtFace.fill(neighbor);
    alignas(Alignment) std::array<real, kernels::CouplingLayout<Cfg>::size(Family)> coupling{};
    FaceFlux::template setCoupled<NeighborCfg>(
        FaceFlux::straightNormals(face.normal, FluxScale),
        ownAtFace,
        neighborAtFace,
        facecouplingtest::regionConductance(
            static_cast<const model::RiemannMaterialOf<Material>&>(own),
            static_cast<const model::RiemannMaterialOf<NeighborMaterial>&>(neighbor)),
        coupling.data());

    alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> dofs{};
    std::ranges::generate(dofs, [&] { return static_cast<real>(gauss(rng)); });

    // the neighbor as a cell of the order and the basis of this one, which its trace comes in
    // (ConfigBoundary), here on its face 0
    std::array<Eigen::MatrixXd, Cfg::NumSimulations> fieldAcross;
    for (auto& field : fieldAcross) {
      field = Eigen::MatrixXd::NullaryExpr(Basis, neighborFlux.rows(), [&] { return gauss(rng); });
    }
    alignas(Alignment) std::array<real, tensor::coupledTrace<Cfg>::size(Family)> across{};
    auto viewAcross = init::coupledTrace<Cfg>::template view<Family>::create(across.data());
    for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
      const Eigen::MatrixXd trace = writtenTrace<Cfg>(0) * fieldAcross[simulation];
      for (std::size_t mode = 0; mode < Modes; ++mode) {
        for (Eigen::Index quantity = 0; quantity < trace.cols(); ++quantity) {
          multisim::multisimWrap<Cfg>(viewAcross, simulation, mode, quantity) =
              static_cast<real>(trace(static_cast<Eigen::Index>(mode), quantity));
        }
      }
    }

    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      alignas(Alignment) FaceTraceT<Cfg> trace{};
      writeFaceTrace<Cfg>(dofs.data(), side, trace.data());
      alignas(Alignment) std::array<real, Lifted::Tensor::size()> update{};
      corrector.apply(side, Family, trace.data(), across.data(), coupling.data(), [&](auto& krnl) {
        Lifted::bind(krnl, update.data());
      });

      for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
        const auto field = facecorrectortest::fieldOf<Cfg>(
            init::I<Cfg>::view::create(dofs.data()), simulation, Read<Cfg>);
        const Eigen::MatrixXd expected =
            volume.rDivM[side] *
            (volume.fMrT[side] * field * ownFlux +
             volume.neighborRead * volume.fMrT[0] * fieldAcross[simulation] * neighborFlux);
        const auto got =
            weightadjusted::fieldOf<Cfg>(Lifted::Init::view::create(update.data()), simulation);
        facecorrectortest::requireUpdate<Cfg>(got, expected);
      }
    }
  }
}

} // namespace coupledcorrectortest

TEST_CASE("The corrector of a face towards a medium of another kind lifts the state at the face" *
          doctest::test_suite("model")) {
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr (kernels::TakesCorrector<Cfg, NeighborCfg>) {
        const auto cell = configName(configValue(configIdOf<Cfg>()));
        const auto neighbor = configName(configValue(configIdOf<NeighborCfg>()));
        CAPTURE(cell);
        CAPTURE(neighbor);
        coupledcorrectortest::checkCorrector<Cfg, NeighborCfg>();
      }
    });
  });
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_COUPLEDCORRECTOR_T_H_
