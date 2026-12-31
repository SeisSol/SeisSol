// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_TRACTIONTRACES_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_TRACTIONTRACES_T_H_

// Where a fault hands its cells the traction that the friction law imposes (FaultHandsTraction),
// the corrector of a fault face applies the operator of a free surface to the trace of the cell
// less one with that traction, which is zero otherwise. Checked here against what it stands for:
// the flux of the imposed state less the normal flux of the trace of the cell. That is the operator
// of a face that adds no state of its own -- what a corrector applies where the fault lifts the
// imposed state itself -- for the trace of the cell less the one of the whole imposed state.
//
// As with any friction law, the imposed state is the state of the cell and waves that enter the
// cell, taken here from the coefficient matrix of the normal. A traction in the coordinates or in
// the parametrisation of the other side, a component of the stress that the face does not see, or
// the operator of another surface shows up.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultFlux.t.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/TractionTraces.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceTraces.h"
#include "WavePropagation/Physics/MaterialBuilders.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/WeightApplication.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/StarOperands.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>

namespace seissol::unit_test {

namespace tractiontraces {

using faultflux::Frame;

/// The frame of a face as its other side sees it, whose cell has the opposite normal.
inline Frame turnedAround(const Frame& frame) {
  return Frame{.normal = {-frame.normal[0], -frame.normal[1], -frame.normal[2]},
               .tangent1 = frame.tangent2,
               .tangent2 = frame.tangent1};
}

template <typename MaterialT>
MaterialT materialIn(const Frame& frame, const MaterialT& material) {
  std::array<double, 36> bond{};
  seissol::model::getBondMatrix(frame.normal, frame.tangent1, frame.tangent2, bond);
  return seissol::model::getRotatedMaterialCoefficients(bond, material);
}

/// The rotations of a face, T out of its coordinates and Tinv into them.
template <typename Cfg>
struct Rotations {
  alignas(Alignment) std::array<Real<Cfg>, tensor::T<Cfg>::size()> outOf{};
  alignas(Alignment) std::array<Real<Cfg>, tensor::Tinv<Cfg>::size()> into{};

  explicit Rotations(const Frame& frame) {
    auto viewT = init::T<Cfg>::view::create(outOf.data());
    auto viewTinv = init::Tinv<Cfg>::view::create(into.data());
    seissol::model::getFaceRotationMatrix<Cfg>(
        frame.normal, frame.tangent1, frame.tangent2, viewT, viewTinv);
  }
};

/// What the corrector of a face of the type `faceType` applies, as the setup of the cells makes it;
/// and for a fault face, whose flux is the one of the state that the fault imposes, what is left
/// without that state.
template <typename Cfg>
LocalIntegrationData<Cfg> faceOperator(FaceType faceType,
                                       const Frame& frame,
                                       const model::MaterialOf<Cfg>& material,
                                       double fluxScale) {
  using real = Real<Cfg>;
  const auto inFace = materialIn(frame, material);

  alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> state{};
  alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> stateAcross{};
  auto viewState = init::QgodLocal<Cfg>::view::create(state.data());
  auto viewStateAcross = init::QgodNeighbor<Cfg>::view::create(stateAcross.data());
  if (faceType != FaceType::DynamicRupture) {
    seissol::model::getTransposedGodunovState(inFace, inFace, faceType, viewState, viewStateAcross);
  }
  initializer::toCorrectorForm<Cfg>(viewState);

  alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
  auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
  initializer::liftedCoefficientMatrix<Cfg>(inFace, false, viewStar);

  const Rotations<Cfg> rotations(frame);
  alignas(Alignment) const std::array<real, tensor::QcorrLocal<Cfg>::size()> damping{};
  LocalIntegrationData<Cfg> local{};
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    kernel::computeFluxSolverLocal<Cfg> krnl{};
    krnl.fluxScale = fluxScale;
    krnl.AplusT = local.nApNm1[face];
    krnl.QgodLocal = state.data();
    krnl.QcorrLocal = damping.data();
    krnl.T = rotations.outOf.data();
    krnl.Tinv = rotations.into.data();
    krnl.star(0) = star.data();
    krnl.execute();
  }
  return local;
}

/// The number of the stresses of a medium. The velocities follow them, and behind these come the
/// memory variables of an attenuating medium, where its solver counts them among the quantities.
template <typename Cfg>
constexpr std::size_t StressCount = model::MaterialOf<Cfg>::NumElasticQuantities - Cell::Dim;

/// The waves of a medium along the first axis, in the columns, each with a velocity of size one:
/// those that travel with the axis, or with `direction` -1 those that travel against it.
template <typename Cfg>
Eigen::MatrixXd wavesAlongAxis(const model::MaterialOf<Cfg>& material, double direction) {
  constexpr std::size_t Quantities = tensor::QgodLocal<Cfg>::Shape[0];
  constexpr std::size_t Full =
      std::max(Quantities, static_cast<std::size_t>(model::MaterialOf<Cfg>::NumQuantities));
  Eigen::MatrixXd transposed = Eigen::MatrixXd::Zero(Full, Full);
  seissol::model::getTransposedCoefficientMatrix<Cfg>(material, 0, transposed);
  const Eigen::MatrixXd coefficients = transposed.topLeftCorner(Quantities, Quantities).transpose();

  // The solver does not balance a matrix, and the entries of this one span the square of an
  // impedance: in an anisotropic medium, where all waves couple, it would lose half of the digits.
  // So the stresses count in units that make both blocks as large as the speeds of the waves.
  constexpr std::size_t Stresses = StressCount<Cfg>;
  Eigen::VectorXd units = Eigen::VectorXd::Ones(Quantities);
  units.head(Stresses).setConstant(
      std::sqrt(coefficients.block(0, Stresses, Stresses, Cell::Dim).cwiseAbs().maxCoeff() /
                coefficients.block(Stresses, 0, Cell::Dim, Stresses).cwiseAbs().maxCoeff()));
  const Eigen::MatrixXd balanced =
      units.cwiseInverse().asDiagonal() * coefficients * units.asDiagonal();

  const Eigen::EigenSolver<Eigen::MatrixXd> solver(balanced);
  const Eigen::VectorXd speeds = solver.eigenvalues().real() * direction;
  Eigen::MatrixXd waves(Quantities, 0);
  for (Eigen::Index i = 0; i < speeds.size(); ++i) {
    if (speeds(i) > 1e-6 * speeds.cwiseAbs().maxCoeff()) {
      waves.conservativeResize(Eigen::NoChange, waves.cols() + 1);
      const Eigen::VectorXd wave = units.asDiagonal() * solver.eigenvectors().col(i).real();
      waves.col(waves.cols() - 1) = wave / wave.segment(Stresses, Cell::Dim).norm();
    }
  }
  return waves;
}

template <typename Cfg>
void handsTheImposedState() {
  using real = Real<Cfg>;
  using Lifted = weightadjusted::Lifted<Cfg>;
  constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg>];
  constexpr std::size_t TraceQuantities =
      tensor::faceTrace<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];
  constexpr std::size_t Quantities = tensor::QgodLocal<Cfg>::Shape[0];

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261229);
  std::uniform_real_distribution<double> positive(0.4, 2.5);
  std::normal_distribution<double> gauss(0.0, 1.0);

  for (std::size_t sample = 0; sample < 4; ++sample) {
    // the normal of a fault points out of the cell of the plus side, into the one of the minus side
    const Frame fault = faultflux::randomFrame(rng);
    const Rotations<Cfg> rotations(fault);
    DRGodunovData<Cfg> godunovData{};
    const auto viewTinv = init::Tinv<Cfg>::view::create(rotations.into.data());
    init::TinvT<Cfg>::view::create(godunovData.dataTinvT)
        .forall([&](const auto* entry, auto& value) { value = viewTinv(entry[1], entry[0]); });
    kernels::setTractionRotation<Cfg>(godunovData, rotations.outOf.data());
    const Eigen::MatrixXd outOfFault =
        faultflux::denseOf(init::T<Cfg>::view::create(rotations.outOf.data()),
                           tensor::T<Cfg>::Shape[0],
                           tensor::T<Cfg>::Shape[1])
            .topLeftCorner(Quantities, Quantities);

    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      const auto material = coefficients::configuredMaterial<model::MaterialOf<Cfg>>(rng);
      const auto waves = wavesAlongAxis<Cfg>(materialIn(fault, material), side == 0 ? -1.0 : 1.0);
      REQUIRE(waves.cols() == Cell::Dim);

      // the trace of the cell, and the one of the imposed state, in the parametrisations in which
      // the corrector takes the two traces of a face; both with stresses of the size that belongs
      // to their velocities, as the change of the state would be lost in the rounding otherwise
      constexpr std::size_t Stresses = StressCount<Cfg>;
      const double stressScale = waves.topRows(Stresses).cwiseAbs().maxCoeff();
      alignas(Alignment) FaceTraceT<Cfg> own{};
      alignas(Alignment) FaceTraceT<Cfg> imposed{};
      auto viewOwn = init::faceTrace<Cfg>::view::create(own.data());
      auto viewImposed = init::faceTrace<Cfg>::view::create(imposed.data());
      const auto forEachMode = [&](const auto& function) {
        for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
          for (std::size_t mode = 0; mode < Modes; ++mode) {
            function(simulation, mode);
          }
        }
      };
      forEachMode([&](std::size_t simulation, std::size_t mode) {
        for (std::size_t quantity = 0; quantity < TraceQuantities; ++quantity) {
          multisim::multisimWrap<Cfg>(viewOwn, simulation, mode, quantity) =
              static_cast<real>(gauss(rng) * (quantity < Stresses ? stressScale : 1.0));
        }
      });
      reflectFaceTrace<Cfg>(own.data(), imposed.data());
      forEachMode([&](std::size_t simulation, std::size_t mode) {
        const Eigen::Vector3d amplitudes(gauss(rng), gauss(rng), gauss(rng));
        const Eigen::VectorXd change = outOfFault * (waves * amplitudes);
        for (std::size_t quantity = 0; quantity < Quantities; ++quantity) {
          multisim::multisimWrap<Cfg>(viewImposed, simulation, mode, quantity) +=
              static_cast<real>(change(quantity));
        }
      });

      // the imposed state at the points of the fault, in its coordinates: the neighbor of a side
      // writes its trace in the parametrisation of the other one
      alignas(Alignment) std::array<real, tensor::QInterpolated<Cfg>::size()> atPoints{};
      dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> evaluate{};
      evaluate.bindGlobals(seissol::Pool<Cfg>::host());
      kernels::bindFaultRotation<Cfg>(evaluate, godunovData.dataTinvT);
      evaluate.faceTraceNeighbor = imposed.data();
      evaluate.QInterpolated = atPoints.data();
      evaluate.execute(1 - side);

      // of which the fault takes the traction: along its normal and its two tangents
      alignas(Alignment) std::array<real, tensor::imposedTraction<Cfg>::size()> onFault{};
      const dr::misc::PointColumns<init::QInterpolated<Cfg>, const real> ofState(atPoints.data());
      const dr::misc::PointColumns<init::imposedTraction<Cfg>, real> ofTraction(onFault.data());
      for (std::size_t point = 0; point < dr::misc::NumPaddedPoints<Cfg>; ++point) {
        ofTraction[0][point] = ofState[0][point];
        ofTraction[1][point] = ofState[3][point];
        ofTraction[2][point] = ofState[5][point];
      }

      alignas(Alignment) seissol::DynamicRupture::TractionTraceArray<Cfg> traction{};
      kernels::writeTractionTraces<Cfg>(godunovData, onFault.data(), traction);

      const double fluxScale = -0.37 * positive(rng);
      const Frame ofCell = side == 0 ? fault : turnedAround(fault);
      const auto loaded = faceOperator<Cfg>(FaceType::FreeSurface, ofCell, material, fluxScale);
      const auto without = faceOperator<Cfg>(FaceType::DynamicRupture, ofCell, material, fluxScale);
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        alignas(Alignment) std::array<real, Lifted::Tensor::size()> got{};
        alignas(Alignment) std::array<real, Lifted::Tensor::size()> expected{};
        applyFaceCorrector<Cfg>(own.data(), traction[side], loaded, face, got.data());
        applyFaceCorrector<Cfg>(own.data(), imposed.data(), without, face, expected.data());

        weightadjusted::requireSameUpdate<Cfg>(got.data(), expected.data());
      }
    }
  }
}

} // namespace tractiontraces

TEST_CASE_TEMPLATE("The traction that a fault hands a cell has the flux of the imposed state" *
                       doctest::test_suite("dynamicrupture"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  if constexpr (FaultHandsTraction<Cfg> && model::MaterialOf<Cfg>::SupportsDR) {
    tractiontraces::handsTheImposedState<Cfg>();
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_TRACTIONTRACES_T_H_
