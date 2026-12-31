// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACEOPERATORS_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACEOPERATORS_H_

// The operators of the faces of a cell, for the tests of what applies them.

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "InterfaceFaces.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/CellFlux.h"
#include "WeightApplication.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <random>

namespace seissol::unit_test::facecorrectortest {

/// what a field holds for one fused simulation, as a matrix of modes by quantities
template <typename Cfg, typename ViewT>
auto fieldOf(ViewT view, std::size_t simulation, std::size_t quantities) -> Eigen::MatrixXd {
  constexpr std::size_t Basis = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
  auto sliced = multisim::simtensor<Cfg>(view, simulation);
  Eigen::MatrixXd field = Eigen::MatrixXd::Zero(Basis, quantities);
  for (std::size_t row = 0; row < Basis; ++row) {
    for (std::size_t column = 0; column < quantities; ++column) {
      field(row, column) = sliced(row, column);
    }
  }
  return field;
}

/// The coordinates of a face: a general orthonormal frame, the normal first. The first tangent of a
/// face is one of its edges, so nothing may lean on a particular choice.
struct FaceFrame {
  std::array<CoordinateT, Cell::Dim> directions{};

  [[nodiscard]] const CoordinateT& normal() const { return directions[0]; }

  /// `material` in these coordinates, as the setup turns it before it forms the matrices of a face;
  /// an isotropic one is the same in every frame.
  template <typename MaterialT>
  [[nodiscard]] MaterialT turned(const MaterialT& material) const {
    std::array<double, 36> bond{};
    seissol::model::getBondMatrix(directions[0], directions[1], directions[2], bond);
    return seissol::model::getRotatedMaterialCoefficients(bond, material);
  }
};

/// A random frame, with its rotations.
template <typename Cfg>
FaceFrame randomRotation(std::mt19937& rng, Real<Cfg>* matT, Real<Cfg>* matTinv) {
  std::normal_distribution<double> gauss(0.0, 1.0);
  Eigen::Matrix3d noise;
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      noise(i, j) = gauss(rng);
    }
  }
  Eigen::Matrix3d frame = Eigen::HouseholderQR<Eigen::Matrix3d>(noise).householderQ();
  if (frame.determinant() < 0) {
    frame.col(2) *= -1.0;
  }
  FaceFrame result;
  for (int i = 0; i < 3; ++i) {
    result.directions[i] = CoordinateT{frame(0, i), frame(1, i), frame(2, i)};
  }
  auto viewT = init::T<Cfg>::view::create(matT);
  auto viewTinv = init::Tinv<Cfg>::view::create(matTinv);
  seissol::model::getFaceRotationMatrix<Cfg>(
      result.directions[0], result.directions[1], result.directions[2], viewT, viewTinv);
  return result;
}

/// Requires the update `got` of every fused simulation to be `expected` of that simulation.
template <typename Cfg>
void requireUpdate(const Eigen::MatrixXd& got, const Eigen::MatrixXd& expected) {
  // Entries of an output quantity cancel against each other, so what one of them may be off by
  // follows the size of that quantity in the update, not its own. The quantities themselves
  // differ by orders of magnitude -- a stress by the moduli, a velocity by the inverse density --
  // so each is measured against its own column.
  constexpr double Tolerance = godunovTolerance<Cfg>();
  for (Eigen::Index column = 0; column < expected.cols(); ++column) {
    const double scale = std::max(1.0, expected.col(column).cwiseAbs().maxCoeff());
    for (Eigen::Index row = 0; row < expected.rows(); ++row) {
      REQUIRE(got(row, column) ==
              doctest::Approx(expected(row, column)).epsilon(Tolerance).scale(scale));
    }
  }
}

/// The operators of a face of a cell, where the kernels take them, and its rotations.
template <typename Cfg>
struct FaceOperators {
  /// of the state of the cell itself
  alignas(Alignment) std::array<Real<Cfg>, tensor::AplusT<Cfg>::size()> own{};
  /// of the state that a condition with a map of the state of the cell gives outside of it, in the
  /// coordinates of the face; zeros for any other face
  alignas(Alignment) std::array<Real<Cfg>, tensor::AminusT<Cfg>::size()> outside{};
  alignas(Alignment) std::array<Real<Cfg>, tensor::T<Cfg>::size()> matT{};
  alignas(Alignment) std::array<Real<Cfg>, tensor::Tinv<Cfg>::size()> matTinv{};
  CoordinateT normal{};
};

/// Forms the operators of a face that lies askew as the setup does (CellLocalMatrices.cpp), of a
/// cell of the material `local` towards `neighbor` or a boundary.
template <typename Cfg>
FaceOperators<Cfg> formOperators(std::mt19937& rng,
                                 const model::MaterialOf<Cfg>& local,
                                 const model::MaterialOf<Cfg>& neighbor,
                                 FaceType faceType,
                                 double fluxScale) {
  using real = Real<Cfg>;
  FaceOperators<Cfg> result;
  auto& [aplus, aminus, matT, matTinv, normal] = result;
  const auto frame = randomRotation<Cfg>(rng, matT.data(), matTinv.data());
  normal = frame.normal();

  alignas(Alignment) std::array<real, tensor::QgodLocal<Cfg>::size()> godLocal{};
  alignas(Alignment) std::array<real, tensor::QgodNeighbor<Cfg>::size()> godNeighbor{};
  auto viewGodLocal = init::QgodLocal<Cfg>::view::create(godLocal.data());
  auto viewGodNeighbor = init::QgodNeighbor<Cfg>::view::create(godNeighbor.data());
  seissol::model::getTransposedGodunovState(
      frame.turned(local), frame.turned(neighbor), faceType, viewGodLocal, viewGodNeighbor);
  takeOwnTraceOff<Cfg>(viewGodLocal);
  alignas(Alignment) std::array<real, tensor::star<Cfg>::size(0)> star{};
  auto viewStar = init::star<Cfg>::template view<0>::create(star.data());
  initializer::liftedCoefficientMatrix<Cfg>(
      frame.turned(local), AlwaysWeightAdjusted<Cfg>, viewStar);

  alignas(Alignment) std::array<real, tensor::QcorrLocal<Cfg>::size()> qcorrLocal{};
  kernel::computeFluxSolverLocal<Cfg> localSolver{};
  localSolver.fluxScale = fluxScale;
  localSolver.AplusT = aplus.data();
  localSolver.QgodLocal = godLocal.data();
  localSolver.QcorrLocal = qcorrLocal.data();
  localSolver.T = matT.data();
  localSolver.Tinv = matTinv.data();
  localSolver.star(0) = star.data();
  localSolver.execute();

  if (faceType == FaceType::FreeSurfaceGravity || faceType == FaceType::Dirichlet) {
    // the ghost state of the condition is a map of the state of the cell, in the coordinates of the
    // face
    alignas(Alignment) std::array<real, tensor::Tinv<Cfg>::size()> identityTinv{};
    const auto identity =
        init::identityT<Cfg>::view::create(const_cast<real*>(init::identityT<Cfg>::Values));
    init::Tinv<Cfg>::view::create(identityTinv.data()).forall([&](const auto* entry, real& value) {
      value = identity.isInRange(entry[0], entry[1]) ? identity(entry[0], entry[1]) : 0;
    });
    alignas(Alignment) std::array<real, tensor::QcorrNeighbor<Cfg>::size()> qcorrNeighbor{};
    kernel::computeFluxSolverNeighbor<Cfg> neighborSolver{};
    neighborSolver.fluxScale = fluxScale;
    neighborSolver.AminusT = aminus.data();
    neighborSolver.QgodNeighbor = godNeighbor.data();
    neighborSolver.QcorrNeighbor = qcorrNeighbor.data();
    neighborSolver.T = matT.data();
    neighborSolver.Tinv = identityTinv.data();
    neighborSolver.star(0) = star.data();
    neighborSolver.execute();

    if (faceType == FaceType::FreeSurfaceGravity) {
      kernel::foldFreeSurfaceGravity<Cfg> foldSolver{};
      foldSolver.bindGlobals(seissol::Pool<Cfg>::host());
      foldSolver.AplusT = aplus.data();
      foldSolver.AminusT = aminus.data();
      foldSolver.Tinv = matTinv.data();
      foldSolver.execute();
    } else {
      std::normal_distribution<double> gauss(0.0, 1.0);
      alignas(Alignment) std::array<real, tensor::dirichletMap<Cfg>::size()> dirichletMap{};
      for (auto& value : dirichletMap) {
        value = static_cast<real>(gauss(rng));
      }
      kernel::foldDirichlet<Cfg> foldSolver{};
      foldSolver.AplusT = aplus.data();
      foldSolver.AminusT = aminus.data();
      foldSolver.Tinv = matTinv.data();
      foldSolver.dirichletMap = dirichletMap.data();
      foldSolver.execute();
    }
  }
  return result;
}

} // namespace seissol::unit_test::facecorrectortest

#endif // SEISSOL_TESTS_WAVEPROPAGATION_PHYSICS_FACEOPERATORS_H_
