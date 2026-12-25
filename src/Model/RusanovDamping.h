// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_MODEL_RUSANOVDAMPING_H_
#define SEISSOL_SRC_MODEL_RUSANOVDAMPING_H_

#include "Equations/Datastructures.h"
#include "Model/Common.h"
#include "Model/CommonDatastructures.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

/**
 * The damping of the Rusanov flux at a face between two materials.
 *
 * Within one material, the Rusanov flux damps the jump of every quantity with half the largest wave
 * speed s. Between two materials, that has two faults. The stresses in the plane of the face jump
 * there in the exact solution as well, and damping their jump is an error that does not go away
 * with the order of the polynomials. And the energy that the damping gives to the one cell can
 * exceed the one that it takes from the other, which lets waves grow.
 *
 * What does not jump at a face are the traction t on it, the velocity v, and the strain e in its
 * plane; in a fluid, the pressure, the normal velocity and the momentum in the plane of the face.
 * In these variables, the energy density of a solid has three separate parts,
 *
 *   (t^T G^-1 t + rho v^T v + e^T K e) / 2
 *
 * with the Christoffel matrix G of the normal, and the stiffness K in the plane of the face while
 * the traction stays as it is. If both cells damp the jump of one of these variables with the same
 * matrix X (symmetric, without negative eigenvalues), both together lose the energy
 * [y]^T X [y] / 2, and an exact solution passes unchanged.
 *
 * Within one material, X is (s G^-1, s rho, s K) for the Rusanov flux, and (Z^-1, Z, 0) with the
 * impedance Z for the Godunov flux, which has such an X at a face between two materials, too. So
 * there, the Rusanov flux is the Godunov flux, and on top of it the difference of the two: each
 * side gives one, with its own wave speed, and the face takes the smaller of them. Thus the
 * damping needs no smaller time step in any of the two cells than the Rusanov flux within its
 * material, and it goes over into that flux as the materials approach each other.
 *
 * In a viscoelastic solid, G and K are the unrelaxed ones, and e is the strain without the part
 * that has relaxed. That part is not the same on both sides if their quality factors differ, so
 * the damping keeps a small error there, of the order of the inverse quality factors. (A cell does
 * not know the memory variables of its neighbor. And to leave the plane of the face undamped would
 * do so at every face of a medium that changes from cell to cell.) What the damping does to the
 * stresses, it does to the strain as well, which the memory variables follow, for the traction by
 * the Riemann state and in the plane of the face by addAnelasticCorrections. Then, both cells lose
 * the energy above; a damping of the stresses alone could add some, also within one material.
 */
namespace seissol::model {

/// Whether the material `T` is a solid without pores: elastic, anisotropic or viscoelastic.
template <typename T>
constexpr bool IsSolid =
    std::is_base_of_v<ElasticMaterial, T> || std::is_same_v<T, AnisotropicMaterial>;

/// The components of the quantities of the material `T` in the coordinates of a face, whose normal
/// is the x axis: the traction, the velocity in the same directions, and those in the plane of the
/// face, which do not enter the Riemann problem.
template <typename T, typename = void>
struct FaceComponents;

/// A solid: the traction is (xx, xy, xz), the stresses in the plane of the face are (yy, zz, yz).
template <typename T>
struct FaceComponents<T, std::enable_if_t<IsSolid<T>>> {
  static constexpr std::array<std::size_t, 3> Traction{0, 3, 5};
  static constexpr std::array<std::size_t, 3> Velocity{6, 7, 8};
  static constexpr std::array<std::size_t, 3> Plane{1, 2, 4};
};

/// A fluid: the pressure and the normal velocity, and the velocity in the plane of the face.
template <>
struct FaceComponents<AcousticMaterial> {
  static constexpr std::array<std::size_t, 1> Traction{0};
  static constexpr std::array<std::size_t, 1> Velocity{1};
  static constexpr std::array<std::size_t, 2> Plane{2, 3};
};

/// One side of a face, for the damping of the Rusanov flux at the face (see the top of this file):
/// `Normals` components of the traction and the velocity, `Planes` in the plane of the face.
template <std::size_t Normals, std::size_t Planes>
struct DampingSide {
  /// What the Rusanov flux damps more than the Godunov flux within the material of the side: of the
  /// jump of the traction, of the velocity, and of the variable e in the plane of the face.
  Eigen::Matrix<double, Normals, Normals> traction;
  Eigen::Matrix<double, Normals, Normals> velocity;
  Eigen::Matrix<double, Planes, Planes> plane;
  /// The variable e in the plane of the face is `compliance` (p - `lateral` t), with the quantities
  /// p in the plane of the face and the traction t.
  Eigen::Matrix<double, Planes, Planes> compliance;
  Eigen::Matrix<double, Planes, Normals> lateral;
};

/// The side of the solid `solid`, given in the coordinates of the face, with the largest wave speed
/// `speed`.
inline DampingSide<3, 3> dampingSide(const AnisotropicMaterial& solid, double speed) {
  // the traction and the stresses in the plane of the face from the strains out of that plane
  Eigen::Matrix3d christoffel;
  christoffel << solid.c11, solid.c16, solid.c15, solid.c16, solid.c66, solid.c56, solid.c15,
      solid.c56, solid.c55;
  Eigen::Matrix3d rest;
  rest << solid.c12, solid.c26, solid.c25, solid.c13, solid.c36, solid.c35, solid.c14, solid.c46,
      solid.c45;
  Eigen::Matrix3d stiffness;
  stiffness << solid.c22, solid.c23, solid.c24, solid.c23, solid.c33, solid.c34, solid.c24,
      solid.c34, solid.c44;
  const Eigen::Matrix3d compliance = christoffel.inverse();
  const Eigen::Matrix3d lateral = rest * compliance;
  stiffness -= lateral * rest.transpose();
  // the impedance is the square root of rho times the Christoffel matrix
  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(solid.rho * christoffel);
  const Eigen::Matrix3d impedance = solver.operatorSqrt();

  DampingSide<3, 3> side;
  side.traction = speed * compliance - solver.operatorInverseSqrt();
  side.velocity = speed * solid.rho * Eigen::Matrix3d::Identity() - impedance;
  side.plane = speed * stiffness;
  side.compliance = stiffness.inverse();
  side.lateral = lateral;
  return side;
}

/// The side of the fluid `fluid` with the largest wave speed `speed`.
inline DampingSide<1, 2> dampingSide(const AcousticMaterial& fluid, double speed) {
  const double impedance = std::sqrt(fluid.rho * fluid.lambda);
  DampingSide<1, 2> side;
  side.traction(0, 0) = speed / fluid.lambda - 1 / impedance;
  side.velocity(0, 0) = speed * fluid.rho - impedance;
  side.plane = speed / fluid.rho * Eigen::Matrix2d::Identity();
  side.compliance = fluid.rho * Eigen::Matrix2d::Identity();
  side.lateral.setZero();
  return side;
}

/// The smaller one of the dampings `first` and `second`, symmetric matrices without negative
/// eigenvalues: in the coordinates in which both are diagonal, the smaller entry of the two. It
/// damps nothing more than any of them.
template <int N>
Eigen::Matrix<double, N, N> smallerDamping(const Eigen::Matrix<double, N, N>& first,
                                           const Eigen::Matrix<double, N, N>& second) {
  using MatrixT = Eigen::Matrix<double, N, N>;
  constexpr double Threshold = 1e-12;
  const Eigen::SelfAdjointEigenSolver<MatrixT> sum(first + second);
  const auto& scale = sum.eigenvalues();
  // the coordinates in which the sum is the identity
  MatrixT basis = MatrixT::Zero();
  MatrixT inverse = MatrixT::Zero();
  for (int i = 0; i < N; ++i) {
    // (without the directions in which neither of them damps anything)
    if (scale(i) > Threshold * std::max(scale(N - 1), 0.0)) {
      basis.col(i) = sum.eigenvectors().col(i) * std::sqrt(scale(i));
      inverse.col(i) = sum.eigenvectors().col(i) / std::sqrt(scale(i));
    }
  }
  // there, the eigenvectors of the one are those of the other, with 1 minus its eigenvalues
  const Eigen::SelfAdjointEigenSolver<MatrixT> share(inverse.transpose() * first * inverse);
  MatrixT smaller = MatrixT::Zero();
  for (int i = 0; i < N; ++i) {
    const double value = share.eigenvalues()(i);
    smaller(i, i) = std::max(std::min(value, 1 - value), 0.0);
  }
  const MatrixT root = basis * share.eigenvectors();
  return root * smaller * root.transpose();
}

/// What the Rusanov flux damps on top of the Godunov flux at a face between two materials, in the
/// quantities of the material `T` and the coordinates of the face.
template <typename T>
struct RusanovDamping {
  static constexpr auto Count = static_cast<int>(T::NumElasticQuantities);
  using Matrix = Eigen::Matrix<double, Count, Count>;

  /// The Riemann state gets minus `state` times the jump of the quantities (those of the cell minus
  /// those of the neighbor): the damping of the traction and the velocity, which, being a part of
  /// the state, reaches the memory variables of a cell as well.
  Matrix state = Matrix::Zero();
  /// The flux gets `planeLocal` times the quantities of the cell and `planeNeighbor` times those of
  /// the neighbor: the damping in the plane of the face.
  Matrix planeLocal = Matrix::Zero();
  Matrix planeNeighbor = Matrix::Zero();
};

/**
 * What the Rusanov flux of a cell of the material `local` damps on top of the Godunov flux at the
 * face to the neighbor `neighbor` (see the top of this file). `rotation` turns the materials into
 * the coordinates of the face (cf. getBondMatrix); `localSpeed` and `neighborSpeed` are their
 * largest wave speeds.
 *
 * It is nothing between two poroelastic materials, whose energy has further parts, and between
 * solids of which one has no shear modulus and stands for a fluid: they keep the damping of the
 * Godunov flux.
 */
template <typename T>
RusanovDamping<T> rusanovDamping(const std::array<double, 36>& rotation,
                                 T& local,
                                 double localSpeed,
                                 T& neighbor,
                                 double neighborSpeed) {
  RusanovDamping<T> damping;
  if constexpr (!std::is_same_v<T, PoroElasticMaterial>) {
    if constexpr (IsSolid<T>) {
      if (testIfAcoustic(local.getMuBar()) || testIfAcoustic(neighbor.getMuBar())) {
        return damping;
      }
    }
    const auto sideOf = [&](T& material, double speed) {
      if constexpr (std::is_base_of_v<ElasticMaterial, T>) {
        return dampingSide(AnisotropicMaterial(static_cast<const ElasticMaterial&>(material)),
                           speed);
      } else {
        return dampingSide(getRotatedMaterialCoefficients(rotation, material), speed);
      }
    };
    using Components = FaceComponents<T>;
    constexpr auto Normals = Components::Traction.size();
    constexpr auto Planes = Components::Plane.size();
    using SideT = DampingSide<Normals, Planes>;
    const SideT here = sideOf(local, localSpeed);
    const SideT there = sideOf(neighbor, neighborSpeed);

    const auto traction = (smallerDamping(here.traction, there.traction) / 2).eval();
    const auto velocity = (smallerDamping(here.velocity, there.velocity) / 2).eval();
    for (std::size_t i = 0; i < Normals; ++i) {
      for (std::size_t j = 0; j < Normals; ++j) {
        damping.state(Components::Velocity[i], Components::Traction[j]) = traction(i, j);
        damping.state(Components::Traction[i], Components::Velocity[j]) = velocity(i, j);
      }
    }

    const auto plane = (smallerDamping(here.plane, there.plane) / 2).eval();
    const auto addPlane = [&](auto& matrix, const SideT& side, double sign) {
      const auto fromPlane = (sign * plane * side.compliance).eval();
      const auto fromTraction = (fromPlane * side.lateral).eval();
      for (std::size_t i = 0; i < Planes; ++i) {
        for (std::size_t j = 0; j < Planes; ++j) {
          matrix(Components::Plane[i], Components::Plane[j]) = fromPlane(i, j);
        }
        for (std::size_t j = 0; j < Normals; ++j) {
          matrix(Components::Plane[i], Components::Traction[j]) = -fromTraction(i, j);
        }
      }
    };
    addPlane(damping.planeLocal, here, 1);
    addPlane(damping.planeNeighbor, there, -1);
  }
  return damping;
}

/// Turns the Godunov state `qGodLocal`, `qGodNeighbor` of a face between two materials into the
/// state of the Rusanov flux, with `damping` as what that flux has on top of the Godunov flux. What
/// the state cannot hold goes into the corrections of the flux `qCorrLocal`, `qCorrNeighbor`. All
/// of them are transposed: row = the quantity that is taken, column = the component that gets it.
template <typename T,
          typename StateLocalT,
          typename StateNeighborT,
          typename CorrectionLocalT,
          typename CorrectionNeighborT>
void addRusanovDamping(const RusanovDamping<T>& damping,
                       StateLocalT& qGodLocal,
                       StateNeighborT& qGodNeighbor,
                       CorrectionLocalT& qCorrLocal,
                       CorrectionNeighborT& qCorrNeighbor) {
  const auto add = [](auto& view, std::size_t from, std::size_t to, double value) {
    using RealT = std::decay_t<decltype(view(from, to))>;
    view(from, to) = static_cast<RealT>(static_cast<double>(view(from, to)) + value);
  };
  for (std::size_t from = 0; from < T::NumElasticQuantities; ++from) {
    for (std::size_t to = 0; to < T::NumElasticQuantities; ++to) {
      add(qGodLocal, from, to, -damping.state(to, from));
      add(qGodNeighbor, from, to, damping.state(to, from));
      add(qCorrLocal, from, to, damping.planeLocal(to, from));
      add(qCorrNeighbor, from, to, damping.planeNeighbor(to, from));
    }
  }
}

/// Whether the materials `first` and `second` of the two sides of a face, with the largest wave
/// speeds `firstSpeed` and `secondSpeed`, have the same waves, so that the Rusanov flux at the face
/// is the one within one material.
inline bool sameWaves(const Material& first,
                      double firstSpeed,
                      const Material& second,
                      double secondSpeed) {
  if (firstSpeed != secondSpeed || first.getDensity() != second.getDensity()) {
    return false;
  }
  std::array<double, 81> firstStiffness{};
  std::array<double, 81> secondStiffness{};
  first.getFullStiffnessTensor(firstStiffness);
  second.getFullStiffnessTensor(secondStiffness);
  return firstStiffness == secondStiffness;
}

} // namespace seissol::model

#endif // SEISSOL_SRC_MODEL_RUSANOVDAMPING_H_
