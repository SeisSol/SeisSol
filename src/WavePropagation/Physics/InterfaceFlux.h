// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_INTERFACEFLUX_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_INTERFACEFLUX_H_

#include "Core/Common/Constants.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>

/**
 * The state at a point of a face in the interface variables of a cell, in the global coordinates:
 * what the corrector of a face reads of the two traces and hands to the lift, where the flux of
 * the face is stated at its points in the traction and the velocity there.
 *
 * With the scaled normal N of the point, the outward normal n times the scale s of the flux there,
 * the variables of a cell are
 *
 * - for a solid, the scaled traction t = sigma N and the velocity v (6);
 * - for a fluid, its pressure (mean stress) p' and the scaled normal velocity v.N (2);
 * - for a poroelastic solid, t = sigma N and -p, v and the scaled normal filtration velocity
 *   q.N (8);
 *
 * the ones like a traction first, and after them, in the same order, the ones like a velocity that
 * they do work with. The normal flux of a state reads nothing else of it (interfaceFlux in the
 * generator), whatever the direction of the face. The state at the face is the one of
 * FaceCoupling.h, whose variables T and U stand here in the global coordinates, the traction and
 * the velocity as vectors, so that no frame of the face is needed.
 */
namespace seissol::model {

/// The interface variables of a cell of the material `MaterialT` (see the top of this file).
template <typename MaterialT>
struct InterfaceVariables {
  static constexpr bool Fluid = std::is_same_v<RiemannQuantitiesOf<MaterialT>, AcousticMaterial>;
  static constexpr bool Porous =
      std::is_same_v<RiemannQuantitiesOf<MaterialT>, PoroElasticMaterial>;

  /// The variables like a traction, and as many like a velocity: three of a solid, and one more
  /// where it is porous.
  static constexpr std::size_t SolidPairs = Porous ? 4 : 3;
  static constexpr std::size_t Pairs = Fluid ? 1 : SolidPairs;
  static constexpr std::size_t Count = 2 * Pairs;

  using Matrix = Eigen::Matrix<double, Count, Count>;
  using Vector = Eigen::Matrix<double, Count, 1>;
};

/// The impedance of a half space of the material `material` at a face with the unit normal
/// `normal`, in the interface variables T and U in the global coordinates (see FaceCoupling.h).
template <typename MaterialT>
InterfaceImpedance interfaceImpedance(const MaterialT& material, const Eigen::Vector3d& normal) {
  InterfaceImpedance impedance = InterfaceImpedance::Zero();
  if constexpr (std::is_same_v<RiemannMaterialOf<MaterialT>, AnisotropicMaterial>) {
    // the square root of the density times the Christoffel matrix of the normal, whose entries are
    // C_ijkl n_j n_l; the stiffness in the Voigt order of its parameters (xx, yy, zz, yz, xz, xy)
    Eigen::Matrix<double, 6, 6> stiffness;
    stiffness << material.c11, material.c12, material.c13, material.c14, material.c15, material.c16,
        material.c12, material.c22, material.c23, material.c24, material.c25, material.c26,
        material.c13, material.c23, material.c33, material.c34, material.c35, material.c36,
        material.c14, material.c24, material.c34, material.c44, material.c45, material.c46,
        material.c15, material.c25, material.c35, material.c45, material.c55, material.c56,
        material.c16, material.c26, material.c36, material.c46, material.c56, material.c66;
    Eigen::Matrix<double, 3, 6> onNormal;
    onNormal << normal(0), 0, 0, 0, normal(2), normal(1), //
        0, normal(1), 0, normal(2), 0, normal(0),         //
        0, 0, normal(2), normal(1), normal(0), 0;
    const Eigen::Matrix3d christoffel = onNormal * stiffness * onNormal.transpose();
    impedance.topLeftCorner<3, 3>() =
        Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d>(material.rho * christoffel).operatorSqrt();
  } else {
    // isotropic: the one of a face with the normal along x, turned to the normal
    const InterfaceImpedance local = faceImpedance(material);
    impedance.topLeftCorner<3, 3>() = local(1, 1) * Eigen::Matrix3d::Identity() +
                                      (local(0, 0) - local(1, 1)) * normal * normal.transpose();
    impedance.block<3, 1>(0, 3) = local(0, 3) * normal;
    impedance.block<1, 3>(3, 0) = local(3, 0) * normal.transpose();
    impedance(3, 3) = local(3, 3);
  }
  return impedance;
}

/// The interface variables T and U of a face in the global coordinates (rows) from the variables
/// of a cell of the material `MaterialT` at a point with the scaled normal `normal` (columns).
template <typename MaterialT>
Eigen::Matrix<double, 8, InterfaceVariables<MaterialT>::Count>
    fromInterfaceVariables(const Eigen::Vector3d& normal) {
  using Variables = InterfaceVariables<MaterialT>;
  const double scale = normal.norm();
  Eigen::Matrix<double, 8, Variables::Count> map =
      Eigen::Matrix<double, 8, Variables::Count>::Zero();
  if constexpr (Variables::Fluid) {
    // the pressure is both the normal stress and the pore pressure; of the velocity, the normal one
    map.template block<3, 1>(0, 0) = normal / scale;
    map(3, 0) = 1;
    map.template block<3, 1>(4, 1) = normal / (scale * scale);
  } else {
    for (int i = 0; i < 3; ++i) {
      map(i, i) = 1 / scale;
      map(4 + i, Variables::Pairs + i) = 1;
    }
    if constexpr (Variables::Porous) {
      map(3, 3) = 1;
      map(7, 7) = 1 / scale;
    }
  }
  return map;
}

/// The variables of a cell of the material `MaterialT` at a point with the scaled normal `normal`
/// (rows) from the interface variables T and U in the global coordinates (columns).
template <typename MaterialT>
Eigen::Matrix<double, InterfaceVariables<MaterialT>::Count, 8>
    toInterfaceVariables(const Eigen::Vector3d& normal) {
  using Variables = InterfaceVariables<MaterialT>;
  const double scale = normal.norm();
  Eigen::Matrix<double, Variables::Count, 8> map =
      Eigen::Matrix<double, Variables::Count, 8>::Zero();
  if constexpr (Variables::Fluid) {
    // it moves with the frame of the other side and with the filtration there
    map(0, 3) = 1;
    map.template block<1, 3>(1, 4) = normal.transpose();
    map(1, 7) = scale;
  } else {
    for (int i = 0; i < 3; ++i) {
      map(i, i) = scale;
      map(Variables::Pairs + i, 4 + i) = 1;
    }
    if constexpr (Variables::Porous) {
      map(3, 3) = 1;
      map(7, 7) = scale;
    }
  }
  return map;
}

/// The state at a face, y* = own y_own + neighbor y_neighbor, each side in its own variables.
template <typename MaterialT, typename NeighborT>
struct InterfaceState {
  InterfaceVariables<MaterialT>::Matrix own;
  Eigen::Matrix<double, InterfaceVariables<MaterialT>::Count, InterfaceVariables<NeighborT>::Count>
      neighbor;
};

/// The state at a point of a face with the scaled normal `normal` between a cell of the material
/// `own` and a neighbor of the material `neighbor`, with a skin of the conductance `conductance`
/// between them: the solution of the Riemann problem there (see FaceCoupling.h).
template <typename MaterialT, typename NeighborT>
InterfaceState<MaterialT, NeighborT> interfaceState(const MaterialT& own,
                                                    const NeighborT& neighbor,
                                                    const Eigen::Vector3d& normal,
                                                    double conductance) {
  InterfaceState<MaterialT, NeighborT> state;
  const Eigen::Vector3d unit = normal.normalized();
  if constexpr (InterfaceVariables<MaterialT>::Fluid && InterfaceVariables<NeighborT>::Fluid) {
    // two fluids: the impedances of both act on the one normal velocity
    const double scale = normal.norm();
    const double zOwn = interfaceImpedance(own, unit)(3, 3);
    const double zNeighbor = interfaceImpedance(neighbor, unit)(3, 3);
    const double sum = zOwn + zNeighbor;
    state.neighbor << zOwn / sum, zOwn * zNeighbor / (sum * scale), //
        scale / sum, zNeighbor / sum;
    state.own = InterfaceVariables<MaterialT>::Matrix::Identity() - state.neighbor;
  } else {
    const auto godunov = interfaceGodunov(
        interfaceImpedance(own, unit), interfaceImpedance(neighbor, unit), conductance);
    const auto out = toInterfaceVariables<MaterialT>(normal);
    state.own = out * godunov.local * fromInterfaceVariables<MaterialT>(normal);
    state.neighbor = out * godunov.neighbor * fromInterfaceVariables<NeighborT>(normal);
  }
  return state;
}

/// The part of the cell in the state at a point of a face with the scaled normal `normal` of the
/// type `faceType` that has no neighbor. At a free surface it is the whole state: no traction, and
/// no pore pressure. At any other face it is the part of the cell next to a half space of its own
/// material, whose state the boundary condition gives (none at an outflow).
template <typename MaterialT>
InterfaceVariables<MaterialT>::Matrix
    boundaryInterfaceState(const MaterialT& own, const Eigen::Vector3d& normal, FaceType faceType) {
  using Variables = InterfaceVariables<MaterialT>;
  if (faceType == FaceType::FreeSurface) {
    // T* = 0, so U* = U - Z^-1 T
    typename Variables::Matrix state = Variables::Matrix::Zero();
    const double scale = normal.norm();
    const InterfaceImpedance impedance = interfaceImpedance(own, normal / scale);
    constexpr auto Pairs = Variables::Pairs;
    state.template bottomRightCorner<Pairs, Pairs>().setIdentity();
    if constexpr (Variables::Fluid) {
      state(1, 0) = -scale / impedance(3, 3);
    } else if constexpr (Variables::Porous) {
      const Eigen::Vector4d toUnit(1 / scale, 1 / scale, 1 / scale, 1);
      const Eigen::Vector4d toScaled(1, 1, 1, scale);
      state.template bottomLeftCorner<4, 4>() =
          -(toScaled.asDiagonal() * impedance.inverse() * toUnit.asDiagonal());
    } else {
      state.template bottomLeftCorner<3, 3>() =
          -impedanceInverse(impedance.topLeftCorner<3, 3>()) / scale;
    }
    return state;
  }
  return interfaceState(own, own, normal, Variables::Porous ? Unsealed : 0.0).own;
}

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_INTERFACEFLUX_H_
