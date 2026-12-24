// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Model/RusanovDamping.h"

#include "Equations/Datastructures.h"
#include "Equations/anisotropic/Model/Impedance.h"
#include "Equations/anisotropic/Model/Setup.h" // IWYU pragma: keep
#include "Model/Common.h"
#include "Model/CommonDatastructures.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <type_traits>

namespace seissol::model {

namespace {

/// The components of the quantities `QuantitiesT` of a Riemann problem in the coordinates of its
/// face, whose normal is the x axis: the traction, the velocity in the same directions, and those
/// in the plane of the face, which do not enter the Riemann problem.
template <typename QuantitiesT>
struct FaceComponents;

/// A solid: the traction is (xx, xy, xz), the stresses in the plane of the face are (yy, zz, yz).
template <>
struct FaceComponents<ElasticMaterial> {
  static constexpr std::array<Eigen::Index, 3> Traction{0, 3, 5};
  static constexpr std::array<Eigen::Index, 3> Velocity{6, 7, 8};
  static constexpr std::array<Eigen::Index, 3> Plane{1, 2, 4};
};

/// A fluid: the pressure and the normal velocity, and the velocity in the plane of the face.
template <>
struct FaceComponents<AcousticMaterial> {
  static constexpr std::array<Eigen::Index, 1> Traction{0};
  static constexpr std::array<Eigen::Index, 1> Velocity{1};
  static constexpr std::array<Eigen::Index, 2> Plane{2, 3};
};

/// One side of a face, for the damping of the Rusanov flux at the face (see RusanovDamping.h).
template <typename QuantitiesT>
struct DampingSide {
  static constexpr auto Normals = static_cast<int>(FaceComponents<QuantitiesT>::Traction.size());
  static constexpr auto Planes = static_cast<int>(FaceComponents<QuantitiesT>::Plane.size());
  using NormalMatrix = Eigen::Matrix<double, Normals, Normals>;
  using PlaneMatrix = Eigen::Matrix<double, Planes, Planes>;
  using LateralMatrix = Eigen::Matrix<double, Planes, Normals>;

  /// What the Rusanov flux damps more than the Godunov flux within the material of the side: of the
  /// jump of the traction, of the velocity, and of the variable e in the plane of the face.
  NormalMatrix traction;
  NormalMatrix velocity;
  PlaneMatrix plane;
  /// The variable e in the plane of the face is `compliance` (p - `lateral` t), with the quantities
  /// p in the plane of the face and the traction t.
  PlaneMatrix compliance;
  LateralMatrix lateral;
};

/// The side of the solid `solid`, given in the coordinates of the face, with the largest wave speed
/// `speed`.
DampingSide<ElasticMaterial> dampingSide(const AnisotropicMaterial& solid, double speed) {
  using ImpedanceT = ImpedanceCompute<AnisotropicMaterial>;
  const Eigen::Matrix3d christoffel = ImpedanceT::christoffelMatrix(solid);
  const Eigen::Matrix3d admittance = ImpedanceT::admittance(solid);
  const Eigen::Matrix3d lateral = ImpedanceT::lateralStressFromChristoffel(solid);
  Eigen::Matrix3d stiffness;
  stiffness << solid.c22, solid.c23, solid.c24, solid.c23, solid.c33, solid.c34, solid.c24,
      solid.c34, solid.c44;
  stiffness -= lateral * christoffel * lateral.transpose();

  return {.traction = speed * christoffel.inverse() - admittance,
          .velocity = speed * solid.rho * Eigen::Matrix3d::Identity() - admittance.inverse(),
          .plane = speed * stiffness,
          .compliance = stiffness.inverse(),
          .lateral = lateral};
}

/// The side of the fluid `fluid` with the largest wave speed `speed`.
DampingSide<AcousticMaterial> dampingSide(const AcousticMaterial& fluid, double speed) {
  using SideT = DampingSide<AcousticMaterial>;
  const double impedance = std::sqrt(fluid.rho * fluid.lambda);
  return {.traction = SideT::NormalMatrix::Constant(speed / fluid.lambda - 1 / impedance),
          .velocity = SideT::NormalMatrix::Constant(speed * fluid.rho - impedance),
          .plane = speed / fluid.rho * Eigen::Matrix2d::Identity(),
          .compliance = fluid.rho * Eigen::Matrix2d::Identity(),
          .lateral = SideT::LateralMatrix::Zero()};
}

/// The side of the material `material` of the family with the quantities `QuantitiesT`, with the
/// largest wave speed `speed`. `rotation` turns the material into the coordinates of the face.
template <typename QuantitiesT>
DampingSide<QuantitiesT> sideOf([[maybe_unused]] const std::array<double, 36>& rotation,
                                const Material& material,
                                double speed) {
  if constexpr (std::is_same_v<QuantitiesT, AcousticMaterial>) {
    return dampingSide(dynamic_cast<const AcousticMaterial&>(material), speed);
  } else {
    if (const auto* solid = dynamic_cast<const AnisotropicMaterial*>(&material); solid != nullptr) {
      return dampingSide(getRotatedMaterialCoefficients(rotation, *solid), speed);
    }
    // (an isotropic solid is the same in all coordinates)
    return dampingSide(AnisotropicMaterial(dynamic_cast<const ElasticMaterial&>(material)), speed);
  }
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

} // namespace

template <typename QuantitiesT>
RusanovDamping<QuantitiesT> rusanovDamping(const std::array<double, 36>& rotation,
                                           const Material& local,
                                           double localSpeed,
                                           const Material& neighbor,
                                           double neighborSpeed) {
  RusanovDamping<QuantitiesT> damping;
  if constexpr (!std::is_same_v<QuantitiesT, PoroElasticMaterial>) {
    if constexpr (std::is_same_v<QuantitiesT, ElasticMaterial>) {
      if (testIfAcoustic(local.getMuBar()) || testIfAcoustic(neighbor.getMuBar())) {
        return damping;
      }
    }
    const auto here = sideOf<QuantitiesT>(rotation, local, localSpeed);
    const auto there = sideOf<QuantitiesT>(rotation, neighbor, neighborSpeed);
    using SideT = DampingSide<QuantitiesT>;
    using Components = FaceComponents<QuantitiesT>;

    const typename SideT::NormalMatrix traction = smallerDamping(here.traction, there.traction) / 2;
    const typename SideT::NormalMatrix velocity = smallerDamping(here.velocity, there.velocity) / 2;
    for (int i = 0; i < SideT::Normals; ++i) {
      for (int j = 0; j < SideT::Normals; ++j) {
        damping.state(Components::Velocity[i], Components::Traction[j]) = traction(i, j);
        damping.state(Components::Traction[i], Components::Velocity[j]) = velocity(i, j);
      }
    }

    const typename SideT::PlaneMatrix plane = smallerDamping(here.plane, there.plane) / 2;
    const auto addPlane = [&](auto& matrix, const SideT& side, double sign) {
      const typename SideT::PlaneMatrix fromPlane = sign * plane * side.compliance;
      const typename SideT::LateralMatrix fromTraction = fromPlane * side.lateral;
      for (int i = 0; i < SideT::Planes; ++i) {
        for (int j = 0; j < SideT::Planes; ++j) {
          matrix(Components::Plane[i], Components::Plane[j]) = fromPlane(i, j);
        }
        for (int j = 0; j < SideT::Normals; ++j) {
          matrix(Components::Plane[i], Components::Traction[j]) = -fromTraction(i, j);
        }
      }
    };
    addPlane(damping.planeLocal, here, 1);
    addPlane(damping.planeNeighbor, there, -1);
  }
  return damping;
}

template RusanovDamping<ElasticMaterial> rusanovDamping<ElasticMaterial>(
    const std::array<double, 36>&, const Material&, double, const Material&, double);
template RusanovDamping<AcousticMaterial> rusanovDamping<AcousticMaterial>(
    const std::array<double, 36>&, const Material&, double, const Material&, double);
template RusanovDamping<PoroElasticMaterial> rusanovDamping<PoroElasticMaterial>(
    const std::array<double, 36>&, const Material&, double, const Material&, double);

bool sameWaves(const Material& first,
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
