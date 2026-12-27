// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Equations/Datastructures.h"
#include "Equations/Setup.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Model/Common.h"
#include "Model/CommonDatastructures.h"
#include "Model/RusanovDamping.h"
#include "TestHelper.h"
#include "Values.h"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <array>
#include <limits>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace rusanovdampingtest {

using MaterialT = model::MaterialT;
constexpr bool IsFluid = std::is_same_v<MaterialT, model::AcousticMaterial>;
constexpr auto Count = static_cast<int>(MaterialT::NumElasticQuantities);
constexpr int Stresses = IsFluid ? 1 : 6;
using Matrix = Eigen::Matrix<double, Count, Count>;
using Vector = Eigen::Matrix<double, Count, 1>;

constexpr double Epsilon = 1e3 * std::numeric_limits<real>::epsilon();

/// Pairs of different materials.
inline std::vector<std::array<MaterialT, 2>> pairs() {
  const MaterialT first(SolutionData<MaterialT>::MaterialVal1);
  const MaterialT second(SolutionData<MaterialT>::MaterialVal2);
  std::vector<std::array<MaterialT, 2>> result{{first, second}};
  if constexpr (std::is_same_v<MaterialT, model::AnisotropicMaterial>) {
    // solids without any symmetry
    const MaterialT hard(std::vector<double>{2700, 98e9, 35e9, 33e9,   2e9,   -1e9, 1.5e9, 96e9,
                                             34e9, 1e9,  2e9,  -1.5e9, 99e9,  -2e9, 1e9,   2e9,
                                             31e9, 1e9,  -1e9, 33e9,   0.5e9, 32e9});
    const MaterialT soft(std::vector<double>{2300, 40e9, 18e9, 17e9, -1.5e9, 2e9, 1e9,  44e9,
                                             19e9, -2e9, 1e9,  1e9,  38e9,   1e9, -1e9, 1.5e9,
                                             11e9, -1e9, 1e9,  12e9, 0.7e9,  13e9});
    result.push_back({first, hard});
    result.push_back({soft, hard});
  }
  return result;
}

/// The rotation of a material into the coordinates of the face as a cell sees it: its normal is the
/// x axis for the cell (`sign` = 1), and points against it for the neighbor (`sign` = -1).
inline std::array<double, 36> rotationOf(double sign) {
  const VrtxCoords normal{sign, 0, 0};
  const VrtxCoords tangent1{0, sign, 0};
  const VrtxCoords tangent2{0, 0, 1};
  std::array<double, 36> rotation{};
  model::getBondMatrix(normal, tangent1, tangent2, rotation);
  return rotation;
}

/// From the coordinates of the cell to those of the neighbor.
inline Matrix toNeighbor() {
  Vector signs = Vector::Ones();
  if constexpr (!IsFluid) {
    signs(4) = -1;
    signs(5) = -1;
  }
  signs(Stresses) = -1;
  signs(Stresses + 1) = -1;
  return signs.asDiagonal();
}

/// A quantity divided by its scale has the unit of a velocity.
inline Matrix scales() {
  Vector result = Vector::Ones();
  result.template head<Stresses>().setConstant(1e7);
  return result.asDiagonal();
}

/// The matrix from the strains (the shear strains twice) to the stresses, both in the order xx, yy,
/// zz, xy, yz, xz.
inline Eigen::Matrix<double, 6, 6> stiffnessOf(const MaterialT& material) {
  constexpr std::array<std::array<int, 2>, 6> Pairs{
      {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}}};
  std::array<double, 81> tensor{};
  material.getFullStiffnessTensor(tensor);
  Eigen::Matrix<double, 6, 6> stiffness;
  for (int i = 0; i < 6; ++i) {
    for (int j = 0; j < 6; ++j) {
      stiffness(i, j) =
          tensor.at(Pairs[i][0] + 3 * Pairs[i][1] + 9 * Pairs[j][0] + 27 * Pairs[j][1]);
    }
  }
  return stiffness;
}

/// The Jacobian along the x axis.
inline Matrix jacobian(const MaterialT& material) {
  Matrix result = Matrix::Zero();
  if constexpr (IsFluid) {
    result(0, 1) = -material.getLambdaBar();
    result(1, 0) = -1 / material.rho;
  } else {
    const auto stiffness = stiffnessOf(material);
    const std::array<int, 3> traction{0, 3, 5};
    for (int i = 0; i < 3; ++i) {
      result.template block<6, 1>(0, 6 + i) = -stiffness.col(traction[i]);
      result(6 + i, traction[i]) = -1 / material.rho;
    }
  }
  return result;
}

/// The matrix E of the energy density q E q / 2.
inline Matrix energyOf(const MaterialT& material) {
  Matrix energy = material.rho * Matrix::Identity();
  if constexpr (IsFluid) {
    energy(0, 0) = 1 / material.getLambdaBar();
  } else {
    energy.template topLeftCorner<6, 6>() = stiffnessOf(material).inverse();
  }
  return energy;
}

/// The state that an exact solution has in the material `material` next to the face: the traction,
/// the velocity and the strain in the plane of the face (in a fluid: the momentum along it) are
/// those of its other side as well.
inline Vector solutionIn(const MaterialT& material) {
  Vector state;
  if constexpr (IsFluid) {
    state << -3e6, 0.4, -900 / material.rho, 200 / material.rho;
  } else {
    const Eigen::Vector3d traction(3e6, -2e6, 1e6);
    const Eigen::Vector3d planeStrain(4e-5, -7e-5, 2e-5);
    // the order: the components of the traction, then those in the plane of the face
    const std::array<int, 6> order{0, 3, 5, 1, 2, 4};
    const auto stiffness = stiffnessOf(material);
    Eigen::Matrix<double, 6, 6> sorted;
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        sorted(i, j) = stiffness(order[i], order[j]);
      }
    }
    const Eigen::Matrix3d normalStiffness = sorted.topLeftCorner<3, 3>();
    const Eigen::Vector3d fromPlane = sorted.topRightCorner<3, 3>() * planeStrain;
    Eigen::Matrix<double, 6, 1> strain;
    strain.head<3>() = normalStiffness.inverse() * (traction - fromPlane);
    strain.tail<3>() = planeStrain;
    const Eigen::Matrix<double, 6, 1> stress = sorted * strain;
    for (int i = 0; i < 6; ++i) {
      state(order[i]) = stress(i);
    }
    state.template tail<3>() << 0.4, -0.9, 0.2;
  }
  return state;
}

/// The Rusanov flux out of a cell between two materials: from the quantities of the cell, and from
/// those of the neighbor.
struct Flux {
  Matrix fromCell;
  Matrix fromNeighbor;
};

/// The Rusanov flux out of a cell of the material `local`, in the coordinates of the face as the
/// cell sees it (see rotationOf).
inline Flux fluxAtJump(double sign, MaterialT local, MaterialT neighbor) {
  real stateLocalData[tensor::QgodLocal::size()]{};
  real stateNeighborData[tensor::QgodNeighbor::size()]{};
  real correctionLocalData[tensor::QcorrLocal::size()]{};
  real correctionNeighborData[tensor::QcorrNeighbor::size()]{};
  auto stateLocal = init::QgodLocal::view::create(stateLocalData);
  auto stateNeighbor = init::QgodNeighbor::view::create(stateNeighborData);
  auto correctionLocal = init::QcorrLocal::view::create(correctionLocalData);
  auto correctionNeighbor = init::QcorrNeighbor::view::create(correctionNeighborData);

  const auto rotation = rotationOf(sign);
  const auto rotatedLocal = model::getRotatedMaterialCoefficients(rotation, local);
  const auto rotatedNeighbor = model::getRotatedMaterialCoefficients(rotation, neighbor);
  model::getTransposedGodunovState(
      rotatedLocal, rotatedNeighbor, FaceType::Regular, stateLocal, stateNeighbor);
  const auto damping = model::rusanovDamping(
      rotation, local, local.getMaxWaveSpeed(), neighbor, neighbor.getMaxWaveSpeed());
  model::addRusanovDamping(damping, stateLocal, stateNeighbor, correctionLocal, correctionNeighbor);

  const auto matrixOf = [](auto& view) {
    Matrix matrix;
    for (int from = 0; from < Count; ++from) {
      for (int to = 0; to < Count; ++to) {
        matrix(to, from) = static_cast<double>(view(from, to));
      }
    }
    return matrix;
  };
  const Matrix normal = jacobian(rotatedLocal);
  return {normal * matrixOf(stateLocal) + matrixOf(correctionLocal),
          normal * matrixOf(stateNeighbor) + matrixOf(correctionNeighbor)};
}

} // namespace rusanovdampingtest

TEST_CASE("The Rusanov flux between two materials") {
  using namespace rusanovdampingtest;

  if constexpr (std::is_same_v<MaterialT, model::PoroElasticMaterial>) {
    // its damping is that of the Godunov flux
    MaterialT local(SolutionData<MaterialT>::MaterialVal1);
    MaterialT neighbor(SolutionData<MaterialT>::MaterialVal2);
    const auto damping = model::rusanovDamping(rotationOf(1), local, 6000, neighbor, 4000);
    CHECK(damping.state.isZero(0));
    CHECK(damping.planeLocal.isZero(0));
    CHECK(damping.planeNeighbor.isZero(0));
  } else {
    for (const auto& [local, neighbor] : pairs()) {
      const auto unitless = [](const Matrix& matrix) -> Matrix {
        return scales().inverse() * matrix * scales();
      };

      // between equal materials, it is the one within the material
      {
        const auto flux = fluxAtJump(1, local, local);
        const Matrix centered = jacobian(local) / 2;
        const double speed = local.getMaxWaveSpeed();
        const Matrix damping = speed / 2 * Matrix::Identity();
        const double tolerance = Epsilon * speed;
        CHECK(unitless(flux.fromCell - (centered + damping)).cwiseAbs().maxCoeff() < tolerance);
        CHECK(unitless(flux.fromNeighbor - (centered - damping)).cwiseAbs().maxCoeff() < tolerance);
        CHECK(model::sameWaves(local, speed, local, speed));
        CHECK(!model::sameWaves(local, speed, neighbor, neighbor.getMaxWaveSpeed()));
      }

      const auto flux = fluxAtJump(1, local, neighbor);
      const Matrix normal = jacobian(local);

      // an exact solution has its own flux
      const Vector solution = solutionIn(local);
      const Vector otherSolution = solutionIn(neighbor);
      const Vector expected = scales().inverse() * normal * solution;
      const Vector computed =
          scales().inverse() * (flux.fromCell * solution + flux.fromNeighbor * otherSolution);
      CHECK((computed - expected).cwiseAbs().maxCoeff() < Epsilon * expected.cwiseAbs().maxCoeff());

      // both cells together never gain energy: the flux of a cell minus the half of its own that
      // the volume integral gives back, as a quadratic form of the quantities of both cells
      MaterialT unrotated = neighbor;
      const auto turned = model::getRotatedMaterialCoefficients(rotationOf(-1), unrotated);
      const auto otherFlux = fluxAtJump(-1, neighbor, local);
      const Matrix energy = energyOf(local);
      const Matrix otherEnergy = toNeighbor() * energyOf(turned);
      Eigen::Matrix<double, 2 * Count, 2 * Count> loss;
      loss << scales() * energy * (flux.fromCell - normal / 2) * scales(),
          scales() * energy * flux.fromNeighbor * scales(),
          scales() * otherEnergy * otherFlux.fromNeighbor * toNeighbor() * scales(),
          scales() * otherEnergy * (otherFlux.fromCell - jacobian(turned) / 2) * toNeighbor() *
              scales();
      const Eigen::MatrixXd form = (loss + loss.transpose()) / 2;
      const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(form);
      CHECK(solver.eigenvalues().minCoeff() > -Epsilon * form.cwiseAbs().maxCoeff());
    }
  }
}

TEST_CASE("The memory variables follow the corrections of the flux") {
  using namespace rusanovdampingtest;

  // they get the strain that belongs to what a correction does to the stresses
  if constexpr (MaterialT::Mechanisms > 0) {
    const MaterialT material(SolutionData<MaterialT>::MaterialVal1);
    real data[tensor::QcorrLocal::size()]{};
    auto correction = init::QcorrLocal::view::create(data);
    Eigen::MatrixXd stress(6, Count);
    for (int from = 0; from < Count; ++from) {
      for (int to = 0; to < 6; ++to) {
        stress(to, from) = 1 + 0.7 * to * to - 1.3 * from * (to - 2);
        correction(from, to) = static_cast<real>(stress(to, from));
      }
    }
    model::addAnelasticCorrections(material, correction);
    Eigen::MatrixXd strain(6, Count);
    for (int from = 0; from < Count; ++from) {
      for (int to = 0; to < 6; ++to) {
        // (the shear strains count twice, see stiffnessOf)
        strain(to, from) = (to < 3 ? 1 : 2) * correction(from, Count + to);
        CHECK(correction(from, to) == static_cast<real>(stress(to, from)));
      }
    }
    const Eigen::MatrixXd difference = stiffnessOf(material) * strain - stress;
    CHECK(difference.cwiseAbs().maxCoeff() < Epsilon * stress.cwiseAbs().maxCoeff());
  }
}

} // namespace seissol::unit_test
