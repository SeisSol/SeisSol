// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Wolf

#include "Datastructures.h"

#include "Equations/elastic/Model/Datastructures.h"
#include "GeneratedCode/general/init.h"
#include "Model/CommonDatastructures.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <utils/logger.h>
#include <vector>

namespace seissol::model {
double AnisotropicMaterial::getLambdaBar() const {
  return (c11 + c22 + c33) / 3.0 - 2.0 * getMuBar();
}

double AnisotropicMaterial::getMuBar() const { return (c44 + c55 + c66) / 3.0; }

AnisotropicMaterial::AnisotropicMaterial() = default;

AnisotropicMaterial::AnisotropicMaterial(const ElasticMaterial& m)
    : Material(m.rho), c11(m.lambda + 2 * m.mu), c12(m.lambda), c13(m.lambda),
      c22(m.lambda + 2 * m.mu), c23(m.lambda), c33(m.lambda + 2 * m.mu), c44(m.mu), c55(m.mu),
      c66(m.mu) {}

AnisotropicMaterial::AnisotropicMaterial(const std::vector<double>& materialValues)
    : Material(materialValues), c11(materialValues.at(1)), c12(materialValues.at(2)),
      c13(materialValues.at(3)), c14(materialValues.at(4)), c15(materialValues.at(5)),
      c16(materialValues.at(6)), c22(materialValues.at(7)), c23(materialValues.at(8)),
      c24(materialValues.at(9)), c25(materialValues.at(10)), c26(materialValues.at(11)),
      c33(materialValues.at(12)), c34(materialValues.at(13)), c35(materialValues.at(14)),
      c36(materialValues.at(15)), c44(materialValues.at(16)), c45(materialValues.at(17)),
      c46(materialValues.at(18)), c55(materialValues.at(19)), c56(materialValues.at(20)),
      c66(materialValues.at(21)) {}

AnisotropicMaterial::~AnisotropicMaterial() = default;

void AnisotropicMaterial::getFullStiffnessTensor(std::array<double, 81>& fullTensor) const {
  auto stiffnessTensorView =
      seissol::general::init::stiffnessTensor::view::create(fullTensor.data());
  stiffnessTensorView.setZero();
  stiffnessTensorView(0, 0, 0, 0) = c11;
  stiffnessTensorView(0, 0, 0, 1) = c16;
  stiffnessTensorView(0, 0, 0, 2) = c15;
  stiffnessTensorView(0, 0, 1, 0) = c16;
  stiffnessTensorView(0, 0, 1, 1) = c12;
  stiffnessTensorView(0, 0, 1, 2) = c14;
  stiffnessTensorView(0, 0, 2, 0) = c15;
  stiffnessTensorView(0, 0, 2, 1) = c14;
  stiffnessTensorView(0, 0, 2, 2) = c13;
  stiffnessTensorView(0, 1, 0, 0) = c16;
  stiffnessTensorView(0, 1, 0, 1) = c66;
  stiffnessTensorView(0, 1, 0, 2) = c56;
  stiffnessTensorView(0, 1, 1, 0) = c66;
  stiffnessTensorView(0, 1, 1, 1) = c26;
  stiffnessTensorView(0, 1, 1, 2) = c46;
  stiffnessTensorView(0, 1, 2, 0) = c56;
  stiffnessTensorView(0, 1, 2, 1) = c46;
  stiffnessTensorView(0, 1, 2, 2) = c36;
  stiffnessTensorView(0, 2, 0, 0) = c15;
  stiffnessTensorView(0, 2, 0, 1) = c56;
  stiffnessTensorView(0, 2, 0, 2) = c55;
  stiffnessTensorView(0, 2, 1, 0) = c56;
  stiffnessTensorView(0, 2, 1, 1) = c25;
  stiffnessTensorView(0, 2, 1, 2) = c45;
  stiffnessTensorView(0, 2, 2, 0) = c55;
  stiffnessTensorView(0, 2, 2, 1) = c45;
  stiffnessTensorView(0, 2, 2, 2) = c35;
  stiffnessTensorView(1, 0, 0, 0) = c16;
  stiffnessTensorView(1, 0, 0, 1) = c66;
  stiffnessTensorView(1, 0, 0, 2) = c56;
  stiffnessTensorView(1, 0, 1, 0) = c66;
  stiffnessTensorView(1, 0, 1, 1) = c26;
  stiffnessTensorView(1, 0, 1, 2) = c46;
  stiffnessTensorView(1, 0, 2, 0) = c56;
  stiffnessTensorView(1, 0, 2, 1) = c46;
  stiffnessTensorView(1, 0, 2, 2) = c36;
  stiffnessTensorView(1, 1, 0, 0) = c12;
  stiffnessTensorView(1, 1, 0, 1) = c26;
  stiffnessTensorView(1, 1, 0, 2) = c25;
  stiffnessTensorView(1, 1, 1, 0) = c26;
  stiffnessTensorView(1, 1, 1, 1) = c22;
  stiffnessTensorView(1, 1, 1, 2) = c24;
  stiffnessTensorView(1, 1, 2, 0) = c25;
  stiffnessTensorView(1, 1, 2, 1) = c24;
  stiffnessTensorView(1, 1, 2, 2) = c23;
  stiffnessTensorView(1, 2, 0, 0) = c14;
  stiffnessTensorView(1, 2, 0, 1) = c46;
  stiffnessTensorView(1, 2, 0, 2) = c45;
  stiffnessTensorView(1, 2, 1, 0) = c46;
  stiffnessTensorView(1, 2, 1, 1) = c24;
  stiffnessTensorView(1, 2, 1, 2) = c44;
  stiffnessTensorView(1, 2, 2, 0) = c45;
  stiffnessTensorView(1, 2, 2, 1) = c44;
  stiffnessTensorView(1, 2, 2, 2) = c34;
  stiffnessTensorView(2, 0, 0, 0) = c15;
  stiffnessTensorView(2, 0, 0, 1) = c56;
  stiffnessTensorView(2, 0, 0, 2) = c55;
  stiffnessTensorView(2, 0, 1, 0) = c56;
  stiffnessTensorView(2, 0, 1, 1) = c25;
  stiffnessTensorView(2, 0, 1, 2) = c45;
  stiffnessTensorView(2, 0, 2, 0) = c55;
  stiffnessTensorView(2, 0, 2, 1) = c45;
  stiffnessTensorView(2, 0, 2, 2) = c35;
  stiffnessTensorView(2, 1, 0, 0) = c14;
  stiffnessTensorView(2, 1, 0, 1) = c46;
  stiffnessTensorView(2, 1, 0, 2) = c45;
  stiffnessTensorView(2, 1, 1, 0) = c46;
  stiffnessTensorView(2, 1, 1, 1) = c24;
  stiffnessTensorView(2, 1, 1, 2) = c44;
  stiffnessTensorView(2, 1, 2, 0) = c45;
  stiffnessTensorView(2, 1, 2, 1) = c44;
  stiffnessTensorView(2, 1, 2, 2) = c34;
  stiffnessTensorView(2, 2, 0, 0) = c13;
  stiffnessTensorView(2, 2, 0, 1) = c36;
  stiffnessTensorView(2, 2, 0, 2) = c35;
  stiffnessTensorView(2, 2, 1, 0) = c36;
  stiffnessTensorView(2, 2, 1, 1) = c23;
  stiffnessTensorView(2, 2, 1, 2) = c34;
  stiffnessTensorView(2, 2, 2, 0) = c35;
  stiffnessTensorView(2, 2, 2, 1) = c34;
  stiffnessTensorView(2, 2, 2, 2) = c33;
}

// calculate maximal wave speed
double AnisotropicMaterial::getMaxWaveSpeed() const {
  // The plane wave of the direction n and the polarization p has the speed v with
  //   rho v^2 = (n p) : C : (n p).
  // For a stiffness C that is positive semi-definite, this is largest for a longitudinal wave: let
  // a and b be the unit vectors along n + p and n - p, and s = (1 + n . p) / 2. Then, the symmetric
  // part of n p is s a a - (1 - s) b b. The energy of this strain is convex in s, and thus largest
  // at one of the ends of [0, 1], where p = n or p = -n.
  //
  // So, we look for the largest value of the polynomial E(n) = (n n) : C : (n n) on the unit
  // sphere. From several directions, which cover half of the sphere (E(-n) = E(n)), Newton's method
  // climbs up to the next peak. There are no narrow ones for a polynomial of the fourth degree
  // without negative values. For 280000 media, among them ones with several peaks of almost the
  // same height, the speed was at most 4e-7 of its value too low.
  constexpr std::size_t Directions = 25;
  constexpr std::size_t Steps = 5;

  Eigen::Matrix<double, 6, 6> stiffness;
  stiffness << c11, c12, c13, c14, c15, c16, //
      c12, c22, c23, c24, c25, c26,          //
      c13, c23, c33, c34, c35, c36,          //
      c14, c24, c34, c44, c45, c46,          //
      c15, c25, c35, c45, c55, c56,          //
      c16, c26, c36, c46, c56, c66;

  double largest = 0;
  for (std::size_t i = 0; i < Directions; ++i) {
    // a spiral that proceeds by the golden angle
    const double height = (static_cast<double>(i) + 0.5) / static_cast<double>(Directions);
    const double radius = std::sqrt(1 - height * height);
    const double angle = 2 * std::numbers::pi / std::numbers::phi * static_cast<double>(i);
    Eigen::Vector3d n(radius * std::cos(angle), radius * std::sin(angle), height);

    for (std::size_t step = 0;; ++step) {
      // the traction on a plane with the normal n; its transpose maps n to the strain n n
      Eigen::Matrix<double, 3, 6> project;
      project << n(0), 0, 0, 0, n(2), n(1), //
          0, n(1), 0, n(2), 0, n(0),        //
          0, 0, n(2), n(1), n(0), 0;
      const Eigen::Matrix<double, 3, 6> projectedStiffness = project * stiffness;
      const Eigen::Matrix<double, 6, 1> stress = projectedStiffness.transpose() * n;
      const Eigen::Vector3d traction = project * stress;
      const double modulus = n.dot(traction);
      largest = std::max(largest, modulus);
      if (step == Steps) {
        break;
      }

      // the slope and the curvature of E / 4 along the sphere, in the plane that touches it at n
      Eigen::Matrix3d stressMatrix;
      stressMatrix << stress(0), stress(5), stress(4), //
          stress(5), stress(1), stress(3),             //
          stress(4), stress(3), stress(2);
      const Eigen::Matrix3d christoffel = projectedStiffness * project.transpose();
      Eigen::Matrix<double, 3, 2> tangents;
      tangents.col(0) = n.unitOrthogonal();
      tangents.col(1) = n.cross(tangents.col(0));
      const Eigen::Vector2d slope = tangents.transpose() * traction;
      // (two statements, as icpx 2024.2 with -fiopenmp gets the values of a single one wrong)
      Eigen::Matrix2d curvature =
          tangents.transpose() * (stressMatrix + 2 * christoffel) * tangents;
      curvature.diagonal().array() -= modulus;

      // Newton's step, but uphill along both of the main axes of the curvature, whatever its sign
      // is. Where E is flat, there is nowhere to go.
      Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> axes;
      axes.computeDirect(curvature);
      const Eigen::Vector2d steepness = axes.eigenvalues().cwiseAbs().cwiseMax(1e-8 * modulus);
      const Eigen::Vector2d newton =
          axes.eigenvectors() * (axes.eigenvectors().transpose() * slope).cwiseQuotient(steepness);
      constexpr double LargestMove = 0.5;
      n += tangents * newton * std::min(1.0, LargestMove / newton.norm());
      n.normalize();
    }
  }
  return std::sqrt(largest / rho);
}

// calculate P-wave speed based on averaged material parameters
double AnisotropicMaterial::getPWaveSpeed() const {
  const double muBar = (c44 + c55 + c66) / 3.0;
  const double lambdaBar = (c11 + c22 + c33) / 3.0 - 2.0 * muBar;
  return std::sqrt((lambdaBar + 2 * muBar) / rho);
}

// calculate S-wave speed based on averaged material parameters
double AnisotropicMaterial::getSWaveSpeed() const {
  const double muBar = (c44 + c55 + c66) / 3.0;
  return std::sqrt(muBar / rho);
}

MaterialType AnisotropicMaterial::getMaterialType() const { return MaterialType::Anisotropic; }

void AnisotropicMaterial::setLameParameters(double /*mu*/, double /*lambda*/) {
  // no idea.
  logError() << "Setting the Lamé parameters for anisotropic materials is not yet implemented.";
}

} // namespace seissol::model
