// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Wolf

#include "Datastructures.h"

#include "GeneratedCode/general/init.h"
#include "GeneratedCode/general/kernel.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <Eigen/Core>
#include <Eigen/Dense>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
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
  // Wavespeeds for anisotropic materials depend on the direction of propagation.
  // An analytic solution for the maximal wave speed is hard to obtain.
  // Instead of solving an optimization problem we sample the velocitiy for
  // different directions and take the maximum.
  const auto samplingDirections = seissol::general::init::samplingDirections::view::create(
      seissol::general::init::samplingDirections::Values);

  Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 3, 3>> saes;

  double maxEv = 0;

  std::array<double, 81> fullTensor{};
  getFullStiffnessTensor(fullTensor);
  seissol::general::kernel::computeChristoffel computeChristoffel;
  computeChristoffel.stiffnessTensor = fullTensor.data();

  for (unsigned j = 0; j < 200; ++j) {
    double n[3] = {samplingDirections(j, 0), samplingDirections(j, 1), samplingDirections(j, 2)};
    // the directions are stored with six digits and are unit vectors to about 1e-6 only; the
    // Christoffel matrix scales with the square of their length, the wave speed with the length
    const double length = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (auto& component : n) {
      component /= length;
    }
    double m[9];
    computeChristoffel.direction = n;
    computeChristoffel.christoffel = m;
    computeChristoffel.execute();

    saes.compute(Eigen::Matrix<double, 3, 3>(m).cast<double>());
    auto eigenvalues = saes.eigenvalues();
    for (unsigned i = 0; i < 3; ++i) {
      maxEv = std::max(eigenvalues(i), maxEv);
    }
  }
  return std::sqrt(maxEv / rho);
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

std::optional<std::array<std::array<double, 6>, 6>> AnisotropicMaterial::getCompliance() const {
  // The c_IJ follow the standard Voigt numbering (1=xx, 2=yy, 3=zz, 4=yz, 5=xz, 6=xy), as can be
  // read off getTransposedCoefficientMatrix in anisotropic/Setup.h, and the quantities the order
  // xx, yy, zz, xy, yz, xz.
  constexpr std::array<std::size_t, 6> ToVoigt{0, 1, 2, 5, 3, 4};
  const std::array<std::array<double, 6>, 6> voigt{{
      {c11, c12, c13, c14, c15, c16},
      {c12, c22, c23, c24, c25, c26},
      {c13, c23, c33, c34, c35, c36},
      {c14, c24, c34, c44, c45, c46},
      {c15, c25, c35, c45, c55, c56},
      {c16, c26, c36, c46, c56, c66},
  }};
  Eigen::Matrix<double, 6, 6> stiffness{};
  for (std::size_t i = 0; i < 6; ++i) {
    for (std::size_t j = 0; j < 6; ++j) {
      stiffness(i, j) = voigt[ToVoigt[i]][ToVoigt[j]];
    }
  }

  const Eigen::SelfAdjointEigenSolver<Eigen::Matrix<double, 6, 6>> solver(stiffness);
  const auto smallest = solver.eigenvalues().minCoeff();
  const auto largest = solver.eigenvalues().maxCoeff();
  if (!(smallest > 0) || smallest < 1e-12 * largest) {
    return std::nullopt;
  }

  const Eigen::Matrix<double, 6, 6> inverse = stiffness.inverse();
  std::array<std::array<double, 6>, 6> compliance{};
  for (std::size_t i = 0; i < 6; ++i) {
    for (std::size_t j = 0; j < 6; ++j) {
      compliance[i][j] = inverse(i, j);
    }
  }
  return compliance;
}

MaterialType AnisotropicMaterial::getMaterialType() const { return MaterialType::Anisotropic; }

void AnisotropicMaterial::setLameParameters(double /*mu*/, double /*lambda*/) {
  // no idea.
  logError() << "Setting the Lamé parameters for anisotropic materials is not yet implemented.";
}

} // namespace seissol::model
