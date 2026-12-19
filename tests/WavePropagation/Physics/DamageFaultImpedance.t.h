// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Numerical/Transformation.h"
#include "WavePropagation/Physics/damage/Datastructures.h"
#include "WavePropagation/Physics/damage/FaultImpedance.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace seissol::unit_test {

namespace damagefaultimpedance {

using seissol::model::damage::NodalImpedanceParameters;

/// Both sides of a face alike, without a background strain.
inline NodalImpedanceParameters<double> parameters(double rho,
                                                   double lambda0,
                                                   double mu0,
                                                   double gammaR,
                                                   double xi0,
                                                   const std::array<double, 4>& granular) {
  NodalImpedanceParameters<double> params{};
  params.rhoPlus = params.rhoMinus = rho;
  params.lambda0Plus = params.lambda0Minus = lambda0;
  params.mu0Plus = params.mu0Minus = mu0;
  params.gammaRPlus = params.gammaRMinus = gammaR;
  params.xi0Plus = params.xi0Minus = xi0;
  for (std::size_t k = 0; k < 4; ++k) {
    params.granularPlus[k] = params.granularMinus[k] = granular[k];
  }
  return params;
}

constexpr double Strain[6] = {-2.0e-4, 1.0e-4, -0.5e-4, 3.0e-4, -1.0e-4, 2.0e-4};

/// Checks the admittance, eta and the lateral map of a point whose tangent is the isotropic pair
/// (lambda, mu), with the same material on both sides.
inline void checkIsotropicNode(const NodalImpedanceParameters<double>& params,
                               double alpha,
                               double breakage,
                               double lambda,
                               double mu) {
  double admittancePlus[9];
  double admittanceMinus[9];
  double eta[9];
  double lateralStress[9];
  seissol::model::damage::nodalAdmittance(params,
                                          alpha,
                                          breakage,
                                          Strain,
                                          alpha,
                                          breakage,
                                          Strain,
                                          admittancePlus,
                                          admittanceMinus,
                                          eta,
                                          lateralStress);

  const double rho = params.rhoPlus;
  const double zp = std::sqrt(rho * (lambda + 2.0 * mu));
  const double zs = std::sqrt(rho * mu);
  const double z[3] = {zp, zs, zs};
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t k = 0; k < 3; ++k) {
      const double diagonal = i == k ? 1.0 : 0.0;
      CHECK(admittancePlus[3 * i + k] * z[i] == doctest::Approx(diagonal));
      CHECK(admittanceMinus[3 * i + k] * z[i] == doctest::Approx(diagonal));
      CHECK(eta[3 * i + k] / z[i] == doctest::Approx(0.5 * diagonal));
    }
  }
  // the lateral rows yy, zz, yz against the traction columns nn, ns, nd, column major: only the two
  // normal rows read the normal traction, with lambda / (lambda + 2 mu)
  const double ratio = lambda / (lambda + 2.0 * mu);
  const double lateral[9] = {ratio, ratio, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
  for (std::size_t k = 0; k < 9; ++k) {
    CHECK(lateralStress[k] == doctest::Approx(lateral[k]));
  }
}

} // namespace damagefaultimpedance

TEST_CASE("The impedance of a point of a fault in a damaged material") {
  using namespace damagefaultimpedance;
  constexpr double Rho = 2700.0;
  constexpr double Lambda0 = 3.2e10;
  constexpr double Mu0 = 3.0e10;
  constexpr double GammaR = 3.5e10;
  constexpr double Xi0 = 0.8;
  constexpr double A0 = 1.2e10;
  constexpr double A2 = 0.9e10;

  SUBCASE("Undamaged and unbroken: the elastic impedances") {
    const auto params = parameters(Rho, Lambda0, Mu0, GammaR, Xi0, {A0, 0.0, A2, 0.0});
    checkIsotropicNode(params, 0.0, 0.0, Lambda0, Mu0);
  }

  SUBCASE("Fully broken: the isotropic pair of the granular branch, whatever the damage") {
    // with aB1 = aB3 = 0, the granular branch is Hooke's law with mu = aB0 and lambda = 2 aB2
    const auto params = parameters(Rho, Lambda0, Mu0, GammaR, Xi0, {A0, 0.0, A2, 0.0});
    checkIsotropicNode(params, 0.3, 1.0, 2.0 * A2, A0);
  }

  SUBCASE("Half broken and undamaged: the mean of the two pairs") {
    const auto params = parameters(Rho, Lambda0, Mu0, GammaR, Xi0, {A0, 0.0, A2, 0.0});
    checkIsotropicNode(params, 0.0, 0.5, 0.5 * (Lambda0 + 2.0 * A2), 0.5 * (Mu0 + A0));
  }

  SUBCASE("Past where the tangent carries waves: the undamaged impedances") {
    // a coupling strong enough that the shear modulus of the solid branch is negative at this
    // damage, and no breakage to take over
    constexpr double StrongGammaR = 8.0e10;
    constexpr double Alpha = 0.9;
    const auto params = parameters(Rho, Lambda0, Mu0, StrongGammaR, Xi0, {A0, 0.0, A2, 0.0});
    double tangent[36];
    double admittance[9];
    seissol::model::damage::damageTangent(params.lambda0Plus,
                                          params.mu0Plus,
                                          params.gammaRPlus,
                                          params.xi0Plus,
                                          params.granularPlus,
                                          Alpha,
                                          0.0,
                                          Strain,
                                          tangent);
    REQUIRE_FALSE(seissol::model::damage::admittanceFromTangent(Rho, tangent, admittance));
    for (const double value : admittance) {
      CHECK(value == 0.0);
    }
    checkIsotropicNode(params, Alpha, 0.0, Lambda0, Mu0);
  }

  SUBCASE("Damaged and partly broken: the admittance is the inverse root") {
    // an anisotropic tangent, with every group of both branches in it
    const auto params = parameters(Rho, Lambda0, Mu0, GammaR, Xi0, {A0, 0.2e10, A2, -0.1e10});
    constexpr double Alpha = 0.2;
    constexpr double Breakage = 0.3;

    double tangent[36];
    seissol::model::damage::damageTangent(params.lambda0Plus,
                                          params.mu0Plus,
                                          params.gammaRPlus,
                                          params.xi0Plus,
                                          params.granularPlus,
                                          Alpha,
                                          Breakage,
                                          Strain,
                                          tangent);
    for (std::size_t a = 0; a < 6; ++a) {
      for (std::size_t b = 0; b < 6; ++b) {
        CHECK(tangent[6 * a + b] == doctest::Approx(tangent[6 * b + a]));
      }
    }

    double admittancePlus[9];
    double admittanceMinus[9];
    double eta[9];
    double lateralStress[9];
    seissol::model::damage::nodalAdmittance(params,
                                            Alpha,
                                            Breakage,
                                            Strain,
                                            Alpha,
                                            Breakage,
                                            Strain,
                                            admittancePlus,
                                            admittanceMinus,
                                            eta,
                                            lateralStress);

    // Y rho Gamma Y is the identity, with Gamma_ik = C_(in)(kn) and the traction indices nn, ns, nd
    // of the frame of the face
    constexpr std::size_t Traction[3] = {0, 3, 5};
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t k = 0; k < 3; ++k) {
        double sum = 0.0;
        for (std::size_t j = 0; j < 3; ++j) {
          for (std::size_t l = 0; l < 3; ++l) {
            sum += admittancePlus[3 * i + j] * Rho * tangent[6 * Traction[j] + Traction[l]] *
                   admittancePlus[3 * l + k];
          }
        }
        CHECK(sum == doctest::Approx(i == k ? 1.0 : 0.0).epsilon(1e-10));
        CHECK(admittancePlus[3 * i + k] == doctest::Approx(admittancePlus[3 * k + i]));
      }
    }
    // the shear modes couple: the tangent is not isotropic here
    CHECK(std::abs(admittancePlus[3 * 1 + 2]) > 0.0);

    // the lateral map takes a traction to the stress outside the Riemann problem: for the jump of
    // the strain that the waves of the face normal carry, which has components with a traction
    // index only, it gives the jump of the lateral stress the tangent gives (column major, as the
    // receivers read it)
    constexpr std::size_t Lateral[3] = {1, 2, 4};
    constexpr double Weight[3] = {1.0, 2.0, 2.0};
    const double jump[3] = {1.0e-4, -2.0e-4, 0.5e-4};
    double traction[3]{};
    double lateralFromTangent[3]{};
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t k = 0; k < 3; ++k) {
        traction[i] += tangent[6 * Traction[i] + Traction[k]] * Weight[k] * jump[k];
        lateralFromTangent[i] += tangent[6 * Lateral[i] + Traction[k]] * Weight[k] * jump[k];
      }
    }
    for (std::size_t row = 0; row < 3; ++row) {
      double mapped = 0.0;
      for (std::size_t col = 0; col < 3; ++col) {
        mapped += lateralStress[3 * col + row] * traction[col];
      }
      CHECK(mapped == doctest::Approx(lateralFromTangent[row]).epsilon(1e-10));
    }
  }
}

TEST_CASE("The initial strain of a fault in a damaged material, in the frame of its face") {
  using seissol::model::DamageMaterial;
  using seissol::model::damage::NodalImpedanceParameters;
  DamageMaterial plus{};
  plus.lambda0 = 3.2e10;
  plus.mu0 = 3.0e10;
  plus.epsInitXX = -2.0e-4;
  plus.epsInitYY = 1.0e-4;
  plus.epsInitZZ = -0.5e-4;
  plus.epsInitXY = 3.0e-4;
  plus.epsInitYZ = -1.0e-4;
  plus.epsInitXZ = 2.0e-4;
  const DamageMaterial minus = plus;
  // a face in no particular position: its normal and tangents are no axes of the mesh, so that
  // every component of the strain reaches every one in the frame of the face
  const CoordinateT normal{1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0};
  const CoordinateT tangent1{2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0};
  const CoordinateT tangent2{-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0};
  // the frame the state of a point is read in is the one the initial stress of a fault is turned
  // into
  struct Dense {
    double values[36]{};
    double& operator()(std::uint32_t row, std::uint32_t col) { return values[row * 6 + col]; }
  } rotation;
  seissol::transformations::inverseSymmetricTensor2RotationMatrix(
      normal, tangent1, tangent2, rotation);
  NodalImpedanceParameters<double> params{};
  seissol::model::damage::setNodalImpedanceParameters(
      plus, minus, normal, tangent1, tangent2, params);
  const std::array<double, 6> strain{plus.epsInitXX,
                                     plus.epsInitYY,
                                     plus.epsInitZZ,
                                     plus.epsInitXY,
                                     plus.epsInitYZ,
                                     plus.epsInitXZ};
  for (std::size_t row = 0; row < 6; ++row) {
    CAPTURE(row);
    double turned = 0.0;
    for (std::size_t col = 0; col < 6; ++col) {
      turned += rotation(row, col) * strain[col];
    }
    CHECK(params.epsInitPlus[row] == doctest::Approx(turned).epsilon(1e-12));
    CHECK(params.epsInitMinus[row] == doctest::Approx(turned).epsilon(1e-12));
  }
}

TEST_CASE("The background stress of a fault in a damaged material") {
  using seissol::model::DamageMaterial;
  using seissol::model::damage::NodalImpedanceParameters;
  DamageMaterial plus{};
  plus.lambda0 = 3.2e10;
  plus.mu0 = 3.0e10;
  plus.epsInitXX = -2.0e-4;
  plus.epsInitYY = 1.0e-4;
  plus.epsInitZZ = -0.5e-4;
  plus.epsInitXY = 3.0e-4;
  plus.epsInitYZ = -1.0e-4;
  plus.epsInitXZ = 2.0e-4;
  DamageMaterial minus = plus;
  // a face in no particular position: its normal and tangents are no axes of the mesh
  const CoordinateT normal{1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0};
  const CoordinateT tangent1{2.0 / 3.0, 1.0 / 3.0, -2.0 / 3.0};
  const CoordinateT tangent2{-2.0 / 3.0, 2.0 / 3.0, -1.0 / 3.0};
  // what the face reads the background in: the rotation the initial stress of a fault turns with
  struct Dense {
    double values[36]{};
    double& operator()(std::uint32_t row, std::uint32_t col) { return values[row * 6 + col]; }
  } rotation;
  seissol::transformations::inverseSymmetricTensor2RotationMatrix(
      normal, tangent1, tangent2, rotation);
  const auto global = plus.backgroundStress();
  std::array<double, 6> expected{};
  for (std::size_t row = 0; row < 6; ++row) {
    for (std::size_t col = 0; col < 6; ++col) {
      expected[row] += rotation(row, col) * global[col];
    }
  }
  for (const double held : {0.0, 1.0}) {
    CAPTURE(held);
    plus.backgroundHeld = minus.backgroundHeld = held;
    NodalImpedanceParameters<double> params{};
    seissol::model::damage::setNodalImpedanceParameters(
        plus, minus, normal, tangent1, tangent2, params);
    for (std::size_t c = 0; c < 6; ++c) {
      CAPTURE(c);
      CHECK(params.background[c] == doctest::Approx(expected[c]).epsilon(1e-12));
    }
    CHECK(params.heldBackground == held);
    // the part the sides transport, which the work of the fault leaves out: all of it, unless the
    // boundaries hold it, where the fault takes it as its initial stress instead
    double traction[3]{};
    seissol::model::damage::transportedBackgroundTraction(params, traction);
    CHECK(traction[0] == doctest::Approx((1.0 - held) * expected[0]).epsilon(1e-12));
    CHECK(traction[1] == doctest::Approx((1.0 - held) * expected[3]).epsilon(1e-12));
    CHECK(traction[2] == doctest::Approx((1.0 - held) * expected[5]).epsilon(1e-12));
  }
  // the transported background of the coupled faces follows the same factor
  plus.backgroundHeld = 1.0;
  for (const double component : plus.transportedBackground()) {
    CHECK(component == 0.0);
  }
}

} // namespace seissol::unit_test
