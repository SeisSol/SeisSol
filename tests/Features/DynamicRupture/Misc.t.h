// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/MaterialType.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Features/DynamicRupture/Misc.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <cmath>
#include <limits>
#include <numbers>

namespace seissol::unit_test {

using namespace seissol::dr::misc;

// ---------------------------------------------------------------------------
// power<Exp>
// ---------------------------------------------------------------------------

TEST_CASE("DR Misc power" * doctest::test_suite("dynamicrupture")) {

  SUBCASE("power<0> is always 1") {
    CHECK(power<0>(0.0) == 1.0);
    CHECK(power<0>(5.0) == 1.0);
    CHECK(power<0>(-3.0) == 1.0);
  }

  SUBCASE("power<1> is identity") {
    CHECK(power<1>(7.0) == 7.0);
    CHECK(power<1>(-2.5) == -2.5);
  }

  SUBCASE("power<2> is square") {
    CHECK(power<2>(3.0) == doctest::Approx(9.0));
    CHECK(power<2>(-4.0) == doctest::Approx(16.0));
  }

  SUBCASE("power<5>") { CHECK(power<5>(2.0) == doctest::Approx(32.0)); }

  SUBCASE("power<8>") { CHECK(power<8>(2.0) == doctest::Approx(256.0)); }

  SUBCASE("power with float type") { CHECK(power<3>(2.0F) == doctest::Approx(8.0F)); }
}

// ---------------------------------------------------------------------------
// square
// ---------------------------------------------------------------------------

TEST_CASE("DR Misc square" * doctest::test_suite("dynamicrupture")) {

  SUBCASE("Single argument") {
    CHECK(square(3.0) == doctest::Approx(9.0));
    CHECK(square(-5.0) == doctest::Approx(25.0));
    CHECK(square(0.0) == doctest::Approx(0.0));
  }

  SUBCASE("Two arguments — sum of squares") {
    // 3^2 + 4^2 = 25
    CHECK(square(3.0, 4.0) == doctest::Approx(25.0));
  }

  SUBCASE("Three arguments") {
    // 1^2 + 2^2 + 3^2 = 14
    CHECK(square(1.0, 2.0, 3.0) == doctest::Approx(14.0));
  }
}

// ---------------------------------------------------------------------------
// magnitude
// ---------------------------------------------------------------------------

TEST_CASE("DR Misc magnitude" * doctest::test_suite("dynamicrupture")) {

  SUBCASE("2D Pythagorean triple") { CHECK(magnitude(3.0, 4.0) == doctest::Approx(5.0)); }

  SUBCASE("3D known result") {
    // sqrt(1 + 4 + 4) = 3
    CHECK(magnitude(1.0, 2.0, 2.0) == doctest::Approx(3.0));
  }

  SUBCASE("Zero vector") { CHECK(magnitude(0.0, 0.0) == doctest::Approx(0.0)); }

  SUBCASE("Unit vector") { CHECK(magnitude(1.0, 0.0, 0.0) == doctest::Approx(1.0)); }
}

// ---------------------------------------------------------------------------
// inverseMagnitude
// ---------------------------------------------------------------------------

TEST_CASE_TEMPLATE("DR Misc inverseMagnitude" * doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  constexpr T Zero = 0;
  constexpr T Smallest = std::numeric_limits<T>::min();

  CHECK(inverseMagnitude(static_cast<T>(4)) == static_cast<T>(0.25));
  CHECK(inverseMagnitude(Smallest) == 1 / Smallest);
  CHECK(std::isfinite(inverseMagnitude(Smallest)));

  // no direction, and a reciprocal beyond the largest number
  CHECK(inverseMagnitude(Zero) == Zero);
  CHECK(inverseMagnitude(std::nextafter(Smallest, Zero)) == Zero);
  CHECK(inverseMagnitude(std::numeric_limits<T>::denorm_min()) == Zero);
}

// ---------------------------------------------------------------------------
// clamp
// ---------------------------------------------------------------------------

TEST_CASE("DR Misc clamp" * doctest::test_suite("dynamicrupture")) {

  SUBCASE("Value within range") { CHECK(clamp(5.0, 0.0, 10.0) == doctest::Approx(5.0)); }

  SUBCASE("Value below minimum") { CHECK(clamp(-3.0, 0.0, 10.0) == doctest::Approx(0.0)); }

  SUBCASE("Value above maximum") { CHECK(clamp(15.0, 0.0, 10.0) == doctest::Approx(10.0)); }

  SUBCASE("Value at boundary") {
    CHECK(clamp(0.0, 0.0, 10.0) == doctest::Approx(0.0));
    CHECK(clamp(10.0, 0.0, 10.0) == doctest::Approx(10.0));
  }

  SUBCASE("Integer variant") {
    CHECK(clamp(5, 0, 10) == 5);
    CHECK(clamp(-1, 0, 10) == 0);
    CHECK(clamp(20, 0, 10) == 10);
  }
}

// ---------------------------------------------------------------------------
// computeStrikeAndDipVectors
// ---------------------------------------------------------------------------

TEST_CASE("DR Misc computeStrikeAndDipVectors" * doctest::test_suite("dynamicrupture")) {
  constexpr double Eps = 1e-12;

  const auto dotProduct = [](const CoordinateT& a, const CoordinateT& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
  };

  const auto vecLength = [](const CoordinateT& v) {
    return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
  };

  SUBCASE("Normal along y-axis [0,1,0]") {
    const CoordinateT normal{0.0, 1.0, 0.0};
    CoordinateT strike{};
    CoordinateT dip{};

    computeStrikeAndDipVectors(normal, strike, dip);

    // strike and dip should be unit vectors
    CHECK(vecLength(strike) == doctest::Approx(1.0).epsilon(Eps));
    CHECK(vecLength(dip) == doctest::Approx(1.0).epsilon(Eps));

    // strike and dip should be orthogonal to normal
    CHECK(dotProduct(strike, normal) == doctest::Approx(0.0).epsilon(Eps));
    CHECK(dotProduct(dip, normal) == doctest::Approx(0.0).epsilon(Eps));

    // strike and dip should be orthogonal to each other
    CHECK(dotProduct(strike, dip) == doctest::Approx(0.0).epsilon(Eps));
  }

  SUBCASE("Normal along x-axis [1,0,0]") {
    const CoordinateT normal{1.0, 0.0, 0.0};
    CoordinateT strike{};
    CoordinateT dip{};

    computeStrikeAndDipVectors(normal, strike, dip);

    CHECK(vecLength(strike) == doctest::Approx(1.0).epsilon(Eps));
    CHECK(vecLength(dip) == doctest::Approx(1.0).epsilon(Eps));
    CHECK(dotProduct(strike, normal) == doctest::Approx(0.0).epsilon(Eps));
    CHECK(dotProduct(dip, normal) == doctest::Approx(0.0).epsilon(Eps));
    CHECK(dotProduct(strike, dip) == doctest::Approx(0.0).epsilon(Eps));
  }

  SUBCASE("Arbitrary oblique normal") {
    const CoordinateT normal{
        std::numbers::inv_sqrt3, std::numbers::inv_sqrt3, std::numbers::inv_sqrt3};
    CoordinateT strike{};
    CoordinateT dip{};

    computeStrikeAndDipVectors(normal, strike, dip);

    CHECK(vecLength(strike) == doctest::Approx(1.0).epsilon(Eps));
    CHECK(vecLength(dip) == doctest::Approx(1.0).epsilon(Eps));
    CHECK(dotProduct(strike, normal) == doctest::Approx(0.0).epsilon(Eps));
    CHECK(dotProduct(dip, normal) == doctest::Approx(0.0).epsilon(Eps));
    CHECK(dotProduct(strike, dip) == doctest::Approx(0.0).epsilon(Eps));
  }

  SUBCASE("Horizontal fault, normal [0,0,1] and [0,0,-1]") {
    // the limit of a fault that strikes along x and dips towards y
    for (const double side : {1.0, -1.0}) {
      const CoordinateT normal{0.0, 0.0, side};
      CoordinateT strike{};
      CoordinateT dip{};

      computeStrikeAndDipVectors(normal, strike, dip);

      CHECK(strike[0] == side);
      CHECK(strike[1] == 0.0);
      CHECK(strike[2] == 0.0);
      CHECK(dip[0] == 0.0);
      CHECK(dip[1] == 1.0);
      CHECK(dip[2] == 0.0);

      const CoordinateT tilted{0.0, side * 1e-6, side * std::sqrt(1.0 - 1e-12)};
      CoordinateT tiltedStrike{};
      CoordinateT tiltedDip{};
      computeStrikeAndDipVectors(tilted, tiltedStrike, tiltedDip);
      for (std::size_t i = 0; i < 3; ++i) {
        CHECK(tiltedStrike[i] == doctest::Approx(strike[i]).epsilon(Eps));
        // the dip leaves the plane by the angle of the tilt
        CHECK(tiltedDip[i] == doctest::Approx(dip[i]).epsilon(1e-5));
      }
    }
  }

  SUBCASE("Nearly horizontal fault, with components whose squares underflow") {
    const CoordinateT normal{3e-170, 4e-170, 1.0};
    CoordinateT strike{};
    CoordinateT dip{};

    computeStrikeAndDipVectors(normal, strike, dip);

    CHECK(strike[0] == doctest::Approx(0.8).epsilon(Eps));
    CHECK(strike[1] == doctest::Approx(-0.6).epsilon(Eps));
    CHECK(vecLength(dip) == doctest::Approx(1.0).epsilon(Eps));
    CHECK(dotProduct(strike, dip) == doctest::Approx(0.0).epsilon(Eps));
  }

  SUBCASE("The other side of the fault turns the strike around, but not the dip") {
    const CoordinateT normal{0.3, -0.4, std::sqrt(0.75)};
    const CoordinateT opposite{-normal[0], -normal[1], -normal[2]};
    CoordinateT strike{};
    CoordinateT dip{};
    CoordinateT oppositeStrike{};
    CoordinateT oppositeDip{};

    computeStrikeAndDipVectors(normal, strike, dip);
    computeStrikeAndDipVectors(opposite, oppositeStrike, oppositeDip);

    for (std::size_t i = 0; i < 3; ++i) {
      CHECK(oppositeStrike[i] == doctest::Approx(-strike[i]).epsilon(Eps));
      CHECK(oppositeDip[i] == doctest::Approx(dip[i]).epsilon(Eps));
    }
  }
}

// ---------------------------------------------------------------------------
// The indices of a six-value stress and of what a cell transports
// ---------------------------------------------------------------------------

TEST_CASE("DR Misc voigt indices" * doctest::test_suite("dynamicrupture")) {
  // a six-value stress, in whatever frame it is written in, is in Voigt order
  CHECK(voigt::XX == 0);
  CHECK(voigt::YY == 1);
  CHECK(voigt::ZZ == 2);
  CHECK(voigt::XY == 3);
  CHECK(voigt::YZ == 4);
  CHECK(voigt::XZ == 5);
}

TEST_CASE_TEMPLATE_DEFINE("DR Misc transport indices" * doctest::test_suite("dynamicrupture"),
                          Cfg,
                          TransportIndicesTest) {
  using QI = TransportIndices<Cfg>;

  // the velocities are consecutive
  CHECK(QI::V == QI::U + 1);
  CHECK(QI::W == QI::U + 2);
  CHECK(QI::W < NumQuantities<Cfg>);

  // the fault-normal Riemann problem is written in the normal row of the stress, which a cell
  // transports in Voigt order
  CHECK(QI::N == QI::SXX);
  CHECK(QI::T1 == QI::SXY);
  CHECK(QI::T2 == QI::SXZ);
  CHECK(QI::SXY == QI::SXX + voigt::XY);
  CHECK(QI::SXZ < NumQuantities<Cfg>);

  if constexpr (Cfg::MaterialType == model::MaterialType::Damage) {
    // the strain, the velocity and the stress, then the two internal variables
    CHECK(QI::EXX == 0);
    CHECK(QI::U == 6);
    CHECK(QI::N == 9);
    CHECK(QI::T1 == 12);
    CHECK(QI::T2 == 14);
    CHECK(QI::ALPHA == 15);
    CHECK(QI::BREAKAGE == 16);
    CHECK(QI::BREAKAGE < NumQuantities<Cfg>);
  } else {
    // a state that begins with the stress, followed by the velocity
    CHECK(QI::N == 0);
    CHECK(QI::T1 == 3);
    CHECK(QI::T2 == 5);
    CHECK(QI::U == 6);
  }

  if constexpr (Cfg::MaterialType == model::MaterialType::Poroelastic) {
    // then the pressure and the velocity of the fluid
    CHECK(QI::FP == 9);
    CHECK(QI::FU == 10);
    CHECK(QI::FV == 11);
    CHECK(QI::FW == 12);
  } else {
    CHECK(QI::FP == QI::NoQuantity);
    CHECK(QI::FW == QI::NoQuantity);
  }
}

TEST_CASE_TEMPLATE_APPLY(TransportIndicesTest, DynamicRuptureConfigs);

} // namespace seissol::unit_test
