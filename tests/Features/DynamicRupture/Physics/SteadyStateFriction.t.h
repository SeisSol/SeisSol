// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Physics/SteadyStateFriction.h"

#include <cmath>
#include <limits>

namespace seissol::unit_test {

namespace steadystatefriction {

namespace rs = seissol::dr::friction_law::rs;
using seissol::dr::friction_law::Dual;

/// the fault of TPV104, where it weakens
template <typename T>
constexpr rs::FlashHeatingCurve<T> tpv104() {
  return {.a = T(0.01), .b = T(0.014), .sr0 = T(1e-6), .f0 = T(0.6), .srW = T(0.1), .muW = T(0.2)};
}

/// the friction coefficient at low slip rates, f0 - (b - a) ln(V / V0)
inline double lowVelocityFriction(const rs::FlashHeatingCurve<double>& curve, double slipRate) {
  return curve.f0 - (curve.b - curve.a) * std::log(slipRate / curve.sr0);
}

} // namespace steadystatefriction

TEST_CASE("DR SteadyStateFriction of flash heating" * doctest::test_suite("dynamicrupture")) {
  using namespace steadystatefriction;
  const auto curve = tpv104<double>();

  SUBCASE("that of the slip law far below the slip rate of the weakening") {
    for (const double slipRate : {1e-16, 1e-9, 1e-6, 1e-4}) {
      CAPTURE(slipRate);
      CHECK(curve(slipRate) ==
            doctest::Approx(lowVelocityFriction(curve, slipRate)).epsilon(1e-14));
    }
    CHECK(curve(curve.sr0) == doctest::Approx(curve.f0).epsilon(1e-14));
  }

  SUBCASE("closer to the weakened coefficient by the eighth root of two at this slip rate") {
    const double low = lowVelocityFriction(curve, curve.srW);
    CHECK(curve(curve.srW) ==
          doctest::Approx(curve.muW + (low - curve.muW) * std::exp2(-0.125)).epsilon(1e-14));
  }

  SUBCASE("falls to the weakened coefficient as the inverse of the slip rate far above") {
    for (const double slipRate : {10.0, 100.0}) {
      CAPTURE(slipRate);
      const double low = lowVelocityFriction(curve, slipRate);
      CHECK((curve(slipRate) - curve.muW) * slipRate ==
            doctest::Approx((low - curve.muW) * curve.srW).epsilon(1e-12));
    }
  }

  SUBCASE("without a negative friction coefficient at low slip rates") {
    auto weak = curve;
    weak.b = 0.1;
    // ln(V / V0) = 9.2 is beyond f0 / (b - a) = 6.7
    const double slipRate = 1e-2;
    REQUIRE(lowVelocityFriction(weak, slipRate) < 0);
    CHECK(weak(slipRate) == doctest::Approx(0.0).epsilon(1e-9).scale(1.0));
  }
}

TEST_CASE_TEMPLATE("DR SteadyStateFriction slope of flash heating" *
                       doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace steadystatefriction;
  const auto curve = tpv104<T>();
  const auto reference = tpv104<double>();

  for (const double slipRate : {1e-12, 1e-6, 1e-3, 0.05, 0.1, 0.2, 1.0, 20.0}) {
    CAPTURE(slipRate);
    // V times the slope: of the logarithm, and of the root by the power
    const double power = std::pow(slipRate / reference.srW, 8);
    const double root = std::pow(1 + power, 0.125);
    const double expected =
        (-(reference.b - reference.a) -
         (lowVelocityFriction(reference, slipRate) - reference.muW) * power / (1 + power)) /
        root;

    const auto friction = curve(Dual<T>{static_cast<T>(slipRate), T(1)});
    CHECK(friction.value ==
          doctest::Approx(reference(slipRate)).epsilon(20 * std::numeric_limits<T>::epsilon()));
    CHECK(friction.derivative * static_cast<T>(slipRate) ==
          doctest::Approx(expected).epsilon(100 * std::numeric_limits<T>::epsilon()));
  }
}

TEST_CASE_TEMPLATE("DR SteadyStateFriction from the state variable" *
                       doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace steadystatefriction;
  const auto curve = tpv104<T>();

  for (const double slipRate : {1e-16, 1e-9, 1e-3, 0.1, 1.0, 20.0}) {
    CAPTURE(slipRate);
    const T y = static_cast<T>(slipRate) * (static_cast<T>(0.5) / curve.sr0);
    const T expected = curve(static_cast<T>(slipRate));
    // as the law with fast velocity weakening has them
    const T state = curve.a * rs::logsinhOver(y, expected / curve.a);
    const T exponent = state / curve.a;
    const T friction = curve.a * rs::arsinhexp(y, exponent, rs::computeCExp(exponent));
    CHECK(friction == doctest::Approx(expected).epsilon(20 * std::numeric_limits<T>::epsilon()));
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_T_H_
