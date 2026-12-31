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

/// the fault of TPV104, where it weakens; or one whose contacts melt, with the exponent 1/2
template <typename T>
constexpr rs::FlashHeatingCurve<T> tpv104(double exponent = 1) {
  return {.a = T(0.01),
          .b = T(0.014),
          .sr0 = T(1e-6),
          .f0 = T(0.6),
          .srW = T(0.1),
          .muW = T(0.2),
          .exponent = T(exponent)};
}

/// the friction coefficient at low slip rates, f0 - (b - a) ln(V / V0)
inline double lowVelocityFriction(const rs::FlashHeatingCurve<double>& curve, double slipRate) {
  return curve.f0 - (curve.b - curve.a) * std::log(slipRate / curve.sr0);
}

} // namespace steadystatefriction

TEST_CASE("DR SteadyStateFriction of flash heating" * doctest::test_suite("dynamicrupture")) {
  using namespace steadystatefriction;
  const auto curve = tpv104<double>();
  const auto melting = tpv104<double>(0.5);

  SUBCASE("that of the slip law far below the slip rate of the weakening") {
    for (const double slipRate : {1e-16, 1e-9, 1e-6, 1e-5}) {
      CAPTURE(slipRate);
      const double low = lowVelocityFriction(curve, slipRate);
      CHECK(curve(slipRate) == doctest::Approx(low).epsilon(1e-14));
      CHECK(melting(slipRate) == doctest::Approx(low).epsilon(1e-14));
    }
    CHECK(curve(curve.sr0) == doctest::Approx(curve.f0).epsilon(1e-14));
  }

  SUBCASE("closer to the weakened coefficient by the eighth root of two at this slip rate") {
    const double low = lowVelocityFriction(curve, curve.srW);
    const double expected = curve.muW + (low - curve.muW) * std::exp2(-0.125);
    CHECK(curve(curve.srW) == doctest::Approx(expected).epsilon(1e-14));
    CHECK(melting(curve.srW) == doctest::Approx(expected).epsilon(1e-14));
  }

  SUBCASE("falls to the weakened coefficient as the inverse of the slip rate far above") {
    for (const double slipRate : {10.0, 100.0}) {
      CAPTURE(slipRate);
      const double low = lowVelocityFriction(curve, slipRate);
      CHECK((curve(slipRate) - curve.muW) * slipRate ==
            doctest::Approx((low - curve.muW) * curve.srW).epsilon(1e-12));
    }
  }

  SUBCASE("falls as the inverse of its root if the contacts melt") {
    for (const double slipRate : {100.0, 1e4}) {
      CAPTURE(slipRate);
      const double low = lowVelocityFriction(melting, slipRate);
      CHECK((melting(slipRate) - melting.muW) * std::sqrt(slipRate) ==
            doctest::Approx((low - melting.muW) * std::sqrt(melting.srW)).epsilon(1e-12));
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

  for (const double exponent : {1.0, 0.5}) {
    const auto curve = tpv104<T>(exponent);
    const auto reference = tpv104<double>(exponent);
    for (const double slipRate : {1e-12, 1e-6, 1e-3, 0.05, 0.1, 0.2, 1.0, 20.0}) {
      CAPTURE(exponent);
      CAPTURE(slipRate);
      // V times the slope: of the logarithm, and of the root by the power
      const double power = std::pow(slipRate / reference.srW, 8 * exponent);
      const double root = std::pow(1 + power, 0.125);
      const double excess = lowVelocityFriction(reference, slipRate) - reference.muW;
      const double expected =
          (-(reference.b - reference.a) - exponent * excess * power / (1 + power)) / root;

      const auto friction = curve(Dual<T>{static_cast<T>(slipRate), T(1)});
      CHECK(friction.value == doctest::Approx(reference.muW + excess / root)
                                  .epsilon(20 * std::numeric_limits<T>::epsilon()));
      CHECK(friction.derivative * static_cast<T>(slipRate) ==
            doctest::Approx(expected).epsilon(100 * std::numeric_limits<T>::epsilon()));
    }
  }
}

TEST_CASE_TEMPLATE("DR SteadyStateFriction in a warm shear zone" *
                       doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace steadystatefriction;
  const auto curve = tpv104<T>();
  const auto reference = tpv104<double>();
  constexpr double Epsilon = 100 * std::numeric_limits<T>::epsilon();
  // the contacts of Noda et al. (2009) weaken at 900 degrees Celsius, on a fault of 210 at first
  constexpr double Initial = 483.15;
  constexpr double Range = 690;
  const rs::FlashTemperature<T> flash{.initial = T(Initial), .inverseRange = T(1 / Range)};
  // the slip rate of the weakening while the slip rate changes the temperature by `heating` (K s/m)
  const auto weakening = [&](double temperature, double heating) {
    return flash.weakeningSlipRate(curve.srW,
                                   Dual<T>{static_cast<T>(temperature), static_cast<T>(heating)});
  };

  SUBCASE("the slip rate of the weakening falls with the square of the heat that is missing") {
    for (const double share : {1.0, 0.75, 0.5, 0.125}) {
      CAPTURE(share);
      const auto slipRate = weakening(Initial + Range * (1 - share), 2.0);
      // (the difference of the temperatures is rounded as the temperatures are)
      CHECK(slipRate.value ==
            doctest::Approx(reference.srW * share * share).epsilon(Epsilon / share));
      CHECK(slipRate.derivative ==
            doctest::Approx(-2 * reference.srW * share / Range * 2.0).epsilon(Epsilon / share));
    }
    for (const double beyond : {1.0, 1e4}) {
      CAPTURE(beyond);
      const auto slipRate = weakening(Initial + Range + beyond, 2.0);
      CHECK(slipRate.value == 0);
      CHECK(slipRate.derivative == 0);
    }
  }

  SUBCASE("it stays without a weakening temperature") {
    const rs::FlashTemperature<T> none{.initial = T(Initial), .inverseRange = T(0)};
    for (const double slipRate : {1e-9, 0.1, 20.0}) {
      CAPTURE(slipRate);
      const T weakeningSlipRate = none.weakeningSlipRate(curve.srW, T(5000));
      CHECK(weakeningSlipRate == curve.srW);
      CHECK(curve.at(static_cast<T>(slipRate), weakeningSlipRate) ==
            curve(static_cast<T>(slipRate)));
    }
  }

  SUBCASE("the slope has the part of the slip rate that heats") {
    for (const double exponent : {1.0, 0.5}) {
      for (const double share : {1.0, 0.5, 0.125}) {
        for (const double slipRate : {1e-9, 1e-3, 0.02, 0.1, 1.0}) {
          CAPTURE(exponent);
          CAPTURE(share);
          CAPTURE(slipRate);
          // the hotter, the faster the fault slips
          const double heating = 0.1 * Range / slipRate;
          const double weakeningSlipRate = reference.srW * share * share;
          const double ratio = slipRate / weakeningSlipRate;
          const double power = std::pow(ratio, 8 * exponent);
          const double root = std::pow(1 + power, 0.125);
          const double excess = lowVelocityFriction(reference, slipRate) - reference.muW;
          // V times the slope: of the logarithm, and of the root by the ratio, which grows with
          // the slip rate and with the temperature
          const double expected =
              (-(reference.b - reference.a) -
               exponent * excess * power / (1 + power) * (1 + 2 * 0.1 / share)) /
              root;

          const auto friction =
              tpv104<T>(exponent).at(Dual<T>{static_cast<T>(slipRate), T(1)},
                                     weakening(Initial + Range * (1 - share), heating));
          CHECK(friction.value ==
                doctest::Approx(reference.muW + excess / root).epsilon(Epsilon / share));
          CHECK(friction.derivative * static_cast<T>(slipRate) ==
                doctest::Approx(expected).epsilon(20 * Epsilon / share));
        }
      }
    }
  }

  SUBCASE("fully weakened where no heat is missing") {
    for (const double exponent : {1.0, 0.5}) {
      // (down to a fault that is locked again, and still hot)
      for (const double slipRate : {1e-20, 1e-16, 1e-13, 1e-9, 1e-3, 1.0, 100.0}) {
        CAPTURE(exponent);
        CAPTURE(slipRate);
        const auto friction =
            tpv104<T>(exponent).at(Dual<T>{static_cast<T>(slipRate), T(1)}, Dual<T>(T(0)));
        CHECK(friction.value == doctest::Approx(reference.muW).epsilon(Epsilon + 1e-6));
        CHECK(friction.derivative * static_cast<T>(slipRate) ==
              doctest::Approx(0.0).epsilon(1e-6).scale(1.0));
      }
    }
  }

  SUBCASE(
      "nearly fully weakened, the power of the ratio of the slip rates gives way to its limit") {
    for (const double exponent : {1.0, 0.5}) {
      // (around the place where one formula follows the other, for either exponent)
      for (const double ratio : {10.0, 99.0, 101.0, 9.9e3, 1.01e4, 1e6}) {
        for (const double slipRate : {1e-16, 1e-9, 1e-3, 1.0}) {
          // the slip rate of the weakening falls as this power of the slip rate, which heats
          for (const double heating : {0.0, 0.2}) {
            CAPTURE(exponent);
            CAPTURE(ratio);
            CAPTURE(slipRate);
            CAPTURE(heating);
            const double weakeningSlipRate = slipRate / ratio;
            const double power = std::pow(ratio, 8 * exponent);
            const double root = std::pow(1 + power, 0.125);
            const double excess = lowVelocityFriction(reference, slipRate) - reference.muW;
            const double expected = (-(reference.b - reference.a) -
                                     exponent * excess * power / (1 + power) * (1 + heating)) /
                                    root;

            const auto friction = tpv104<T>(exponent).at(
                Dual<T>{static_cast<T>(slipRate), T(1)},
                Dual<T>{static_cast<T>(weakeningSlipRate), static_cast<T>(-heating / ratio)});
            CHECK(friction.value ==
                  doctest::Approx(reference.muW + excess / root).epsilon(Epsilon));
            CHECK(friction.derivative * static_cast<T>(slipRate) ==
                  doctest::Approx(expected).epsilon(Epsilon).scale(1.0));
          }
        }
      }
    }
  }
}

// Evans et al. (1976, doi:10.1098/rspa.1976.0013): the friction of ice gives the heat that flows
// from the contacts, which are at the melting point, into the colder ice
TEST_CASE("DR SteadyStateFriction of ice falls linearly with the temperature" *
          doctest::test_suite("dynamicrupture")) {
  using namespace steadystatefriction;
  constexpr double Melting = 273.15;
  constexpr double Initial = 253.15;
  const rs::FlashHeatingCurve<double> ice{
      .a = 0.01, .b = 0.01, .sr0 = 1e-6, .f0 = 0.5, .srW = 1e-3, .muW = 0.0, .exponent = 0.5};
  const rs::FlashTemperature<double> flash{.initial = Initial,
                                           .inverseRange = 1 / (Melting - Initial)};
  const auto friction = [&](double slipRate, double temperature) {
    return ice.at(slipRate, flash.weakeningSlipRate(ice.srW, temperature));
  };
  for (const double slipRate : {1.0, 10.0}) {
    for (const double temperature : {-20.0, -15.0, -5.0, -1.0}) {
      CAPTURE(slipRate);
      CAPTURE(temperature);
      const double expected = 0.5 * std::sqrt(1e-3 / slipRate) * temperature / -20.0;
      CHECK(friction(slipRate, Melting + temperature) == doctest::Approx(expected).epsilon(1e-10));
    }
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
