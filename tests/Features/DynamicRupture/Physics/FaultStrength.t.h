// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/FaultStrength.h"
#include "Features/DynamicRupture/Physics/NonlinearDamping.h"

#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace faultstrength {

namespace nrd = seissol::dr::friction_law::nrd;
using seissol::dr::friction_law::FaultStrength;
using seissol::dr::friction_law::PressurizedStrength;

constexpr double Eta = 4.62444e6;

/// The slip rate v at which the traction balances the strength, the damping and the radiated waves
/// (with the impedance Eta), and the strength there, from a bisection in 60 digits.
struct Sample {
  double atRest{};
  double slope{};
  double pressurization{};
  double floor{};
  double etaNormal{};
  double dampingStress{};
  double dampingSlipRate{};
  double dampingExponent{};
  double traction{};
  double v{};
  double strength{};
};

inline std::vector<Sample> samples() {
  // in the order of the members
  static const std::vector<std::array<double, 11>> Rows = {
      // the fluid weakens the fault little, much, and by all of its frictional strength
      {60e6, 0.525, 1e-4, 4e6, 0, 0, 1, 1, 61e6, 2.16389794247164571e-1, 5.99993183798916423e+7},
      {60e6, 0.525, 1e-2, 4e6, 0, 0, 1, 1, 61e6, 2.32028076812203412e-1, 5.99270000804665741e+7},
      {60e6, 0.525, 1e-2, 4e6, 0, 0, 1, 1, 90e6, 6.94361005797670595e+0, 5.78896919034902020e+7},
      {60e6, 0.525, 1, 4e6, 0, 0, 1, 1, 60.001e6, 1.10700354900926250e+1, 8.80828507819606145e+6},
      {60e6, 0.525, 30, 4e6, 0, 0, 1, 1, 90e6, 1.85968463208518221e+1, 4e+6},
      // an anisotropic medium strengthens the fault, or weakens it
      {60e6, 0.525, 1e-2, 4e6, 3e5, 0, 1, 1, 90e6, 6.70796094101033470e+0, 5.89794371059541678e+7},
      {60e6, 0.525, 1e-2, 4e6, -3e5, 0, 1, 1, 90e6, 7.19572840013944873e+0, 5.67237857572591277e+7},
      {60e6, 0.525, 1e-4, 4e6, 3e6, 0, 1, 1, 90e6, 4.84191898246172217e+0, 6.76088361807447135e+7},
      // with nonlinear radiation damping
      {60e6,
       0.525,
       1e-2,
       4e6,
       0,
       16e6,
       1.2,
       4,
       60.001e6,
       2.32048691000619321e-4,
       5.99999269047513835e+7},
      {60e6,
       0.525,
       1e-2,
       4e6,
       0,
       16e6,
       1.2,
       4,
       90e6,
       2.58437019052361382e+0,
       5.91968208789204486e+7},
      {60e6,
       0.525,
       1e-2,
       4e6,
       3e5,
       8e6,
       2,
       16,
       70e6,
       2.10212300075284574e+0,
       5.96725296380262685e+7},
      {60e6, 0.525, 1, 4e6, -3e5, 8e6, 2, 16, 70e6, 7.69098130145171562e+0, 1.16695932236669640e+7},
      {60e6, 0.525, 30, 4e6, 0, 5e6, 0.1, 1.5, 90e6, 1.65093955189588614e+0, 4e+6},
  };
  std::vector<Sample> samples;
  samples.reserve(Rows.size());
  for (const auto& row : Rows) {
    samples.push_back({.atRest = row[0],
                       .slope = row[1],
                       .pressurization = row[2],
                       .floor = row[3],
                       .etaNormal = row[4],
                       .dampingStress = row[5],
                       .dampingSlipRate = row[6],
                       .dampingExponent = row[7],
                       .traction = row[8],
                       .v = row[9],
                       .strength = row[10]});
  }
  return samples;
}

/// Whether `value` is `expected` up to `ulps` times the spacing of the numbers of the precision T.
template <typename T>
bool matches(double value, double expected, double ulps) {
  return std::abs(value - expected) <=
         ulps * static_cast<double>(std::numeric_limits<T>::epsilon()) * std::abs(expected);
}

} // namespace faultstrength

TEST_CASE_TEMPLATE("DR FaultStrength under thermal pressurization" *
                       doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace faultstrength;

  SUBCASE("balances the traction") {
    for (const auto& sample : samples()) {
      CAPTURE(sample.pressurization);
      CAPTURE(sample.etaNormal);
      CAPTURE(sample.dampingStress);
      CAPTURE(sample.traction);
      const PressurizedStrength<T> strength{static_cast<T>(sample.atRest),
                                            static_cast<T>(sample.slope),
                                            static_cast<T>(sample.pressurization),
                                            static_cast<T>(sample.floor)};
      const nrd::Damping<T> damping{static_cast<T>(sample.dampingStress),
                                    static_cast<T>(sample.dampingSlipRate),
                                    static_cast<T>(sample.dampingExponent)};
      const auto etaNormal = static_cast<T>(sample.etaNormal);
      const auto traction = static_cast<T>(sample.traction);
      const T slipRate = strength.slipRate(damping, static_cast<T>(Eta), etaNormal, traction);
      CHECK(matches<T>(slipRate, sample.v, 32));
      CHECK(matches<T>(strength.at(slipRate, etaNormal), sample.strength, 32));
      if (sample.dampingStress == 0) {
        const T undamped =
            strength.slipRate(nrd::NoDamping{}, static_cast<T>(Eta), etaNormal, traction);
        // (not bit by bit: a compiler may round the two in different ways)
        CHECK(matches<T>(undamped, slipRate, 4));
      }
    }
  }

  SUBCASE("solves for any parameters") {
    const auto check = [](const auto& damping, double exponent, const auto& tractionOf) {
      CAPTURE(exponent);
      constexpr double Slope = 0.525;
      for (const double atRest : {1e4, 6e7}) {
        // how much the heating weakens the fault, against the traction of the waves
        for (const double weakening : {1e-6, 0.1, 1.0, 10.0, 1e3}) {
          for (const double floor : {0.0, 0.1, 0.95}) {
            for (const double coupling : {-0.9, 0.0, 0.9}) {
              for (const double excess : {1e-4, 0.1, 10.0}) {
                CAPTURE(atRest);
                CAPTURE(weakening);
                CAPTURE(floor);
                CAPTURE(coupling);
                CAPTURE(excess);
                const PressurizedStrength<T> strength{
                    static_cast<T>(atRest),
                    static_cast<T>(Slope),
                    static_cast<T>(weakening * Eta / (Slope * atRest)),
                    static_cast<T>(floor * atRest)};
                const auto etaNormal = static_cast<T>(coupling * Eta / Slope);
                const auto traction = static_cast<T>((1 + excess) * atRest);
                const T slipRate =
                    strength.slipRate(damping, static_cast<T>(Eta), etaNormal, traction);
                REQUIRE(slipRate > 0);
                const double left = Eta * static_cast<double>(slipRate) +
                                    static_cast<double>(strength.at(slipRate, etaNormal)) +
                                    static_cast<double>(tractionOf(slipRate));
                // the coupling may take away nine tenths of the impedance, but not of its rounding
                CHECK(matches<T>(left, traction, 32 * exponent));
              }
            }
          }
        }
      }
    };
    check(nrd::NoDamping{}, 1, [](T /*slipRate*/) { return static_cast<T>(0); });
    for (const double exponent : {1.0, 1.5, 4.0, 16.0}) {
      for (const double stress : {1e3, 1e7}) {
        CAPTURE(stress);
        const nrd::Damping<T> damping{
            static_cast<T>(stress), static_cast<T>(1.2), static_cast<T>(exponent)};
        check(damping, exponent, [&](T slipRate) {
          return nrd::dampingTraction(damping, slipRate).value;
        });
      }
    }
  }

  SUBCASE("locked up to the strength at rest") {
    // a sliding fault might balance the traction as well, once its heating has weakened it
    const PressurizedStrength<T> strength{
        static_cast<T>(60e6), static_cast<T>(0.525), static_cast<T>(30), static_cast<T>(0)};
    const nrd::Damping<T> damping{static_cast<T>(8e6), static_cast<T>(2), static_cast<T>(16)};
    for (const double traction : {0.0, 30e6, 60e6}) {
      CAPTURE(traction);
      const auto value = static_cast<T>(traction);
      CHECK(strength.slipRate(nrd::NoDamping{}, static_cast<T>(Eta), 0, value) == 0);
      CHECK(strength.slipRate(damping, static_cast<T>(Eta), 0, value) == 0);
    }
  }

  SUBCASE("follows the normal stress alone without pressurization") {
    const auto atRest = static_cast<T>(60e6);
    const auto slope = static_cast<T>(0.525);
    const PressurizedStrength<T> pressurized{atRest, slope, 0, static_cast<T>(4e6)};
    const FaultStrength<T> strength{atRest, slope};
    const nrd::Damping<T> damping{static_cast<T>(8e6), static_cast<T>(2), static_cast<T>(16)};
    for (const double coupling : {-3e5, 0.0, 3e6}) {
      for (const double traction : {30e6, 61e6, 90e6}) {
        CAPTURE(coupling);
        CAPTURE(traction);
        const auto eta = static_cast<T>(Eta);
        const auto etaNormal = static_cast<T>(coupling);
        const auto value = static_cast<T>(traction);
        const T undamped = strength.slipRate(nrd::NoDamping{}, eta, etaNormal, value);
        CHECK(
            matches<T>(pressurized.slipRate(nrd::NoDamping{}, eta, etaNormal, value), undamped, 4));
        CHECK(matches<T>(pressurized.at(undamped, etaNormal), strength.at(undamped, etaNormal), 4));
        CHECK(matches<T>(pressurized.slipRate(damping, eta, etaNormal, value),
                         strength.slipRate(damping, eta, etaNormal, value),
                         8));
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_T_H_
