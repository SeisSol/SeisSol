// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_NONLINEARDAMPING_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_NONLINEARDAMPING_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/NonlinearDamping.h"

#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace seissol::unit_test {

namespace nonlineardamping {

namespace nrd = seissol::dr::friction_law::nrd;

/// The traction of the damping (stress, slipRate, exponent) at the slip rate v and its slope, to
/// 18 digits, from an evaluation in 60 digits.
struct TractionSample {
  double stress{};
  double slipRate{};
  double exponent{};
  double v{};
  double value{};
  double slope{};
};

inline std::vector<TractionSample> tractionSamples() {
  // stress, slipRate, exponent, v, value, slope
  static const std::vector<std::array<double, 6>> Rows = {
      // the two sets of parameters of Barall and Harris (2023)
      {8e6, 2, 16, 0, 0, 0},
      {8e6, 2, 16, 0.25, 1.77635683940024751e-9, 1.13686837721615651e-7},
      {8e6, 2, 16, 1.9, 1.84459995950737896e+5, 1.31647743988629399e+6},
      {8e6, 2, 16, 2, 3.54190259419310723e+5, 2.08854756485482768e+6},
      {8e6, 2, 16, 2.6, 2.40970016452003337e+6, 3.94445288793139916e+6},
      {8e6, 2, 16, 10, 3.20000000000163840e+7, 3.99999999997542400e+6},
      {8e6, 2, 16, 1e6, 3.99999200000000000e+12, 4.00000000000000000e+6},
      {16e6, 1.2, 4, 0, 0, 0},
      {16e6, 1.2, 4, 1e-3, 1.92901234567866349e-6, 7.71604938271325857e-3},
      {16e6, 1.2, 4, 0.7, 4.44304053901418464e+5, 2.43782525413328717e+6},
      {16e6, 1.2, 4, 1.2, 3.02731384004353707e+6, 7.92804743335147378e+6},
      {16e6, 1.2, 4, 1.5, 5.79234513651494474e+6, 1.03066331519650703e+7},
      {16e6, 1.2, 4, 40, 5.17333441333300528e+8, 1.33333252333390742e+7},
      // linear in the slip rate
      {5e6, 0.1, 1, 0, 0, 5e+7},
      {5e6, 0.1, 1, 1e-3, 5e+4, 5e+7},
      {5e6, 0.1, 1, 0.1, 5e+6, 5e+7},
      {5e6, 0.1, 1, 3, 1.5e+8, 5e+7},
      {5e6, 0.1, 1.5, 0, 0, 0},
      {5e6, 0.1, 1.5, 1e-3, 3.33277802454742106e+3, 4.99833444358096645e+6},
      {5e6, 0.1, 1.5, 0.1, 2.93700525984099737e+6, 3.96850262992049869e+7},
      {5e6, 0.1, 1.5, 3, 1.45607964999227559e+8, 4.98989794813158073e+7},
  };
  std::vector<TractionSample> samples;
  samples.reserve(Rows.size());
  for (const auto& row : Rows) {
    samples.push_back({.stress = row[0],
                       .slipRate = row[1],
                       .exponent = row[2],
                       .v = row[3],
                       .value = row[4],
                       .slope = row[5]});
  }
  return samples;
}

/// The solution v of eta v + damping(v) = excess, from a bisection in 60 digits.
struct SlipRateSample {
  double stress{};
  double slipRate{};
  double exponent{};
  double excess{};
  double v{};
};

constexpr double Eta = 4.62444e6;

inline std::vector<SlipRateSample> slipRateSamples() {
  // stress, slipRate, exponent, excess, v
  static const std::vector<std::array<double, 5>> Rows = {
      {8e6, 2, 16, 1e-3, 2.16242399079672350e-10},
      {8e6, 2, 16, 1e5, 2.16242399079672350e-2},
      {8e6, 2, 16, 5e6, 1.08120624157139904e+0},
      {8e6, 2, 16, 2e7, 3.24654712123865894e+0},
      {8e6, 2, 16, 3e9, 3.48776268372207355e+2},
      {16e6, 1.2, 4, 1e-3, 2.16242399079672350e-10},
      {16e6, 1.2, 4, 1e5, 2.16241487001804201e-2},
      {16e6, 1.2, 4, 5e6, 8.66668898276673618e-1},
      {16e6, 1.2, 4, 2e7, 1.95578051839144077e+0},
      {16e6, 1.2, 4, 3e9, 1.67949552684387750e+2},
      {5e6, 0.1, 1, 1e-3, 1.83068238319697190e-11},
      {5e6, 0.1, 1, 1e5, 1.83068238319697190e-3},
      {5e6, 0.1, 1, 5e6, 9.15341191598485952e-2},
      {5e6, 0.1, 1, 2e7, 3.66136476639394381e-1},
      {5e6, 0.1, 1, 3e9, 5.49204714959091571e+1},
      {5e6, 0.1, 1.5, 1e-3, 2.16169953383596130e-10},
      {5e6, 0.1, 1.5, 1e5, 7.33934893381437455e-3},
      {5e6, 0.1, 1.5, 5e6, 1.34957522198748677e-1},
      {5e6, 0.1, 1.5, 2e7, 4.28726454316291360e-1},
      {5e6, 0.1, 1.5, 3e9, 5.50094038524578479e+1},
      {5e6, 0.1, 100, 1e-3, 2.16242399079672350e-10},
      {5e6, 0.1, 100, 1e5, 2.16242399079672350e-2},
      {5e6, 0.1, 100, 5e6, 1.83068238319697190e-1},
      {5e6, 0.1, 100, 2e7, 4.57670595799242976e-1},
      {5e6, 0.1, 100, 3e9, 5.50120056150690057e+1},
  };
  std::vector<SlipRateSample> samples;
  samples.reserve(Rows.size());
  for (const auto& row : Rows) {
    samples.push_back(
        {.stress = row[0], .slipRate = row[1], .exponent = row[2], .excess = row[3], .v = row[4]});
  }
  return samples;
}

/// Whether `value` is `expected` up to `ulps` times the spacing of the numbers of its precision.
template <typename T>
bool matches(T value, double expected, double ulps) {
  return std::abs(static_cast<double>(value) - expected) <=
         ulps * static_cast<double>(std::numeric_limits<T>::epsilon()) * std::abs(expected);
}

} // namespace nonlineardamping

TEST_CASE_TEMPLATE("DR NonlinearDamping traction" * doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace nonlineardamping;

  for (const auto& sample : tractionSamples()) {
    CAPTURE(sample.exponent);
    CAPTURE(sample.v);
    const nrd::Damping<T> damping{static_cast<T>(sample.stress),
                                  static_cast<T>(sample.slipRate),
                                  static_cast<T>(sample.exponent)};
    const auto traction = nrd::dampingTraction(damping, static_cast<T>(sample.v));
    // the power multiplies the rounding of V and V_0 by the exponent
    const double ulps = 4 * sample.exponent;
    CHECK(matches(traction.value, sample.value, ulps));
    CHECK(matches(traction.slope, sample.slope, ulps));
  }
}

TEST_CASE_TEMPLATE("DR NonlinearDamping slip rate" * doctest::test_suite("dynamicrupture"),
                   T,
                   float,
                   double) {
  using namespace nonlineardamping;

  SUBCASE("balances the traction beyond the strength") {
    for (const auto& sample : slipRateSamples()) {
      CAPTURE(sample.exponent);
      CAPTURE(sample.excess);
      const nrd::Damping<T> damping{static_cast<T>(sample.stress),
                                    static_cast<T>(sample.slipRate),
                                    static_cast<T>(sample.exponent)};
      const auto slipRate =
          nrd::slipRateOf(damping, static_cast<T>(Eta), static_cast<T>(sample.excess));
      CHECK(matches(slipRate, sample.v, 8));
    }
  }

  SUBCASE("solves for any parameters") {
    // every step of the iteration has to stay above the solution, wherever that lies on the curve
    for (const double exponent : {1.0, 1.0001, 1.5, 2.0, 4.0, 16.0, 100.0}) {
      for (const double stress : {1e0, 1e4, 1e7, 1e9}) {
        for (const double scale : {1e-9, 1e-3, 1e0, 1e3}) {
          for (const double excess : {1e-6, 1e0, 1e5, 1e7, 1e9}) {
            CAPTURE(exponent);
            CAPTURE(stress);
            CAPTURE(scale);
            CAPTURE(excess);
            const nrd::Damping<T> damping{
                static_cast<T>(stress), static_cast<T>(scale), static_cast<T>(exponent)};
            const T slipRate =
                nrd::slipRateOf(damping, static_cast<T>(Eta), static_cast<T>(excess));
            REQUIRE(slipRate > 0);
            const double left = Eta * slipRate + nrd::dampingTraction(damping, slipRate).value;
            CHECK(matches(static_cast<T>(left), excess, 16 * exponent));
          }
        }
      }
    }
  }

  SUBCASE("zero up to the strength") {
    const nrd::Damping<T> damping{static_cast<T>(8e6), static_cast<T>(2), static_cast<T>(16)};
    CHECK(nrd::slipRateOf(damping, static_cast<T>(Eta), static_cast<T>(0)) == 0);
    CHECK(nrd::slipRateOf(damping, static_cast<T>(Eta), static_cast<T>(-1e6)) == 0);
  }

  SUBCASE("of the impedance alone without damping") {
    // where C_r is zero, V_0 is not read
    const auto notANumber = std::numeric_limits<T>::quiet_NaN();
    for (const T excess : {static_cast<T>(-1e6), static_cast<T>(0), static_cast<T>(3e6)}) {
      CAPTURE(excess);
      const T expected = excess > 0 ? excess / static_cast<T>(Eta) : static_cast<T>(0);
      CHECK(nrd::slipRateOf(nrd::NoDamping{}, static_cast<T>(Eta), excess) == expected);
      for (const T slipRate : {static_cast<T>(0), static_cast<T>(2), notANumber}) {
        const nrd::Damping<T> damping{static_cast<T>(0), slipRate, static_cast<T>(16)};
        CHECK(nrd::slipRateOf(damping, static_cast<T>(Eta), excess) == expected);
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_NONLINEARDAMPING_T_H_
