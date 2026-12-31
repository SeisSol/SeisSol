// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_EQUILIBRIUM_REST_T_H_
#define SEISSOL_TESTS_FEATURES_EQUILIBRIUM_REST_T_H_

// When the pre-run for the equilibrium is at rest, and what brings it there the soonest.

#include "Features/Equilibrium/EquilibriumParameters.h"
#include "Features/Equilibrium/Output/RestMonitor.h"
#include "Features/Equilibrium/Solver/Damping.h"

#include <cmath>
#include <cstddef>
#include <numbers>

namespace seissol::unit_test {

namespace resttest {

/// How far an oscillation of the angular frequency `frequency` is from its rest at the time
/// `time`, under the damping `damping`: it starts at rest at the distance 1.
inline double distance(double frequency, double damping, double time) {
  const double half = damping / 2;
  const double fade = std::exp(-half * time);
  const double difference = half * half - frequency * frequency;
  const double root = std::sqrt(std::abs(difference));
  if (difference > 0) {
    // (the slower one of the two parts is all that lasts)
    return fade * (std::cosh(root * time) + half / root * std::sinh(root * time));
  }
  return fade * (std::cos(root * time) + half / root * std::sin(root * time));
}

} // namespace resttest

TEST_CASE("What fades by the same factor twice in a row does so steadily" *
          doctest::test_suite("features")) {
  equilibrium::Fading fading;
  CHECK_FALSE(fading.steadyFactor().has_value());
  fading.add(8);
  fading.add(4);
  CHECK_FALSE(fading.steadyFactor().has_value());
  fading.add(2);
  REQUIRE(fading.steadyFactor().has_value());
  CHECK(fading.steadyFactor().value() == doctest::Approx(0.5));

  // by a quarter now, but by one half before
  fading.add(0.5);
  CHECK_FALSE(fading.steadyFactor().has_value());

  // nothing moves any more
  fading.add(0);
  CHECK_FALSE(fading.steadyFactor().has_value());
  fading.add(0);
  CHECK_FALSE(fading.steadyFactor().has_value());

  fading.restart();
  fading.add(8);
  fading.add(4);
  CHECK_FALSE(fading.steadyFactor().has_value());
}

TEST_CASE("The creep of an oscillation tells its frequency, and so the damping it needs" *
          doctest::test_suite("features")) {
  constexpr double Frequency = 0.7;
  constexpr double Interval = 1.3;
  constexpr std::size_t Before = 20;

  // too much damping: the oscillation creeps, by a factor that tells
  for (const double excess : {1.1, 1.5, 3.0, 20.0}) {
    CAPTURE(excess);
    const double damping = excess * equilibrium::criticalDamping(Frequency);
    const double factor = resttest::distance(Frequency, damping, (Before + 1) * Interval) /
                          resttest::distance(Frequency, damping, Before * Interval);
    const auto found = equilibrium::frequencyOfCreep(factor, Interval, damping);
    REQUIRE(found.has_value());
    CHECK(found.value() == doctest::Approx(Frequency).epsilon(1e-6));

    // the critical one is the best: after the same time, less is left with it than with more
    const double best = equilibrium::criticalDamping(Frequency) * (1 + 1e-9);
    const double time = Before * Interval;
    CHECK(resttest::distance(Frequency, best, time) < resttest::distance(Frequency, damping, time));
  }

  // what fades faster than a creep can, or does not fade, tells nothing
  constexpr double Damping = 2.0;
  CHECK_FALSE(
      equilibrium::frequencyOfCreep(std::exp(-1.01 * Damping / 2 * Interval), Interval, Damping)
          .has_value());
  CHECK_FALSE(equilibrium::frequencyOfCreep(1.0, Interval, Damping).has_value());
  CHECK_FALSE(equilibrium::frequencyOfCreep(1.5, Interval, Damping).has_value());
  CHECK_FALSE(equilibrium::frequencyOfCreep(0.0, Interval, Damping).has_value());
}

TEST_CASE("The slowest oscillation of a block" * doctest::test_suite("features")) {
  using Sides = initializer::parameters::EquilibriumSides;
  const double pi = std::acos(-1.0);

  SUBCASE("A fluid swings up and down, by a quarter of a wave") {
    const equilibrium::Block sea{
        .extents = {100, 50, 4}, .density = 1000, .lambda = 1000 * 1500.0 * 1500.0, .mu = 0};
    CHECK(equilibrium::slowestFrequency(sea, Sides::Rollers) ==
          doctest::Approx(2 * pi * 1500 / (4 * 4)));
    CHECK(equilibrium::slowestFrequency(sea, Sides::Fixed) ==
          doctest::Approx(2 * pi * 1500 / (4 * 4)));
  }

  // a Poisson solid
  equilibrium::Block block{
      .extents = {1, 1, 1}, .density = 2700, .lambda = 2700 * 9.0e6, .mu = 2700 * 9.0e6};
  constexpr double Shear = 3000;

  constexpr double Pressure = 3000 * std::numbers::sqrt3;

  SUBCASE("A deep block on rollers: up and down, by a quarter of a wave") {
    block.extents = {1e4, 1e4, 1e6};
    CHECK(equilibrium::slowestFrequency(block, Sides::Rollers) ==
          doctest::Approx(2 * pi * Pressure / (4 * 1e6)));
  }
  SUBCASE("A block on rollers, nearly as deep as wide: as a thick plate with its mirror image") {
    // for the product 2 of the wave number and half of the thickness of the plate, the equation of
    // Rayleigh and Lamb has the solution 1.2334 for the speed over the one of the S waves
    block.extents = {1e4, 1e4, 2 * 1e4 / pi};
    CHECK(equilibrium::slowestFrequency(block, Sides::Rollers) ==
          doctest::Approx(pi / 1e4 * 1.2334 * Shear).epsilon(0.01));
  }
  SUBCASE("A flat block on rollers: it stretches as a thin plate, along its longer side") {
    block.extents = {1e5, 4e5, 1e3};
    // the speed 2 sqrt((1 - (vs / vp)^2)) vs of long waves along a plate
    CHECK(equilibrium::slowestFrequency(block, Sides::Rollers) ==
          doctest::Approx(pi / 4e5 * 2 * std::sqrt(2.0 / 3.0) * Shear).epsilon(0.01));
  }
  SUBCASE("A block between rigid walls: sideways, at rest at the bottom and at the sides") {
    block.extents = {4e5, 2e5, 1e3};
    CHECK(equilibrium::slowestFrequency(block, Sides::Fixed) ==
          doctest::Approx(pi * Shear * std::hypot(1 / 2e3, 1 / 4e5)));
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_EQUILIBRIUM_REST_T_H_
