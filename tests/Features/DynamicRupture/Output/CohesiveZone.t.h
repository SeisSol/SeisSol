// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONE_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONE_T_H_

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/CohesiveZone.h"
#include "Features/DynamicRupture/Physics/Weakening.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>

namespace seissol::unit_test {

namespace cohesivezone {

using Place = Eigen::Vector<double, Cell::Dim>;

/// The times of the points of a face, of all fused simulations.
template <typename Cfg>
using FaceTimes = std::array<Real<Cfg>, dr::misc::NumPaddedPoints<Cfg>>;

/// a face with sides of some 100 m, whose first corner is far from the origin
inline const Place Corner{1200.0, -3400.0, -560.0};
inline const dr::output::FaceJacobian Jacobian{{80.0, -20.0}, {30.0, 90.0}, {-10.0, 25.0}};

/// the speed that no front exceeds, in m/s
constexpr double Fastest = 6000;

template <typename Cfg>
constexpr double Tolerance = 1e4 * std::numeric_limits<Real<Cfg>>::epsilon();

/// Sets the time at every point of the face to what `time` gives for its place and simulation.
template <typename Cfg, typename F>
FaceTimes<Cfg> timesOf(const F& time) {
  const auto points = init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
  FaceTimes<Cfg> times{};
  for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    const Place place =
        Corner + Jacobian * Eigen::Vector<double, Face::Dim>{points(point, 0), points(point, 1)};
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      times[point * Cfg::NumSimulations + sim] = static_cast<Real<Cfg>>(time(place, sim));
    }
  }
  return times;
}

} // namespace cohesivezone

TEST_CASE("The size of a face is the edge of an equilateral triangle" *
          doctest::test_suite("dynamicrupture")) {
  const dr::output::FaceJacobian equilateral{
      {50.0, 100.0}, {std::numbers::sqrt3 * 50.0, 0.0}, {0.0, 0.0}};
  const double area = dr::output::faceArea(equilateral);
  CHECK(area == doctest::Approx(std::numbers::sqrt3 / 4 * 100 * 100));
  CHECK(dr::output::faceSize(area) == doctest::Approx(100));
}

TEST_CASE("The higher the order, the fewer faces a cohesive zone needs" *
          doctest::test_suite("dynamicrupture")) {
  for (std::size_t order = 2; order < 8; ++order) {
    CAPTURE(order);
    CHECK(dr::output::requiredFaces(order + 1) < dr::output::requiredFaces(order));
  }
  // (there are no others)
  CHECK(dr::output::requiredFaces(1) == dr::output::requiredFaces(2));
  CHECK(dr::output::requiredFaces(9) == dr::output::requiredFaces(8));
}

TEST_CASE("The width that a cohesive zone is expected to have" *
          doctest::test_suite("dynamicrupture")) {
  // the fault of TPV3 and TPV5, whose zone would be 620 m wide at rest (Day et al., 2005)
  constexpr double ShearModulus = 32.04e9;
  const dr::friction_law::Weakening weakening{.strength = 81.24e6, .residual = 63e6, .slip = 0.4};
  const double atRest = 620.8;
  CHECK(dr::output::expectedCohesiveZoneWidth(weakening, ShearModulus) ==
        doctest::Approx(atRest * std::sqrt(1 - 0.9 * 0.9)).epsilon(1e-3));
}

TEST_CASE("Where a rupture can spread" * doctest::test_suite("dynamicrupture")) {
  using dr::output::canRupture;
  const dr::friction_law::Weakening weakening{.strength = 81.24e6, .residual = 63e6, .slip = 0.4};
  // the initial stress of TPV5, and the one where its rupture starts
  CHECK(canRupture(weakening, 70e6));
  CHECK(canRupture(weakening, 81.6e6));
  // a stress below that of a sliding fault, and hardly above it
  CHECK_FALSE(canRupture(weakening, 62e6));
  CHECK_FALSE(canRupture(weakening, 64e6));
  // a barrier, and a fault that does not weaken
  CHECK_FALSE(canRupture({.strength = 1.2e12, .residual = 63e6, .slip = 0.4}, 70e6));
  CHECK_FALSE(canRupture({.strength = 60e6, .residual = 63e6, .slip = 0.4}, 70e6));
}

TEST_CASE_TEMPLATE_DEFINE("The width of the cohesive zone on a face" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CohesiveZoneWidth) {
  using namespace cohesivezone;
  using dr::output::cohesiveZoneWidth;

  // a front in the plane of the face, in another direction in each of the simulations, which gets
  // there after half a second
  const auto direction = [](std::size_t sim) -> Place {
    const double angle = 0.7 + 0.4 * sim;
    const Place first = Jacobian.col(0).normalized();
    const Place second = (Jacobian.col(1) - Jacobian.col(1).dot(first) * first).normalized();
    return std::cos(angle) * first + std::sin(angle) * second;
  };
  const auto speed = [](std::size_t sim) { return 2500.0 + 100 * sim; };
  const auto front = [&](const Place& place, std::size_t sim) {
    return 0.5 + direction(sim).dot(place - Corner) / speed(sim);
  };

  SUBCASE("is the way of the front while the strength falls") {
    const auto rupture = timesOf<Cfg>(front);
    const auto dynamic =
        timesOf<Cfg>([&](const Place& place, std::size_t sim) { return front(place, sim) + 0.03; });
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const auto width =
          cohesiveZoneWidth<Cfg>(rupture.data(), dynamic.data(), sim, Jacobian, Fastest);
      REQUIRE(width.has_value());
      CHECK(width.value() == doctest::Approx(0.03 * speed(sim)).epsilon(Tolerance<Cfg>));
    }
  }

  SUBCASE("takes the mean of the time that the strength falls") {
    // which is the one at the center of the face, if it changes linearly
    const Place center = Corner + Jacobian * Eigen::Vector2d{1.0 / 3, 1.0 / 3};
    const auto fall = [&](const Place& place) { return 0.03 + 1e-4 * (place - center).x(); };
    const auto rupture = timesOf<Cfg>(front);
    const auto dynamic = timesOf<Cfg>(
        [&](const Place& place, std::size_t sim) { return front(place, sim) + fall(place); });
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const auto width =
          cohesiveZoneWidth<Cfg>(rupture.data(), dynamic.data(), sim, Jacobian, Fastest);
      REQUIRE(width.has_value());
      CHECK(width.value() == doctest::Approx(0.03 * speed(sim)).epsilon(Tolerance<Cfg>));
    }
  }

  SUBCASE("takes a front that jumps at the speed of the fastest wave") {
    const auto rupture =
        timesOf<Cfg>([](const Place& /*place*/, std::size_t /*sim*/) { return 0.5; });
    const auto dynamic =
        timesOf<Cfg>([](const Place& /*place*/, std::size_t /*sim*/) { return 0.53; });
    for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
      const auto width =
          cohesiveZoneWidth<Cfg>(rupture.data(), dynamic.data(), sim, Jacobian, Fastest);
      REQUIRE(width.has_value());
      CHECK(width.value() == doctest::Approx(0.03 * Fastest).epsilon(Tolerance<Cfg>));
    }
  }

  SUBCASE("is unknown until the strength has fallen at all points") {
    const auto rupture = timesOf<Cfg>(front);
    const auto dynamic =
        timesOf<Cfg>([&](const Place& place, std::size_t sim) { return front(place, sim) + 0.03; });
    for (std::size_t point = 0; point < dr::misc::NumBoundaryGaussPoints<Cfg>; ++point) {
      for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
        const auto entry = point * Cfg::NumSimulations + sim;
        auto missing = dynamic;
        missing[entry] = 0;
        auto never = rupture;
        never[entry] = 0;
        // the other simulations have theirs
        for (std::size_t other = 0; other < Cfg::NumSimulations; ++other) {
          CHECK(cohesiveZoneWidth<Cfg>(rupture.data(), missing.data(), other, Jacobian, Fastest)
                    .has_value() == (other != sim));
          CHECK(cohesiveZoneWidth<Cfg>(never.data(), dynamic.data(), other, Jacobian, Fastest)
                    .has_value() == (other != sim));
        }
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(CohesiveZoneWidth, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_OUTPUT_COHESIVEZONE_T_H_
