// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_ROUGHNESSDRAG_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_ROUGHNESSDRAG_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/RoughnessDrag.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "TestConfigs.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("The drag of the roughness grows with the slip up to its limit" *
                       doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using dr::friction_law::drag::RoughnessDrag;
  constexpr auto Infinite = std::numeric_limits<RealT>::infinity();
  const auto tolerance = 4 * static_cast<double>(std::numeric_limits<RealT>::epsilon());
  constexpr RealT Stiffness = 2.0e7;

  // the magnitude of the drag at a slip
  const auto dragAt = [](const RoughnessDrag<RealT>& roughness, RealT slip) {
    return static_cast<double>(roughness.perSlip(slip) * slip);
  };

  SUBCASE("Without a limit") {
    const RoughnessDrag<RealT> roughness{.stiffness = Stiffness, .limit = Infinite};
    for (const double slip : {1e-12, 1e-3, 1.0, 40.0}) {
      CAPTURE(slip);
      CHECK(dragAt(roughness, static_cast<RealT>(slip)) ==
            doctest::Approx(2.0e7 * slip).epsilon(tolerance));
    }
  }

  SUBCASE("With one") {
    // it is reached at 0.25 m
    const RoughnessDrag<RealT> roughness{.stiffness = Stiffness, .limit = 5.0e6};
    for (const double slip : {1e-3, 0.2, 0.25, 0.3, 40.0}) {
      CAPTURE(slip);
      CHECK(dragAt(roughness, static_cast<RealT>(slip)) ==
            doctest::Approx(slip < 0.25 ? 2.0e7 * slip : 5.0e6).epsilon(tolerance));
    }
  }

  SUBCASE("Where the fault has not slipped, or has no roughness") {
    for (const RealT limit : {static_cast<RealT>(0), static_cast<RealT>(5.0e6), Infinite}) {
      CAPTURE(limit);
      const RoughnessDrag<RealT> rough{.stiffness = Stiffness, .limit = limit};
      CHECK(rough.perSlip(0) == 0);
      const RoughnessDrag<RealT> smooth{.stiffness = 0, .limit = limit};
      CHECK(smooth.perSlip(0) == 0);
      CHECK(smooth.perSlip(3) == 0);
    }
    const RoughnessDrag<RealT> dragless{.stiffness = Stiffness, .limit = 0};
    CHECK(dragless.perSlip(3) == 0);
  }
}

TEST_CASE_TEMPLATE_DEFINE("The drag of the roughness points against the slip of every point" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          DragOfThePoints) {
  using real = Real<Cfg>;
  using dr::friction_law::common::RangeType;
  constexpr auto NumPoints = dr::misc::NumPaddedPoints<Cfg>;
  constexpr std::array<double, 2> Load{6.0e6, -2.0e6};
  constexpr double Limit = 3.0e6;

  alignas(Alignment) real stiffness[NumPoints]{};
  alignas(Alignment) real limit[NumPoints]{};
  alignas(Alignment) real slip1[NumPoints]{};
  alignas(Alignment) real slip2[NumPoints]{};
  dr::FaultStresses<Cfg, Executor::Host> initial{};
  for (std::size_t point = 0; point < NumPoints; ++point) {
    // the slip turns over the points, from none on; some of them reach the limit
    const auto angle = 0.7 * static_cast<double>(point);
    const auto size = 0.1 * static_cast<double>(point % 4);
    slip1[point] = static_cast<real>(size * std::cos(angle));
    slip2[point] = static_cast<real>(size * std::sin(angle));
    stiffness[point] = static_cast<real>(1.0e7 + 1.0e5 * static_cast<double>(point));
    limit[point] = point % 8 < 4 ? static_cast<real>(Limit) / 2 : std::numeric_limits<real>::max();
    initial.normalStress[point] = static_cast<real>(-1.0e8);
    initial.fluidPressure[point] = static_cast<real>(4.0e7);
    initial.traction1[point] = static_cast<real>(Load[0]);
    initial.traction2[point] = static_cast<real>(Load[1]);
  }

  // rounding of the load, from which the drag is taken
  const auto tolerance = 1e7 * static_cast<double>(std::numeric_limits<real>::epsilon());
  const auto check = [&](std::size_t point, double traction1, double traction2) {
    CAPTURE(point);
    const auto size = std::hypot(static_cast<double>(slip1[point]), slip2[point]);
    const auto drag = std::min(size * stiffness[point], static_cast<double>(limit[point]));
    const auto share = size > 0 ? drag / size : 0;
    CHECK(std::abs(traction1 - (Load[0] - share * slip1[point])) <= tolerance);
    CHECK(std::abs(traction2 - (Load[1] - share * slip2[point])) <= tolerance);
  };

  auto stresses = initial;
  dr::friction_law::common::dragSlip<Cfg, RangeType::CPU>(stresses, stiffness, limit, slip1, slip2);
  for (std::size_t point = 0; point < NumPoints; ++point) {
    check(point, stresses.traction1[point], stresses.traction2[point]);
    // only the shear stress feels it
    CHECK(stresses.normalStress[point] == initial.normalStress[point]);
    CHECK(stresses.fluidPressure[point] == initial.fluidPressure[point]);
  }

  // the range of a thread of a GPU: a single point
  for (std::uint32_t point = 0; point < NumPoints; ++point) {
    dr::FaultStresses<Cfg, Executor::Device> ofPoint{};
    ofPoint.traction1[point] = initial.traction1[point];
    ofPoint.traction2[point] = initial.traction2[point];
    dr::friction_law::common::dragSlip<Cfg, RangeType::GPU>(
        ofPoint, stiffness, limit, slip1, slip2, point);
    check(point, ofPoint.traction1[point], ofPoint.traction2[point]);
  }
}

TEST_CASE_TEMPLATE_APPLY(DragOfThePoints, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_ROUGHNESSDRAG_T_H_
