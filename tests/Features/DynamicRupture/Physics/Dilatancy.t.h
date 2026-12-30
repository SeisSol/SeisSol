// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_DILATANCY_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_DILATANCY_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/Dilatancy.h"
#include "Features/DynamicRupture/Physics/Dual.h"

#include <cmath>
#include <limits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("DR Dilatancy lets the porosity approach its steady state" *
                       doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using dr::friction_law::Dual;
  using Step = dr::friction_law::dilatancy::PorosityStep<RealT>;
  constexpr double Coefficient = 1.7e-4;
  constexpr double ReferenceSlipRate = 1e-6;
  constexpr double SlipScale = 0.01;
  const double tolerance = 20 * static_cast<double>(std::numeric_limits<RealT>::epsilon());
  const auto stepOf = [](double porosity, double duration) {
    return Step{.porosity = static_cast<RealT>(porosity),
                .coefficient = static_cast<RealT>(Coefficient),
                .referenceSlipRate = static_cast<RealT>(ReferenceSlipRate),
                .durationPerSlip = static_cast<RealT>(duration / SlipScale)};
  };
  const auto steadyAt = [](double slipRate) {
    return Coefficient * std::log(slipRate / ReferenceSlipRate);
  };
  // the largest porosity of the steady states below
  const double scale = 20 * Coefficient;

  SUBCASE("With the rate of the slip, and its derivative") {
    for (const double porosity : {-1e-3, 0.0, 2e-3}) {
      for (const double slipRate : {1e-12, 1e-6, 1e-3, 1.0, 20.0}) {
        for (const double duration : {1e-6, 1e-3, 1.0}) {
          CAPTURE(porosity);
          CAPTURE(slipRate);
          CAPTURE(duration);
          const auto step = stepOf(porosity, duration);
          const double decay = std::exp(-slipRate * duration / SlipScale);
          const double change =
              (porosity - steadyAt(slipRate)) * std::expm1(-slipRate * duration / SlipScale);
          CHECK(step.change(static_cast<RealT>(slipRate)) ==
                doctest::Approx(change).epsilon(tolerance).scale(scale));

          const auto dual = step.change(Dual<RealT>(static_cast<RealT>(slipRate), 1));
          const double derivative =
              Coefficient / slipRate * -std::expm1(-slipRate * duration / SlipScale) +
              (steadyAt(slipRate) - porosity) * duration / SlipScale * decay;
          CHECK(dual.value == doctest::Approx(change).epsilon(tolerance).scale(scale));
          CHECK(dual.derivative ==
                doctest::Approx(derivative).epsilon(tolerance).scale(scale * duration / SlipScale));
        }
      }
    }
  }

  SUBCASE("The same way in two steps") {
    const auto slipRate = static_cast<RealT>(0.5);
    const auto whole = stepOf(1e-4, 0.02);
    auto half = stepOf(1e-4, 0.01);
    half.porosity += half.change(slipRate);
    half.porosity += half.change(slipRate);
    CHECK(half.porosity ==
          doctest::Approx(whole.porosity + whole.change(slipRate)).epsilon(tolerance));
  }

  SUBCASE("It stays there, once it has got there") {
    for (const double slipRate : {1e-12, 1e-6, 0.03, 7.0}) {
      CAPTURE(slipRate);
      // so far that nothing of the start is left
      auto step = stepOf(-3e-3, 1e3 * SlipScale / slipRate);
      step.porosity += step.change(static_cast<RealT>(slipRate));
      CHECK(step.porosity ==
            doctest::Approx(steadyAt(slipRate)).epsilon(tolerance).scale(Coefficient));
      const RealT reached = step.porosity;
      for (const double duration : {1e-9, 1e-4, 1e3}) {
        CAPTURE(duration);
        auto next = stepOf(0, duration);
        next.porosity = reached;
        for (int i = 0; i < 3; ++i) {
          next.porosity += next.change(static_cast<RealT>(slipRate));
        }
        CHECK(next.porosity == doctest::Approx(reached).epsilon(tolerance).scale(Coefficient));
      }
    }
  }

  SUBCASE("Nothing without dilatancy, and without slip") {
    auto step = stepOf(0, 0.1);
    step.coefficient = 0;
    CHECK(step.change(static_cast<RealT>(2.0)) == 0);
    CHECK(std::abs(stepOf(0, 0.1).change(static_cast<RealT>(1e-30))) < 1e-30);
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_DILATANCY_T_H_
