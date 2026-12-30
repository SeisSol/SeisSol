// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_PRAKASHCLIFTON_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_PRAKASHCLIFTON_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/PrakashClifton.h"

#include <cmath>
#include <limits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("DR PrakashClifton relaxes over a slip and over a time" *
                       doctest::test_suite("dynamicrupture"),
                   RealT,
                   float,
                   double) {
  using dr::friction_law::prakash_clifton::relax;
  using dr::friction_law::prakash_clifton::relaxedShare;
  const double tolerance = 10 * static_cast<double>(std::numeric_limits<RealT>::epsilon());
  const auto share = [](double slipRate, double duration, double vStar, double length) {
    return relaxedShare(static_cast<RealT>(slipRate),
                        static_cast<RealT>(duration),
                        static_cast<RealT>(vStar),
                        static_cast<RealT>(length));
  };

  // over the slip alone, however fast, and at rest over the time length / vStar
  CHECK(share(2.0, 0.05, 0.0, 0.1) == doctest::Approx(1 - std::exp(-1.0)).epsilon(tolerance));
  CHECK(share(0.5, 0.2, 0.0, 0.1) == doctest::Approx(1 - std::exp(-1.0)).epsilon(tolerance));
  CHECK(share(0.0, 0.5, 0.2, 0.1) == doctest::Approx(1 - std::exp(-1.0)).epsilon(tolerance));
  CHECK(share(1.5, 0.05, 0.5, 0.1) == doctest::Approx(1 - std::exp(-1.0)).epsilon(tolerance));
  // nothing without either
  CHECK(share(0.0, 0.5, 0.0, 0.1) == 0);
  CHECK(share(2.0, 0.0, 0.2, 0.1) == 0);
  // at once without a length
  CHECK(share(0.0, 1e-6, 0.2, 0.0) == 1);
  CHECK(share(2.0, 1e-6, 0.2, 1e-20) == 1);

  // two steps of half the time are the step
  const auto previous = static_cast<RealT>(-100.0);
  const auto target = static_cast<RealT>(-40.0);
  const auto half = share(2.0, 0.025, 0.1, 0.1);
  const auto whole = share(2.0, 0.05, 0.1, 0.1);
  CHECK(relax(relax(previous, target, half), target, half) ==
        doctest::Approx(relax(previous, target, whole)).epsilon(tolerance));
  // it stays at the target, once there
  const auto odd = static_cast<RealT>(-120.1e6);
  for (const double duration : {1e-9, 1e-4, 0.05, 10.0}) {
    CHECK(relax(odd, odd, share(2.0, duration, 0.1, 0.1)) == odd);
  }
  CHECK(relax(previous, target, share(2.0, 0.0, 0.1, 0.1)) == previous);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_PRAKASHCLIFTON_T_H_
