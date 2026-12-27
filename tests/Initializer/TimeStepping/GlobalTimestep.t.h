// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Initializer/TimeStepping/GlobalTimestep.h"
#include "TestHelper.h"

namespace seissol::unit_test {

TEST_CASE("The largest CFL number that was stable in the tests falls with the order") {
  using seissol::initializer::largestTestedCfl;
  CHECK(largestTestedCfl(4, false) == doctest::Approx(0.5));
  CHECK(largestTestedCfl(5, false) == doctest::Approx(0.45));
  CHECK(largestTestedCfl(6, false) == doctest::Approx(0.4));
  CHECK(largestTestedCfl(4, true) == doctest::Approx(0.45));
  CHECK(largestTestedCfl(6, true) == doctest::Approx(0.35));
  for (int order = 2; order < 8; ++order) {
    CHECK(largestTestedCfl(order + 1, false) <= largestTestedCfl(order, false));
    CHECK(largestTestedCfl(order, true) < largestTestedCfl(order, false));
  }
}

} // namespace seissol::unit_test
