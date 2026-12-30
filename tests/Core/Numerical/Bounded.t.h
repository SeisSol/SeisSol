// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_CORE_NUMERICAL_BOUNDED_T_H_
#define SEISSOL_TESTS_CORE_NUMERICAL_BOUNDED_T_H_

#include "Core/Numerical/Bounded.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("allBounded finds every number that is not below the bound", T, float, double) {
  using Limits = std::numeric_limits<T>;
  // more than the vectors of any processor hold, and no multiple of them
  static constexpr std::size_t Count = 37;

  const auto check = [](T bound, const std::vector<T>& below, const std::vector<T>& beyond) {
    CAPTURE(bound);
    std::vector<T> data(Count);
    for (std::size_t i = 0; i < Count; ++i) {
      data[i] = below[i % below.size()];
    }
    CHECK(numerical::allBounded(data.data(), Count, bound));
    CHECK(numerical::allBounded(data.data(), 0, bound));

    for (const T value : beyond) {
      CAPTURE(value);
      for (std::size_t i = 0; i < Count; ++i) {
        CAPTURE(i);
        auto changed = data;
        changed[i] = value;
        CHECK_FALSE(numerical::allBounded(changed.data(), Count, bound));
        // only as many numbers as it is asked for
        CHECK(numerical::allBounded(changed.data(), i, bound));
      }
    }
  };

  const std::vector<T> infinite{Limits::infinity(),
                                -Limits::infinity(),
                                Limits::quiet_NaN(),
                                -Limits::quiet_NaN(),
                                Limits::signaling_NaN()};
  // numbers whose exponents are the smallest and the largest ones
  check(Limits::infinity(),
        {0, -T(0), 1, -1, Limits::denorm_min(), -Limits::min(), Limits::max(), Limits::lowest()},
        infinite);

  const T bound = 1e30;
  const T before = std::nextafter(bound, T(0));
  auto beyond = infinite;
  beyond.insert(beyond.end(),
                {bound, -bound, std::nextafter(bound, Limits::max()), Limits::max(), -2 * bound});
  check(bound, {0, -T(0), 1, -1, Limits::denorm_min(), before, -before}, beyond);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_CORE_NUMERICAL_BOUNDED_T_H_
