// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Numerical/Statistics.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::unit_test {
using seissol::statistics::Summary;

// ---------------------------------------------------------------------------
// Summary from single scalar
// ---------------------------------------------------------------------------

TEST_CASE("Summary from scalar" * doctest::test_suite("monitoring")) {
  Summary s(42.0);
  CHECK(s.mean == doctest::Approx(42.0));
  CHECK(s.min == doctest::Approx(42.0));
  CHECK(s.max == doctest::Approx(42.0));
  CHECK(s.median == doctest::Approx(42.0));
  // std and sum are default-initialized (0) for the scalar constructor
}

// ---------------------------------------------------------------------------
// Summary from vector: basic statistics
// ---------------------------------------------------------------------------

TEST_CASE("Summary from vector" * doctest::test_suite("monitoring")) {
  const std::vector<double> values = {1.0, 2.0, 3.0, 4.0, 5.0};
  Summary s(values);

  CHECK(s.min == doctest::Approx(1.0));
  CHECK(s.max == doctest::Approx(5.0));
  CHECK(s.mean == doctest::Approx(3.0));
  CHECK(s.median == doctest::Approx(3.0)); // odd count → middle element
  CHECK(s.sum == doctest::Approx(15.0));

  // std = sqrt(mean of squared deviations)
  // variance = ((1-3)^2 + (2-3)^2 + (3-3)^2 + (4-3)^2 + (5-3)^2) / 5
  //          = (4 + 1 + 0 + 1 + 4) / 5 = 2.0
  CHECK(s.std == doctest::Approx(std::sqrt(2.0)));
}

// ---------------------------------------------------------------------------
// Summary from even-length vector: median is average of two middle
// ---------------------------------------------------------------------------

TEST_CASE("Summary even count median" * doctest::test_suite("monitoring")) {
  const std::vector<double> values = {10.0, 20.0, 30.0, 40.0};
  Summary s(values);

  CHECK(s.median == doctest::Approx(25.0)); // (20+30)/2
  CHECK(s.min == doctest::Approx(10.0));
  CHECK(s.max == doctest::Approx(40.0));
  CHECK(s.mean == doctest::Approx(25.0));
  CHECK(s.sum == doctest::Approx(100.0));
}

// ---------------------------------------------------------------------------
// Summary: all identical values
// ---------------------------------------------------------------------------

TEST_CASE("Summary all identical" * doctest::test_suite("monitoring")) {
  const std::vector<double> values = {7.0, 7.0, 7.0};
  Summary s(values);

  CHECK(s.min == doctest::Approx(7.0));
  CHECK(s.max == doctest::Approx(7.0));
  CHECK(s.mean == doctest::Approx(7.0));
  CHECK(s.median == doctest::Approx(7.0));
  CHECK(s.std == doctest::Approx(0.0));
  CHECK(s.sum == doctest::Approx(21.0));
}

// ---------------------------------------------------------------------------
// Summary: two elements
// ---------------------------------------------------------------------------

TEST_CASE("Summary two elements" * doctest::test_suite("monitoring")) {
  const std::vector<double> values = {3.0, 7.0};
  Summary s(values);

  CHECK(s.min == doctest::Approx(3.0));
  CHECK(s.max == doctest::Approx(7.0));
  CHECK(s.mean == doctest::Approx(5.0));
  CHECK(s.median == doctest::Approx(5.0)); // (3+7)/2
  CHECK(s.sum == doctest::Approx(10.0));
  // variance = ((3-5)^2 + (7-5)^2) / 2 = (4+4)/2 = 4 → std = 2
  CHECK(s.std == doctest::Approx(2.0));
}

// ---------------------------------------------------------------------------
// Summary: unsorted input gets sorted internally
// ---------------------------------------------------------------------------

TEST_CASE("Summary handles unsorted input" * doctest::test_suite("monitoring")) {
  const std::vector<double> values = {5.0, 1.0, 3.0, 4.0, 2.0};
  Summary s(values);

  CHECK(s.min == doctest::Approx(1.0));
  CHECK(s.max == doctest::Approx(5.0));
  CHECK(s.median == doctest::Approx(3.0));
}

// ---------------------------------------------------------------------------
// Summary: single element vector
// ---------------------------------------------------------------------------

TEST_CASE("Summary single element vector" * doctest::test_suite("monitoring")) {
  const std::vector<double> values = {99.0};
  Summary s(values);

  CHECK(s.min == doctest::Approx(99.0));
  CHECK(s.max == doctest::Approx(99.0));
  CHECK(s.mean == doctest::Approx(99.0));
  CHECK(s.median == doctest::Approx(99.0));
  CHECK(s.sum == doctest::Approx(99.0));
  CHECK(s.std == doctest::Approx(0.0));
}

// ---------------------------------------------------------------------------
// Regression of y over x
// ---------------------------------------------------------------------------

TEST_CASE("Regression" * doctest::test_suite("monitoring")) {
  const auto add = [](seissol::statistics::RegressionSums& sums, double x, double y) {
    sums.x += x;
    sums.x2 += x * x;
    sums.xy += x * y;
    sums.y += y;
    sums.y2 += y * y;
    sums.n += 1;
  };
  const auto over = [&add](const std::vector<double>& x, const std::vector<double>& y) {
    seissol::statistics::RegressionSums sums;
    for (std::size_t i = 0; i < x.size(); ++i) {
      add(sums, x[i], y[i]);
    }
    return seissol::statistics::regression(sums);
  };

  SUBCASE("The coefficients and their errors") {
    // the products of the deviations from the means add up to 5 (x x), 4.7 (x y), 4.5 (y y)
    const auto result = over({1, 2, 3, 4}, {1.1, 1.9, 3.2, 3.8}).value();
    CHECK(result.slope == doctest::Approx(4.7 / 5));
    CHECK(result.constant == doctest::Approx(2.5 - 2.5 * 4.7 / 5));
    const auto variance = (4.5 - 4.7 * 4.7 / 5) / 2;
    CHECK(result.slopeError == doctest::Approx(std::sqrt(variance / 5)));
    // the mean of the squares of x is 7.5
    CHECK(result.constantError == doctest::Approx(std::sqrt(variance / 5 * 7.5)));
  }

  SUBCASE("No error for samples on a line") {
    const auto result = over({100, 200, 300}, {1.5, 2.5, 3.5}).value();
    CHECK(result.slope == doctest::Approx(0.01));
    CHECK(result.constant == doctest::Approx(0.5));
    CHECK(result.slopeError == doctest::Approx(0));
    CHECK(result.constantError == doctest::Approx(0));
  }

  SUBCASE("None where all samples have the same x") {
    CHECK_FALSE(over({3, 3, 3, 3}, {1, 2, 3, 4}).has_value());

    // here, the sum of the squares is rounded in almost every addition
    seissol::statistics::RegressionSums sums;
    for (std::size_t i = 0; i < 1'000'000; ++i) {
      add(sums, 1'000'003, static_cast<double>(i % 7));
    }
    CHECK_FALSE(seissol::statistics::regression(sums).has_value());
  }

  SUBCASE("None for up to two samples") {
    CHECK_FALSE(over({}, {}).has_value());
    CHECK_FALSE(over({1}, {1}).has_value());
    CHECK_FALSE(over({1, 2}, {1, 2}).has_value());
  }
}

TEST_CASE("Distribution" * doctest::test_suite("monitoring")) {
  using seissol::statistics::Distribution;

  SUBCASE("Without samples, there is neither a weight nor a quantile") {
    const Distribution none;
    CHECK(none.weight() == 0);
    CHECK(none.quantile(0.5) == 0);
  }

  SUBCASE("The same value in all samples is every quantile") {
    Distribution same;
    for (std::size_t i = 0; i < 100; ++i) {
      same.add(74.5, 0.25);
    }
    CHECK(same.weight() == doctest::Approx(25));
    for (const double share : {0.0, 0.05, 0.5, 1.0}) {
      CHECK(same.quantile(share) == doctest::Approx(74.5));
    }
  }

  SUBCASE("The quantiles are those of the weight") {
    // half of the weight in the smallest one, in any order
    Distribution weighted;
    weighted.add(3000, 1);
    weighted.add(2, 5);
    weighted.add(40, 3);
    weighted.add(500, 1);
    CHECK(weighted.quantile(0.05) == doctest::Approx(2));
    CHECK(weighted.quantile(0.5) == doctest::Approx(2));
    CHECK(weighted.quantile(0.6) == doctest::Approx(40));
    CHECK(weighted.quantile(0.85) == doctest::Approx(500));
    CHECK(weighted.quantile(1) == doctest::Approx(3000));
  }

  SUBCASE("The quantiles of a smooth distribution are exact but for the width of a bin") {
    Distribution uniform;
    constexpr std::size_t Count = 100'000;
    for (std::size_t i = 0; i < Count; ++i) {
      uniform.add(1 + 9 * (static_cast<double>(i) + 0.5) / Count, 1.0 / Count);
    }
    for (const double share : {0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0}) {
      CHECK(uniform.quantile(share) == doctest::Approx(1 + 9 * share).epsilon(0.011));
    }
  }

  SUBCASE("Values beyond the bins count as the outermost ones") {
    Distribution extreme;
    extreme.add(0, 1);
    extreme.add(1e30, 1);
    extreme.add(std::numeric_limits<double>::infinity(), 1);
    CHECK(extreme.weight() == doctest::Approx(3));
    CHECK(extreme.quantile(0.1) == doctest::Approx(std::exp2(-32)));
    CHECK(extreme.quantile(1) == doctest::Approx(std::exp2(32)));
  }
}

} // namespace seissol::unit_test
