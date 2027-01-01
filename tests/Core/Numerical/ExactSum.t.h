// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_CORE_NUMERICAL_EXACTSUM_T_H_
#define SEISSOL_TESTS_CORE_NUMERICAL_EXACTSUM_T_H_

#include <doctest.h>

#include "Core/Numerical/ExactSum.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace exactsum {

inline double sumOf(const std::vector<double>& numbers) {
  numerical::ExactSum sum;
  for (const auto number : numbers) {
    sum += number;
  }
  return sum.value();
}

/// `count` numbers of both signs, whose sizes span `exponents` powers of two around one
inline std::vector<double> numbersOf(std::size_t count, int exponents) {
  // the same sequence with every standard library
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937_64 generator(42);
  std::vector<double> numbers(count);
  for (auto& number : numbers) {
    const auto fraction = static_cast<double>(generator() >> 11U) * 0x1p-52 - 1;
    const auto exponent =
        static_cast<int>(generator() % static_cast<std::uint64_t>(exponents)) - exponents / 2;
    number = std::ldexp(fraction, exponent);
  }
  return numbers;
}

} // namespace exactsum

TEST_CASE("ExactSum loses nothing") {
  using exactsum::sumOf;
  constexpr double Smallest = std::numeric_limits<double>::denorm_min();
  constexpr double Largest = std::numeric_limits<double>::max();

  CHECK(sumOf({}) == 0);
  CHECK(sumOf({1e300, 1, -1e300}) == 1);
  CHECK(sumOf({1, 1e-300, -1}) == 1e-300);
  CHECK(sumOf({Smallest, Smallest, -Smallest}) == Smallest);
  CHECK(sumOf({Largest, Smallest, -Largest}) == Smallest);
  // past the range of double precision and back
  CHECK(sumOf({Largest, Largest, -Largest}) == Largest);
  CHECK(sumOf({-Largest, -Largest, Largest}) == -Largest);

  for (const auto number : exactsum::numbersOf(1000, 2040)) {
    CHECK(sumOf({number}) == number);
  }
}

TEST_CASE("ExactSum rounds to the nearest number") {
  using exactsum::sumOf;
  // (the smallest number that no compiler takes for zero)
  constexpr double Smallest = std::numeric_limits<double>::min();

  // halfway between two numbers: to the even one; and to the nearer one if anything is added
  for (const double sign : {1.0, -1.0}) {
    CAPTURE(sign);
    CHECK(sumOf({sign, sign * 0x1p-53}) == sign);
    CHECK(sumOf({sign, sign * 0x1p-53, sign * Smallest}) == sign * (1 + 0x1p-52));
    CHECK(sumOf({sign, sign * 0x1p-52, sign * 0x1p-53}) == sign * (1 + 0x1p-51));
    CHECK(sumOf({sign, sign * 0x1p-52, sign * 0x1p-53, -sign * Smallest}) == sign * (1 + 0x1p-52));
  }

  // the sum of two numbers is what the processor makes of it, also among the smallest ones
  for (const int exponent : {0, -1040}) {
    const auto numbers = exactsum::numbersOf(2000, 60);
    for (std::size_t i = 0; i + 1 < numbers.size(); i += 2) {
      const double first = std::ldexp(numbers[i], exponent);
      const double second = std::ldexp(numbers[i + 1], exponent);
      CHECK(sumOf({first, second}) == first + second);
    }
  }
}

TEST_CASE("ExactSum does not depend on the order") {
  auto numbers = exactsum::numbersOf(5000, 400);
  const auto expected = exactsum::sumOf(numbers);

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937_64 generator(7);
  for (std::size_t partCount = 1; partCount < 6; ++partCount) {
    CAPTURE(partCount);
    std::shuffle(numbers.begin(), numbers.end(), generator);
    std::vector<numerical::ExactSum> parts(partCount);
    for (std::size_t i = 0; i < numbers.size(); ++i) {
      parts[i % partCount] += numbers[i];
    }
    numerical::ExactSum sum;
    for (const auto& part : parts) {
      sum += part;
    }
    CHECK(sum.value() == expected);
  }

  numerical::ThreadSums sums(2);
#pragma omp parallel for shared(numbers, sums)
  for (std::size_t i = 0; i < numbers.size(); ++i) {
    sums.own()[i % 2] += numbers[i];
  }
  REQUIRE(sums.size() == 2);
  auto sum = sums.total(0);
  sum += sums.total(1);
  CHECK(sum.value() == expected);
}

TEST_CASE("ExactSum knows NaN and infinity") {
  using exactsum::sumOf;
  constexpr double Infinity = std::numeric_limits<double>::infinity();
  constexpr double Nan = std::numeric_limits<double>::quiet_NaN();
  constexpr double Largest = std::numeric_limits<double>::max();

  CHECK(sumOf({1, Infinity, -1e300}) == Infinity);
  CHECK(sumOf({-Infinity, 1, -Infinity}) == -Infinity);
  CHECK(std::isnan(sumOf({Infinity, 1, -Infinity})));
  CHECK(std::isnan(sumOf({1, Nan, 1})));
  CHECK(std::isnan(sumOf({Infinity, Nan})));
  // the sum of finite numbers may still be beyond all of them
  CHECK(sumOf({Largest, Largest}) == Infinity);
  CHECK(sumOf(std::vector<double>(3000, -Largest)) == -Infinity);
}

TEST_CASE("ExactSum hands on its carries in time") {
  using numerical::ExactSum;
  // as after 2^29 - 1 additions, the words behind the digits hold their number first
  ExactSum::Words words{};
  words[33] = static_cast<std::int64_t>(0x1p61);
  words[34] = -static_cast<std::int64_t>(0x1p61);
  words[ExactSum::DigitCount] = static_cast<std::int64_t>(0x1p29) - 1;
  const double expected = std::ldexp(1.0, 61 + 32 * 33 - 1074) * (1 - 0x1p32);

  ExactSum sum(words);
  CHECK(sum.value() == expected);
  sum += 1;
  CHECK(sum.value() == expected + 1);
  sum += -1;
  CHECK(sum.value() == expected);
  CHECK(ExactSum(sum.words()).value() == expected);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_CORE_NUMERICAL_EXACTSUM_T_H_
