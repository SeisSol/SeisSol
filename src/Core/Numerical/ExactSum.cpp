// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ExactSum.h"

#include "Core/Parallel/MPI.h"
#include "Core/Parallel/OpenMP.h"

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <vector>

namespace seissol::numerical {

void ExactSum::carry() {
  for (std::size_t i = 0; i + 1 < DigitCount; ++i) {
    // rounded down, so that the rest is not negative
    const auto over = words_[i] / DigitRange - (words_[i] % DigitRange < 0 ? 1 : 0);
    words_[i] -= over * DigitRange;
    words_[i + 1] += over;
  }
  // a digit is now what a single addition can make of it
  words_[Additions] = 1;
}

ExactSum& ExactSum::operator+=(const ExactSum& other) {
  const auto added = other.words();
  for (std::size_t i = 0; i < WordCount; ++i) {
    words_[i] += added[i];
  }
  if (words_[Additions] >= MaxAdditions) {
    carry();
  }
  return *this;
}

ExactSum::Words ExactSum::words() const {
  auto carried = *this;
  carried.carry();
  return carried.words_;
}

double ExactSum::value() const {
  if (words_[Nans] > 0 || (words_[PositiveInfinities] > 0 && words_[NegativeInfinities] > 0)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (words_[PositiveInfinities] > 0 || words_[NegativeInfinities] > 0) {
    return words_[PositiveInfinities] > 0 ? std::numeric_limits<double>::infinity()
                                          : -std::numeric_limits<double>::infinity();
  }

  // the absolute value: the digits of the opposite number if the last digit, which has the sign,
  // is negative
  auto absolute = *this;
  absolute.carry();
  const bool negative = absolute.words_[DigitCount - 1] < 0;
  if (negative) {
    for (std::size_t i = 0; i < DigitCount; ++i) {
      absolute.words_[i] = -absolute.words_[i];
    }
    absolute.carry();
  }
  const auto withSign = [&](double number) { return negative ? -number : number; };

  const auto digit = [&](std::size_t i) { return static_cast<std::uint64_t>(absolute.words_[i]); };
  if (digit(DigitCount - 1) > DigitMask) {
    // beyond the range of double precision by far
    return withSign(std::numeric_limits<double>::infinity());
  }

  std::size_t first = DigitCount;
  while (first > 0 && digit(first - 1) == 0) {
    --first;
  }
  if (first == 0) {
    return 0.0;
  }

  // The first 64 bits from the leading one on, and in the last of them, whether any bit behind them
  // is set: then the conversion rounds as if it had all bits.
  const auto digitFromFirst = [&](std::size_t i) { return first > i ? digit(first - 1 - i) : 0; };
  auto leading = (digitFromFirst(0) << DigitBits) | digitFromFirst(1);
  const auto zeros = static_cast<std::uint64_t>(std::countl_zero(leading));
  auto rest = digitFromFirst(2) << zeros;
  leading = (leading << zeros) | (rest >> DigitBits);
  rest &= DigitMask;
  for (std::size_t i = 3; i < first && rest == 0; ++i) {
    rest = digitFromFirst(i);
  }
  if (rest != 0) {
    leading |= 1U;
  }

  constexpr int SmallestExponent = -1074;
  const int position = static_cast<int>(DigitBits) * (static_cast<int>(first) - 2) -
                       static_cast<int>(zeros) + SmallestExponent;
  return withSign(std::ldexp(static_cast<double>(leading), position));
}

ThreadSums::ThreadSums(std::size_t count)
    : parts_(OpenMP::threadCount(), std::vector<ExactSum>(count)) {}

std::vector<ExactSum>& ThreadSums::own() { return parts_[OpenMP::threadId()]; }

ExactSum ThreadSums::total(std::size_t index) const {
  ExactSum sum;
  for (const auto& part : parts_) {
    sum += part[index];
  }
  return sum;
}

std::vector<double> sumOverRanks(const std::vector<ExactSum>& sums) {
  std::vector<std::int64_t> words;
  words.reserve(sums.size() * ExactSum::WordCount);
  for (const auto& sum : sums) {
    const auto own = sum.words();
    words.insert(words.end(), own.begin(), own.end());
  }
  Mpi::mpi.allreduceContainer(words, MPI_SUM);

  std::vector<double> values(sums.size());
  for (std::size_t i = 0; i < sums.size(); ++i) {
    ExactSum::Words all{};
    std::copy_n(words.data() + i * ExactSum::WordCount, ExactSum::WordCount, all.begin());
    values[i] = ExactSum(all).value();
  }
  return values;
}

std::vector<double> sumOverRanks(const ThreadSums& sums) {
  std::vector<ExactSum> totals;
  totals.reserve(sums.size());
  for (std::size_t i = 0; i < sums.size(); ++i) {
    totals.push_back(sums.total(i));
  }
  return sumOverRanks(totals);
}

} // namespace seissol::numerical
