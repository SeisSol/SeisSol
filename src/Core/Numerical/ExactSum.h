// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_EXACTSUM_H_
#define SEISSOL_SRC_CORE_NUMERICAL_EXACTSUM_H_

#include "Core/Common/BitCast.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::numerical {

/**
 * A sum of numbers in double precision without any rounding, but for the one of its value(). So it
 * depends neither on the order of the numbers nor on how they are spread over threads and ranks.
 *
 * Every finite number in double precision is a whole multiple of the smallest one, 2^-1074, and so
 * is their sum. It is held as such a multiple, in digits of 32 bits which cover the whole range of
 * double precision (cf. Kulisch and Snyder, 2011, "The exact dot product as basic tool for long
 * interval arithmetic", Computing 91). A digit has the 64 bits of a signed integer, so that the
 * carries can wait, and two sums add up digit by digit.
 *
 * NaN and infinity are counted, and make the sum what they would make of any other.
 */
class ExactSum {
  public:
  /// how many digits it takes for the largest number in double precision, 2^1024
  static constexpr std::size_t DigitCount = 66;
  /// the digits, and the counts of the additions, the NaNs, and the infinities of both signs
  static constexpr std::size_t WordCount = DigitCount + 4;
  /// A sum as integers, which add up one by one to those of the sum of several sums.
  using Words = std::array<std::int64_t, WordCount>;

  ExactSum() = default;
  /// the sum that words() has given, or the sum of several of them that have been added up
  explicit ExactSum(const Words& words) : words_(words) {}

  /// adds a number
  ExactSum& operator+=(double number) {
    const auto bits = common::bitCast<std::uint64_t>(number);
    const auto exponent = (bits >> FractionBits) & ExponentMask;
    const auto fraction = bits & ((std::uint64_t{1} << FractionBits) - 1);
    const bool negative = (bits >> 63U) != 0;
    if (exponent == ExponentMask) {
      const auto infinities = negative ? NegativeInfinities : PositiveInfinities;
      ++words_[fraction != 0 ? Nans : infinities];
      return *this;
    }
    // the number is mantissa * 2^position, in units of the smallest one
    const auto mantissa = exponent == 0 ? fraction : fraction | (std::uint64_t{1} << FractionBits);
    const auto position = exponent == 0 ? 0 : exponent - 1;
    const auto digit = position / DigitBits;
    const auto shift = position % DigitBits;
    const auto low = (mantissa & DigitMask) << shift;
    const auto high = (mantissa >> DigitBits) << shift;
    const std::int64_t sign = negative ? -1 : 1;
    words_[digit] += sign * static_cast<std::int64_t>(low & DigitMask);
    words_[digit + 1] += sign * static_cast<std::int64_t>((low >> DigitBits) + (high & DigitMask));
    words_[digit + 2] += sign * static_cast<std::int64_t>(high >> DigitBits);
    if (++words_[Additions] >= MaxAdditions) {
      carry();
    }
    return *this;
  }

  /// adds another sum
  ExactSum& operator+=(const ExactSum& other);

  /// The sum, rounded to the nearest number in double precision; NaN or infinity if it is none.
  [[nodiscard]] double value() const;

  /// The sum as integers. Those of up to 2^29 sums can be added up (e.g. by MPI).
  [[nodiscard]] Words words() const;

  private:
  static constexpr std::uint64_t FractionBits = 52;
  static constexpr std::uint64_t ExponentMask = 0x7ff;
  static constexpr std::uint64_t DigitBits = 32;
  static constexpr std::uint64_t DigitMask = 0xffffffff;
  static constexpr std::int64_t DigitRange = 4'294'967'296; // 2^32

  // the words behind the digits
  static constexpr std::size_t Additions = DigitCount;
  static constexpr std::size_t Nans = DigitCount + 1;
  static constexpr std::size_t PositiveInfinities = DigitCount + 2;
  static constexpr std::size_t NegativeInfinities = DigitCount + 3;

  /// After as many additions, the digits hand on their carries. One addition changes a digit by
  /// less than 2^33, so that it stays below 2^62.
  static constexpr std::int64_t MaxAdditions = 536'870'912; // 2^29

  /// Hands on the carries, so that all digits but the last one are between 0 and 2^32.
  void carry();

  Words words_{};
};

/**
 * Sums that the threads of a parallel loop add up together, each in a part of its own:
 *
 *     ThreadSums sums(count);
 *     #pragma omp parallel for
 *     for (...) {
 *       sums.own()[i] += ...;
 *     }
 *     sums.total(i);
 */
class ThreadSums {
  public:
  /// `count` sums, for the loops that the calling thread starts
  explicit ThreadSums(std::size_t count);

  /// the part of the calling thread in all sums
  [[nodiscard]] std::vector<ExactSum>& own();

  /// how many sums there are
  [[nodiscard]] std::size_t size() const { return parts_.front().size(); }

  /// the sum `index`, over all threads
  [[nodiscard]] ExactSum total(std::size_t index) const;

  private:
  std::vector<std::vector<ExactSum>> parts_;
};

/// The values of the sums `sums` over all ranks, on all of them. Collective.
[[nodiscard]] std::vector<double> sumOverRanks(const std::vector<ExactSum>& sums);

/// The values of the sums `sums` over all threads and ranks, on all ranks. Collective.
[[nodiscard]] std::vector<double> sumOverRanks(const ThreadSums& sums);

} // namespace seissol::numerical

#endif // SEISSOL_SRC_CORE_NUMERICAL_EXACTSUM_H_
