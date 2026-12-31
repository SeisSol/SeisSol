// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_INTERVAL_H_
#define SEISSOL_SRC_EXPR_INTERVAL_H_

// Intervals of the values a backend computes, not of real numbers.
//
// An operation on intervals gives an interval that holds what any backend may compute for operands
// in those of its arguments (Arithmetic): in the type of the operation, rounded to the nearest
// number of the type, with a product contracted into a sum or not, a function of the maths library
// off by a few units in the last place, and a number too small to be a normal one flushed to zero
// or not. Rounding to the nearest is monotone, so the bounds of an operation that is rounded
// correctly are the operation at the bounds of its operands, without any slack: x * x <= 1 for
// |x| <= 1, and 1 - x * x >= 0, contracted or not.
//
// An infinity is a value like the others: [1, inf] holds the infinity that 1 / 0 or an overflow
// gives. A NaN is none, and has a flag of its own. The sign of zero is not known: [0, 1] holds the
// negative zero, whose reciprocal is the negative infinity.

#include "Expr/Ir.h"
#include "Expr/Program.h"

#include <limits>
#include <optional>
#include <string>

namespace seissol::expr {

/// What is known of a value: it is a number from `lo` to `hi`, both included, or, with `nan`, a
/// NaN. It is no number where lo > hi, and there is no such value without `nan`.
struct Interval {
  static constexpr double Infinity = std::numeric_limits<double>::infinity();

  double lo{-Infinity};
  double hi{Infinity};
  bool nan{true};

  /// Any value.
  [[nodiscard]] static constexpr Interval any() { return {}; }
  /// A number from `lo` to `hi`.
  [[nodiscard]] static constexpr Interval number(double lo, double hi) {
    return {.lo = lo, .hi = hi, .nan = false};
  }
  /// The value `value`, a NaN too.
  [[nodiscard]] static Interval of(double value);
  /// Only a NaN.
  [[nodiscard]] static constexpr Interval undefined() {
    return {.lo = Infinity, .hi = -Infinity, .nan = true};
  }
  /// No value: that of a point that does not exist.
  [[nodiscard]] static constexpr Interval none() {
    return {.lo = Infinity, .hi = -Infinity, .nan = false};
  }
  /// 0 or 1.
  [[nodiscard]] static constexpr Interval truthValue() {
    return {.lo = 0.0, .hi = 1.0, .nan = false};
  }

  [[nodiscard]] constexpr bool hasNumber() const { return lo <= hi; }
  [[nodiscard]] constexpr bool isNone() const { return !hasNumber() && !nan; }
  /// One number, no NaN.
  [[nodiscard]] constexpr bool isPoint() const { return lo == hi && !nan; }
  /// Whether it holds only numbers, none of them infinite.
  [[nodiscard]] constexpr bool isFinite() const {
    return hasNumber() && !nan && lo > -Infinity && hi < Infinity;
  }
  /// Whether its numbers have a lower and an upper bound.
  [[nodiscard]] constexpr bool isBounded() const { return lo > -Infinity && hi < Infinity; }
  [[nodiscard]] constexpr bool holds(double value) const {
    return value != value ? nan : lo <= value && value <= hi;
  }
  [[nodiscard]] constexpr bool operator==(const Interval& other) const {
    return lo == other.lo && hi == other.hi && nan == other.nan;
  }
  [[nodiscard]] constexpr bool operator!=(const Interval& other) const { return !(*this == other); }

  /// `2600 to 3300`, `2670`, `0 to inf, or NaN`.
  [[nodiscard]] std::string text() const;
};

/// The smallest interval that holds the values of both.
[[nodiscard]] Interval hull(const Interval& a, const Interval& b);
/// The values that are in both.
[[nodiscard]] Interval meet(const Interval& a, const Interval& b);
/// Whether a condition with this value holds, where it always does or never does: a condition is
/// true where it is not zero, a NaN included.
[[nodiscard]] std::optional<bool> truthOf(const Interval& condition);

/// How the backends of a program may compute, beyond what IEEE 754 fixes.
struct Arithmetic {
  /// Whether a product may be contracted into the sum it goes into (LowerOptions::contract).
  bool contracts{true};
  /// How far the functions of a maths library may be off, in units in the last place, as the check
  /// of a compiled kernel assumes it (Perturbation::boundedUlps).
  int functionUlps{4};
  /// Whether one of them is OpenCL C, which allows some functions more in binary32 (openClUlps()).
  bool openCl{false};
  /// The same of the division and the square root in binary32, which OpenCL does not round
  /// correctly (Perturbation::quotientUlps).
  int quotientUlps{0};

  /// How far the function `fn` of a maths library may be off in the type `type`.
  [[nodiscard]] int ulpsOf(Fn fn, ComputeType type) const {
    return openCl && type == ComputeType::F32 ? openClUlps(fn) : functionUlps;
  }
};

/// The values of the operation `fn` on operands in the intervals `args` (arity(fn) of them), in the
/// type `type`, F32 or F64, of which the ends of `args` are. The operands are taken for
/// independent of each other: x - x of an x from 0 to 1 is from -1 to 1 (see same()).
[[nodiscard]] Interval
    apply(Fn fn, const Interval* args, ComputeType type, const Arithmetic& arithmetic);

/// The values of the operation `fn` of two operands that are the same value, in the interval `x`.
[[nodiscard]] Interval
    applyToSame(Fn fn, const Interval& x, ComputeType type, const Arithmetic& arithmetic);

/// The values of the product of `x` and `y`, negated if `negative`, plus `z`, rounded once; with
/// `square`, x and y are the same value.
[[nodiscard]] Interval contracted(const Interval& x,
                                  const Interval& y,
                                  bool negative,
                                  bool square,
                                  const Interval& z,
                                  ComputeType type);

/// The values in `x`, converted to `type`: F32, rounded, or F64.
[[nodiscard]] Interval convert(const Interval& x, ComputeType type);

/// The next number of `type` below or above `x`: the largest number that is less, the smallest that
/// is greater.
[[nodiscard]] double before(double x, ComputeType type);
[[nodiscard]] double after(double x, ComputeType type);

/// `x`, with the exact values that an operation of the type `type` may have rounded, or flushed to
/// zero, into it, and been off by `ulps` units in the last place more.
[[nodiscard]] Interval unrounded(const Interval& x, ComputeType type, int ulps = 0);

/// `x` from the number of binary64 before it to the one after it: what bounds an exact value whose
/// bounds were computed with one rounding.
[[nodiscard]] Interval outward(const Interval& x);

/// `x` from the first number of `type` in it to the last.
[[nodiscard]] Interval fitted(const Interval& x, ComputeType type);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_INTERVAL_H_
