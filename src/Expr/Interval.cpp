// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Interval.h"

#include "Expr/Interp.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

namespace seissol::expr {

namespace {

constexpr double Inf = Interval::Infinity;
constexpr double Pi = std::numbers::pi;

template <typename T>
T below(T x) {
  return std::nextafter(x, -std::numeric_limits<T>::infinity());
}

template <typename T>
T above(T x) {
  return std::nextafter(x, std::numeric_limits<T>::infinity());
}

/// A lower bound of what a library gives that is off by `ulps`, wherever the exact value is no less
/// than the one `x` stands for: what the library of this build gives for it, off by up to one. An
/// error in units in the last place leaves the sign, and zero.
template <typename T>
T lowered(T x, int ulps) {
  if (ulps == 0 || x == T(0) || x == -std::numeric_limits<T>::infinity()) {
    return x;
  }
  const T finite = std::min(x, std::numeric_limits<T>::max());
  const T units = static_cast<T>(ulps + 1);
  const T least = below(finite - std::abs(finite) * (units * std::numeric_limits<T>::epsilon()) -
                        units * std::numeric_limits<T>::denorm_min());
  return finite > 0 ? std::max(least, T(0)) : least;
}

template <typename T>
T raised(T x, int ulps) {
  return -lowered(-x, ulps);
}

/// The interval from `lo` to `hi`, what an operation of the type T gives: a number too small to be
/// a normal one may be flushed to zero.
template <typename T>
Interval made(T lo, T hi, bool nan) {
  constexpr T Least = std::numeric_limits<T>::min();
  if (lo > 0 && lo < Least) {
    lo = 0;
  }
  if (hi < 0 && hi > -Least) {
    hi = 0;
  }
  return {.lo = static_cast<double>(lo), .hi = static_cast<double>(hi), .nan = nan};
}

/// Nothing to compute with: no value, or only NaN, of which every operation here gives NaN.
std::optional<Interval> undefinedOf(const Interval& x, const Interval& y) {
  if (x.isNone() || y.isNone()) {
    return Interval::none();
  }
  if (!x.hasNumber() || !y.hasNumber()) {
    return Interval::undefined();
  }
  return std::nullopt;
}

Interval negated(const Interval& x) {
  return x.hasNumber() ? Interval{.lo = -x.hi, .hi = -x.lo, .nan = x.nan} : x;
}

template <typename T>
Interval sum(const Interval& x, const Interval& y) {
  if (const auto nothing = undefinedOf(x, y)) {
    return *nothing;
  }
  const bool nan = x.nan || y.nan || (x.hi == Inf && y.lo == -Inf) || (x.lo == -Inf && y.hi == Inf);
  const T lo = static_cast<T>(x.lo) + static_cast<T>(y.lo);
  const T hi = static_cast<T>(x.hi) + static_cast<T>(y.hi);
  return made<T>(std::isnan(lo) ? -std::numeric_limits<T>::infinity() : lo,
                 std::isnan(hi) ? std::numeric_limits<T>::infinity() : hi,
                 nan);
}

/// The product at a corner: of zero and an infinity, that of zero and the numbers before it.
template <typename T>
T productAt(T x, T y) {
  return x == T(0) || y == T(0) ? T(0) : x * y;
}

template <typename T>
Interval product(const Interval& x, const Interval& y) {
  if (const auto nothing = undefinedOf(x, y)) {
    return *nothing;
  }
  const bool nan =
      x.nan || y.nan || (x.holds(0) && !y.isBounded()) || (y.holds(0) && !x.isBounded());
  const std::array<T, 4> corners{productAt(static_cast<T>(x.lo), static_cast<T>(y.lo)),
                                 productAt(static_cast<T>(x.lo), static_cast<T>(y.hi)),
                                 productAt(static_cast<T>(x.hi), static_cast<T>(y.lo)),
                                 productAt(static_cast<T>(x.hi), static_cast<T>(y.hi))};
  const auto [lo, hi] = std::minmax_element(corners.begin(), corners.end());
  return made<T>(*lo, *hi, nan);
}

template <typename T>
Interval square(const Interval& x) {
  if (!x.hasNumber()) {
    return x;
  }
  const T lo = static_cast<T>(x.lo) * static_cast<T>(x.lo);
  const T hi = static_cast<T>(x.hi) * static_cast<T>(x.hi);
  return made<T>(x.holds(0) ? T(0) : std::min(lo, hi), std::max(lo, hi), x.nan);
}

template <typename T>
Interval quotient(const Interval& x, const Interval& y, int ulps) {
  if (const auto nothing = undefinedOf(x, y)) {
    return *nothing;
  }
  const bool nan = x.nan || y.nan || (!x.isBounded() && !y.isBounded());
  if (y.holds(0)) {
    // the sign of zero is not known
    return {.lo = -Inf, .hi = Inf, .nan = nan || x.holds(0)};
  }
  T lo = std::numeric_limits<T>::infinity();
  T hi = -std::numeric_limits<T>::infinity();
  for (const double a : {x.lo, x.hi}) {
    for (const double b : {y.lo, y.hi}) {
      if (std::isinf(a) && std::isinf(b)) {
        // the numbers before the two infinities give any quotient of that sign
        const bool positive = (a > 0) == (b > 0);
        lo = std::min(lo, positive ? T(0) : -std::numeric_limits<T>::infinity());
        hi = std::max(hi, positive ? std::numeric_limits<T>::infinity() : T(0));
        continue;
      }
      const T q = static_cast<T>(a) / static_cast<T>(b);
      lo = std::min(lo, q);
      hi = std::max(hi, q);
    }
  }
  return made<T>(lowered(lo, ulps), raised(hi, ulps), nan);
}

/// The values of a function that increases where it is defined, from `from` to `to`, off by `ulps`;
/// they are no less than `least` and no greater than `greatest` in any library, or a kernel keeps
/// them there (pwText() in Codegen.cpp).
template <typename T>
Interval increasing(Fn fn,
                    const Interval& x,
                    int ulps,
                    double from = -Inf,
                    double to = Inf,
                    double least = -Inf,
                    double greatest = Inf) {
  if (!x.hasNumber()) {
    return x;
  }
  const bool nan = x.nan || x.lo < from || x.hi > to;
  const double lo = std::max(x.lo, from);
  const double hi = std::min(x.hi, to);
  if (!(lo <= hi)) {
    return Interval::undefined();
  }
  const auto at = [&](double value) {
    const T argument = static_cast<T>(value);
    return applyPw<T>(fn, &argument);
  };
  return made<T>(std::max(lowered(at(lo), ulps), static_cast<T>(least)),
                 std::min(raised(at(hi), ulps), static_cast<T>(greatest)),
                 nan);
}

Interval magnitude(const Interval& x) {
  if (!x.hasNumber()) {
    return x;
  }
  const double lo = std::abs(x.lo);
  const double hi = std::abs(x.hi);
  return {.lo = x.holds(0) ? 0.0 : std::min(lo, hi), .hi = std::max(lo, hi), .nan = x.nan};
}

/// Beyond this, sine and cosine are not followed from period to period.
constexpr double FarthestWave = 1e8;

/// Whether a point `at` + k `period` lies between the ends of `x`, or may.
bool passes(const Interval& x, double at, double period) {
  // far more than the rounding of the multiples of pi up to FarthestWave
  constexpr double Slack = 1e-6;
  return std::floor((x.hi + Slack - at) / period) > std::floor((x.lo - Slack - at) / period);
}

/// Sine or cosine, the greatest at `peak` + 2 k pi.
template <typename T>
Interval wave(Fn fn, const Interval& x, double peak, int ulps) {
  if (!x.hasNumber()) {
    return x;
  }
  const bool nan = x.nan || !x.isBounded();
  if (!x.isBounded() || x.hi - x.lo >= 2 * Pi ||
      std::max(std::abs(x.lo), std::abs(x.hi)) > FarthestWave) {
    return {.lo = -1.0, .hi = 1.0, .nan = nan};
  }
  const T from = static_cast<T>(x.lo);
  const T to = static_cast<T>(x.hi);
  const T first = applyPw<T>(fn, &from);
  const T last = applyPw<T>(fn, &to);
  const T lo =
      passes(x, peak + Pi, 2 * Pi) ? T(-1) : std::max(lowered(std::min(first, last), ulps), T(-1));
  const T hi = passes(x, peak, 2 * Pi) ? T(1) : std::min(raised(std::max(first, last), ulps), T(1));
  return made<T>(lo, hi, nan);
}

template <typename T>
Interval tangent(const Interval& x, int ulps) {
  if (!x.hasNumber()) {
    return x;
  }
  if (!x.isBounded() || x.hi - x.lo >= Pi ||
      std::max(std::abs(x.lo), std::abs(x.hi)) > FarthestWave || passes(x, Pi / 2, Pi)) {
    return {.lo = -Inf, .hi = Inf, .nan = x.nan || !x.isBounded()};
  }
  return increasing<T>(Fn::Tan, x, ulps);
}

/// The power of a base that is not negative: it is monotone in the base and in the exponent, so
/// its extremes lie at the corners.
template <typename T>
Interval powerOfPositive(const Interval& x, const Interval& y, int ulps) {
  T lo = std::numeric_limits<T>::infinity();
  T hi = 0;
  for (const double a : {x.lo, x.hi}) {
    for (const double b : {y.lo, y.hi}) {
      const std::array<T, 2> args{std::abs(static_cast<T>(a)), static_cast<T>(b)};
      const T p = applyPw<T>(Fn::Pow, args.data());
      lo = std::min(lo, p);
      hi = std::max(hi, p);
    }
  }
  return made<T>(lowered(lo, ulps), raised(hi, ulps), false);
}

template <typename T>
Interval power(const Interval& x, const Interval& y, int ulps) {
  if (x.isNone() || y.isNone()) {
    return Interval::none();
  }
  Interval result = Interval::none();
  if (x.hasNumber() && y.hasNumber()) {
    const bool whole = y.isPoint() && std::isfinite(y.lo) && std::floor(y.lo) == y.lo;
    const bool even = whole && std::fmod(y.lo, 2.0) == 0;
    if (x.hi >= 0) {
      result = powerOfPositive<T>(Interval::number(std::max(x.lo, 0.0), x.hi), y, ulps);
    }
    if (x.lo < 0) {
      // of a whole number the power of the magnitude, with the sign or without; of any other NaN
      const Interval size =
          powerOfPositive<T>(Interval::number(std::max(-x.hi, 0.0), -x.lo), y, ulps);
      if (even) {
        result = hull(result, size);
      } else if (whole) {
        result = hull(result, negated(size));
      } else if (y.isPoint() && std::isfinite(y.lo)) {
        const Interval ofInfinite = Interval::of(y.lo > 0 ? Inf : 0.0);
        result = hull(result, x.lo == -Inf ? ofInfinite : Interval::none());
        result.nan = true;
      } else {
        result = hull(result, Interval{.lo = -size.hi, .hi = size.hi, .nan = true});
      }
    }
    if (y.lo < 0 && x.holds(0) && !even && (whole || !y.isPoint())) {
      // an odd power of a negative zero, whose sign is not known
      result = hull(result, Interval::number(-Inf, Inf));
    }
  }
  // of a NaN, the power is 1 where the exponent is 0, and of the base 1 with any exponent
  if ((x.nan && y.holds(0)) || (y.nan && x.holds(1))) {
    result = hull(result, made<T>(lowered(T(1), ulps), raised(T(1), ulps), true));
  }
  result.nan = result.nan || x.nan || y.nan;
  return result;
}

template <typename T>
Interval angle(const Interval& y, const Interval& x, int ulps) {
  if (const auto nothing = undefinedOf(x, y)) {
    return *nothing;
  }
  const bool nan = x.nan || y.nan;
  if (y.holds(0) && x.lo <= 0) {
    // around the origin, or across the half line where it jumps by a full turn
    const T most = raised(static_cast<T>(Pi), ulps);
    return made<T>(-most, most, nan);
  }
  T lo = std::numeric_limits<T>::infinity();
  T hi = -std::numeric_limits<T>::infinity();
  for (const double a : {y.lo, y.hi}) {
    for (const double b : {x.lo, x.hi}) {
      const std::array<T, 2> args{static_cast<T>(a), static_cast<T>(b)};
      const T at = applyPw<T>(Fn::Atan2, args.data());
      lo = std::min(lo, at);
      hi = std::max(hi, at);
    }
  }
  return made<T>(lowered(lo, ulps), raised(hi, ulps), nan);
}

/// The smaller or the greater of two values; a NaN gives the other.
Interval extreme(const Interval& x, const Interval& y, bool least) {
  if (x.isNone() || y.isNone()) {
    return Interval::none();
  }
  Interval result = Interval::none();
  if (x.hasNumber() && y.hasNumber()) {
    result = least ? Interval::number(std::min(x.lo, y.lo), std::min(x.hi, y.hi))
                   : Interval::number(std::max(x.lo, y.lo), std::max(x.hi, y.hi));
  }
  if (x.nan) {
    result = hull(result, Interval{.lo = y.lo, .hi = y.hi, .nan = false});
  }
  if (y.nan) {
    result = hull(result, Interval{.lo = x.lo, .hi = x.hi, .nan = false});
  }
  result.nan = x.nan && y.nan;
  return result;
}

/// The remainder with the sign of the divisor, from zero to it.
Interval remainder(const Interval& x, const Interval& y) {
  if (const auto nothing = undefinedOf(x, y)) {
    return *nothing;
  }
  if (y.hi < 0) {
    return negated(remainder(negated(x), negated(y)));
  }
  const bool nan = x.nan || y.nan || !x.isBounded();
  if (y.lo <= 0) {
    return {.lo = std::min(y.lo, 0.0), .hi = std::max(y.hi, 0.0), .nan = true};
  }
  if (x.lo >= 0) {
    return x.hi < y.lo ? Interval{.lo = x.lo, .hi = x.hi, .nan = nan}
                       : Interval{.lo = 0.0, .hi = std::min(x.hi, y.hi), .nan = nan};
  }
  return {.lo = 0.0, .hi = y.hi, .nan = nan};
}

/// 0, 1 or either.
Interval truthValueOf(bool canHold, bool canFail) {
  return Interval{.lo = canFail ? 0.0 : 1.0, .hi = canHold ? 1.0 : 0.0, .nan = false};
}

Interval comparison(Fn fn, const Interval& x, const Interval& y) {
  if (x.isNone() || y.isNone()) {
    return Interval::none();
  }
  const bool nan = x.nan || y.nan;
  if (!x.hasNumber() || !y.hasNumber()) {
    return Interval::of(0.0);
  }
  switch (fn) {
  case Fn::Lt:
    return truthValueOf(x.lo < y.hi, nan || x.hi >= y.lo);
  case Fn::Le:
    return truthValueOf(x.lo <= y.hi, nan || x.hi > y.lo);
  default:
    return truthValueOf(x.lo <= y.hi && y.lo <= x.hi,
                        nan || !(x.lo == x.hi && y.lo == y.hi && x.lo == y.lo));
  }
}

Interval signOf(const Interval& x) {
  if (x.isNone()) {
    return x;
  }
  Interval result = Interval::none();
  if (x.hasNumber() && x.lo < 0) {
    result = hull(result, Interval::of(-1.0));
  }
  if (x.nan || x.holds(0)) {
    result = hull(result, Interval::of(0.0));
  }
  if (x.hasNumber() && x.hi > 0) {
    result = hull(result, Interval::of(1.0));
  }
  return result;
}

template <typename T>
Interval applyTyped(Fn fn, const Interval* args, const Arithmetic& arithmetic) {
  const Interval& x = args[0];
  const int ulps = arithmetic.ulpsOf(fn, sizeof(T) == 4 ? ComputeType::F32 : ComputeType::F64);
  const int quotientUlps = std::is_same_v<T, float> ? arithmetic.quotientUlps : 0;
  switch (fn) {
  case Fn::Neg:
    return negated(x);
  case Fn::Abs:
    return magnitude(x);
  case Fn::Sign:
    return signOf(x);
  case Fn::Floor:
  case Fn::Ceil:
  case Fn::Round:
    return increasing<T>(fn, x, 0);
  case Fn::Sqrt:
    return increasing<T>(fn, x, quotientUlps, 0.0, Inf, 0.0);
  case Fn::Rcp:
    return quotient<T>(Interval::of(1.0), x, quotientUlps);
  case Fn::Exp:
    return increasing<T>(fn, x, ulps, -Inf, Inf, 0.0);
  case Fn::Log:
  case Fn::Log2:
  case Fn::Log10:
    return increasing<T>(fn, x, ulps, 0.0);
  case Fn::Sin:
    return wave<T>(fn, x, Pi / 2, ulps);
  case Fn::Cos:
    return wave<T>(fn, x, 0.0, ulps);
  case Fn::Tan:
    return tangent<T>(x, ulps);
  case Fn::Asin:
    return increasing<T>(fn, x, ulps, -1.0, 1.0);
  case Fn::Acos: {
    // decreasing: pi less the increasing one of the negated argument
    const bool nan = x.nan || x.lo < -1 || x.hi > 1;
    const Interval inside{.lo = std::max(x.lo, -1.0), .hi = std::min(x.hi, 1.0), .nan = false};
    if (x.isNone() || !inside.hasNumber()) {
      return x.isNone() ? x : Interval::undefined();
    }
    const T from = static_cast<T>(inside.hi);
    const T to = static_cast<T>(inside.lo);
    return made<T>(lowered(applyPw<T>(fn, &from), ulps), raised(applyPw<T>(fn, &to), ulps), nan);
  }
  case Fn::Atan:
  case Fn::Sinh:
  case Fn::Asinh:
    return increasing<T>(fn, x, ulps);
  case Fn::Cosh:
    return increasing<T>(fn, magnitude(x), ulps, -Inf, Inf, 1.0);
  case Fn::Tanh:
  case Fn::Erf:
    return increasing<T>(fn, x, ulps, -Inf, Inf, -1.0, 1.0);
  case Fn::Acosh:
    return increasing<T>(fn, x, ulps, 1.0, Inf, 0.0);
  case Fn::Atanh:
    return increasing<T>(fn, x, ulps, -1.0, 1.0);
  case Fn::Add:
    return sum<T>(x, args[1]);
  case Fn::Sub:
    return sum<T>(x, negated(args[1]));
  case Fn::Mul:
    return product<T>(x, args[1]);
  case Fn::Div:
    return quotient<T>(x, args[1], quotientUlps);
  case Fn::Pow:
    // with the exponent 2, the product (SEISSOL_EXPR_PW_LIST in Interp.h)
    return args[1].isPoint() && args[1].lo == 2.0 ? square<T>(x) : power<T>(x, args[1], ulps);
  case Fn::Min:
  case Fn::Max:
    return extreme(x, args[1], fn == Fn::Min);
  case Fn::Atan2:
    return angle<T>(x, args[1], ulps);
  case Fn::Mod:
    return remainder(x, args[1]);
  case Fn::Lt:
  case Fn::Le:
  case Fn::Eq:
    return comparison(fn, x, args[1]);
  case Fn::And:
  case Fn::Or: {
    if (x.isNone() || args[1].isNone()) {
      return Interval::none();
    }
    const auto first = truthOf(x);
    const auto second = truthOf(args[1]);
    const bool decides = fn == Fn::Or;
    if (first == decides || second == decides) {
      return Interval::of(decides ? 1.0 : 0.0);
    }
    return first.has_value() && second.has_value() ? Interval::of(decides ? 0.0 : 1.0)
                                                   : Interval::truthValue();
  }
  case Fn::Select: {
    if (x.isNone()) {
      return x;
    }
    const auto taken = truthOf(x);
    return taken.has_value() ? args[*taken ? 1 : 2] : hull(args[1], args[2]);
  }
  case Fn::Fma:
    return contracted(x,
                      args[1],
                      false,
                      false,
                      args[2],
                      std::is_same_v<T, float> ? ComputeType::F32 : ComputeType::F64);
  }
  return Interval::any();
}

template <typename T>
Interval applyToSameTyped(Fn fn, const Interval& x, const Arithmetic& arithmetic) {
  if (x.isNone()) {
    return x;
  }
  const int quotientUlps = std::is_same_v<T, float> ? arithmetic.quotientUlps : 0;
  switch (fn) {
  case Fn::Mul:
    return square<T>(x);
  case Fn::Sub:
    return x.hasNumber() ? Interval{.lo = 0.0, .hi = 0.0, .nan = x.nan || !x.isBounded()} : x;
  case Fn::Div:
    if (x.hasNumber()) {
      return made<T>(lowered(T(1), quotientUlps),
                     raised(T(1), quotientUlps),
                     x.nan || !x.isBounded() || x.holds(0));
    }
    return x;
  case Fn::Lt:
    return Interval::of(0.0);
  case Fn::Le:
  case Fn::Eq:
    return truthValueOf(x.hasNumber(), x.nan);
  case Fn::Min:
  case Fn::Max:
    return x;
  default: {
    const std::array<Interval, 3> args{x, x, x};
    return applyTyped<T>(fn, args.data(), arithmetic);
  }
  }
}

template <typename T>
Interval contractedTyped(
    const Interval& x, const Interval& y, bool negative, bool square, const Interval& z) {
  const Interval plain = square ? expr::square<T>(x) : product<T>(x, y);
  const Interval rounded = sum<T>(negative ? negated(plain) : plain, z);
  if (!rounded.hasNumber()) {
    return rounded;
  }
  // the exact product is extreme at a corner, and so is its sum with an end of z, rounded once
  T lo = std::numeric_limits<T>::infinity();
  T hi = -std::numeric_limits<T>::infinity();
  const auto corner = [&](double a, double b) {
    const T factor = static_cast<T>(negative ? -a : a);
    const T other = static_cast<T>(b);
    const auto at = [&](double end) {
      const bool finite = std::isfinite(factor) && std::isfinite(other);
      return finite ? std::fma(factor, other, static_cast<T>(end))
                    : productAt(factor, other) + static_cast<T>(end);
    };
    const T low = at(z.lo);
    const T high = at(z.hi);
    lo = std::isnan(low) ? -std::numeric_limits<T>::infinity() : std::min(lo, low);
    hi = std::isnan(high) ? std::numeric_limits<T>::infinity() : std::max(hi, high);
  };
  if (square) {
    corner(x.lo, x.lo);
    corner(x.hi, x.hi);
    if (x.holds(0)) {
      corner(0.0, 0.0);
    }
  } else {
    for (const double a : {x.lo, x.hi}) {
      for (const double b : {y.lo, y.hi}) {
        corner(a, b);
      }
    }
  }
  return made<T>(lo, hi, rounded.nan);
}

/// `value` in binary32, beyond its range an infinity.
float narrowed(double value) {
  // half a unit in the last place above the largest number is rounded to the infinity
  constexpr double Overflow = 0x1.ffffffp127;
  constexpr auto Largest = std::numeric_limits<float>::max();
  if (std::abs(value) > static_cast<double>(Largest)) {
    const float size =
        std::abs(value) >= Overflow ? std::numeric_limits<float>::infinity() : Largest;
    return std::copysign(size, static_cast<float>(value > 0 ? 1 : -1));
  }
  return static_cast<float>(value);
}

/// For a message: the smallest numbers of a type, where an interval ends next to a zero that it
/// does not hold, are zeros there.
std::string numberText(double value) {
  if (std::abs(value) < std::numeric_limits<float>::min()) {
    return "0";
  }
  std::array<char, 40> buffer{};
  std::snprintf(buffer.data(), buffer.size(), "%.6g", value);
  return buffer.data();
}

[[noreturn]] void noNumbers() {
  throw std::invalid_argument("expr: an interval of a type that is no floating-point type");
}

} // namespace

Interval Interval::of(double value) {
  return std::isnan(value) ? undefined() : number(value, value);
}

std::string Interval::text() const {
  if (!hasNumber()) {
    return nan ? "NaN" : "none";
  }
  std::string text = numberText(lo);
  const std::string end = numberText(hi);
  if (lo != hi) {
    text += " to " + end;
  }
  return nan ? text + ", or NaN" : text;
}

Interval hull(const Interval& a, const Interval& b) {
  const bool nan = a.nan || b.nan;
  if (!a.hasNumber()) {
    return {.lo = b.lo, .hi = b.hi, .nan = nan};
  }
  if (!b.hasNumber()) {
    return {.lo = a.lo, .hi = a.hi, .nan = nan};
  }
  return {.lo = std::min(a.lo, b.lo), .hi = std::max(a.hi, b.hi), .nan = nan};
}

Interval meet(const Interval& a, const Interval& b) {
  const Interval both{
      .lo = std::max(a.lo, b.lo), .hi = std::min(a.hi, b.hi), .nan = a.nan && b.nan};
  if (both.hasNumber()) {
    return both;
  }
  return both.nan ? Interval::undefined() : Interval::none();
}

std::optional<bool> truthOf(const Interval& condition) {
  if (condition.isNone()) {
    return std::nullopt;
  }
  if (!condition.holds(0)) {
    return true;
  }
  if (condition.lo == 0 && condition.hi == 0 && !condition.nan) {
    return false;
  }
  return std::nullopt;
}

Interval apply(Fn fn, const Interval* args, ComputeType type, const Arithmetic& arithmetic) {
  switch (type) {
  case ComputeType::F32:
    return applyTyped<float>(fn, args, arithmetic);
  case ComputeType::F64:
    return applyTyped<double>(fn, args, arithmetic);
  default:
    noNumbers();
  }
}

Interval applyToSame(Fn fn, const Interval& x, ComputeType type, const Arithmetic& arithmetic) {
  switch (type) {
  case ComputeType::F32:
    return applyToSameTyped<float>(fn, x, arithmetic);
  case ComputeType::F64:
    return applyToSameTyped<double>(fn, x, arithmetic);
  default:
    noNumbers();
  }
}

Interval contracted(const Interval& x,
                    const Interval& y,
                    bool negative,
                    bool square,
                    const Interval& z,
                    ComputeType type) {
  switch (type) {
  case ComputeType::F32:
    return contractedTyped<float>(x, y, negative, square, z);
  case ComputeType::F64:
    return contractedTyped<double>(x, y, negative, square, z);
  default:
    noNumbers();
  }
}

Interval convert(const Interval& x, ComputeType type) {
  if (!x.hasNumber()) {
    return x;
  }
  switch (type) {
  case ComputeType::F32:
    return made<float>(narrowed(x.lo), narrowed(x.hi), x.nan);
  case ComputeType::F64:
    return made<double>(x.lo, x.hi, x.nan);
  default:
    noNumbers();
  }
}

double before(double x, ComputeType type) {
  return type == ComputeType::F32 ? static_cast<double>(below(static_cast<float>(x))) : below(x);
}

double after(double x, ComputeType type) {
  return type == ComputeType::F32 ? static_cast<double>(above(static_cast<float>(x))) : above(x);
}

Interval unrounded(const Interval& x, ComputeType type, int ulps) {
  if (!x.hasNumber()) {
    return x;
  }
  Interval exact = x;
  for (int step = 0; step <= ulps; ++step) {
    exact.lo = before(exact.lo, type);
    exact.hi = after(exact.hi, type);
  }
  if (x.holds(0)) {
    const double least = type == ComputeType::F32
                             ? static_cast<double>(std::numeric_limits<float>::min())
                             : std::numeric_limits<double>::min();
    exact.lo = std::min(exact.lo, -least);
    exact.hi = std::max(exact.hi, least);
  }
  return exact;
}

Interval outward(const Interval& x) {
  return x.hasNumber() ? Interval{.lo = below(x.lo), .hi = above(x.hi), .nan = x.nan} : x;
}

Interval fitted(const Interval& x, ComputeType type) {
  if (!x.hasNumber() || type != ComputeType::F32) {
    return x;
  }
  float lo = narrowed(x.lo);
  float hi = narrowed(x.hi);
  if (static_cast<double>(lo) < x.lo) {
    lo = above(lo);
  }
  if (static_cast<double>(hi) > x.hi) {
    hi = below(hi);
  }
  const Interval numbers{
      .lo = static_cast<double>(lo), .hi = static_cast<double>(hi), .nan = x.nan};
  if (numbers.hasNumber()) {
    return numbers;
  }
  return x.nan ? Interval::undefined() : Interval::none();
}

} // namespace seissol::expr
