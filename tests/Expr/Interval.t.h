// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The intervals of the values of an operation (Expr/Interval.h): whatever a backend computes for
// operands in the intervals of the arguments lies in the interval of the result, and that is no
// wider than it has to be where a proof needs it.

#include <doctest.h>

#include "Expr/Interp.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/SubnormalNumbers.h"
#include "Machine.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr::test::interval {

constexpr double Inf = std::numeric_limits<double>::infinity();
constexpr double Nan = std::numeric_limits<double>::quiet_NaN();

/// Every operation of a program.
inline std::vector<Fn> operations() {
  std::vector<Fn> all;
  for (int f = 0; f <= static_cast<int>(Fn::Fma); ++f) {
    all.push_back(static_cast<Fn>(f));
  }
  return all;
}

/// Intervals of numbers of the type T and values in them, at the places where operations change:
/// around zero and one, at the ends of the type, at the infinities, narrow and wide.
template <typename T>
class Draws {
  public:
  explicit Draws(std::uint64_t seed) : random_(seed) {}

  T number() {
    using Limits = std::numeric_limits<T>;
    static const std::array<T, 24> Special{T(0),
                                           -T(0),
                                           T(1),
                                           T(-1),
                                           T(0.5),
                                           T(2),
                                           T(-2),
                                           T(3),
                                           T(-0.5),
                                           T(1.5707963267948966),
                                           T(std::numbers::pi),
                                           T(-std::numbers::pi),
                                           T(100),
                                           Limits::infinity(),
                                           -Limits::infinity(),
                                           Limits::max(),
                                           -Limits::max(),
                                           Limits::min(),
                                           -Limits::min(),
                                           Limits::denorm_min(),
                                           -Limits::denorm_min(),
                                           std::nextafter(T(1), T(2)),
                                           std::nextafter(T(1), T(0)),
                                           T(-1000)};
    switch (random_() % 4) {
    case 0:
      return Special[random_() % Special.size()];
    case 1:
      return static_cast<T>(uniform_(random_) * 10);
    case 2:
      return static_cast<T>(static_cast<int>(random_() % 21) - 10);
    default: {
      const double size = std::pow(10.0, uniform_(random_) * (sizeof(T) == 4 ? 30 : 200));
      return static_cast<T>(random_() % 2 == 0 ? size : -size);
    }
    }
  }

  Interval interval() {
    if (random_() % 32 == 0) {
      return Interval::undefined();
    }
    T a = number();
    T b = number();
    switch (random_() % 4) {
    case 0:
      b = a;
      break;
    case 1:
      // a narrow one
      b = static_cast<T>(a + std::abs(a) * T(1e-3));
      break;
    default:
      break;
    }
    return {.lo = static_cast<double>(std::min(a, b)),
            .hi = static_cast<double>(std::max(a, b)),
            .nan = random_() % 8 == 0};
  }

  /// A value in `x`: an end, a number of number() that lies in it, one between the ends, or a NaN.
  T in(const Interval& x) {
    if (!x.hasNumber() || (x.nan && random_() % 4 == 0)) {
      return std::numeric_limits<T>::quiet_NaN();
    }
    switch (random_() % 4) {
    case 0:
      return static_cast<T>(x.lo);
    case 1:
      return static_cast<T>(x.hi);
    case 2:
      for (int tries = 0; tries < 8; ++tries) {
        const T candidate = number();
        if (x.holds(static_cast<double>(candidate))) {
          return candidate;
        }
      }
      return static_cast<T>(x.lo);
    default: {
      const double lo = std::max(x.lo, -1e3 * std::abs(std::min(x.hi, 1.0)) - 1e3);
      const double hi = std::min(x.hi, 1e3 * std::abs(lo) + 1e3);
      const T between = static_cast<T>(lo + (hi - lo) * 0.5 * (1 + uniform_(random_)));
      return x.holds(static_cast<double>(between)) ? between : static_cast<T>(x.lo);
    }
    }
  }

  std::uint64_t next() { return random_(); }

  private:
  std::mt19937_64 random_;
  std::uniform_real_distribution<double> uniform_{-1.0, 1.0};
};

/// What is wrong with the intervals of `fn` in the type T, or nothing.
template <typename T>
std::string wrongInterval(Fn fn, std::uint64_t seed, int rounds) {
  constexpr ComputeType Type = sizeof(T) == 4 ? ComputeType::F32 : ComputeType::F64;
  const int count = arity(fn);
  Draws<T> draws(seed ^ (static_cast<std::uint64_t>(fn) << 32U));
  Arithmetic arithmetic;
  arithmetic.openCl = seed % 2 == 0;
  arithmetic.quotientUlps = sizeof(T) == 4 ? 3 : 0;
  for (int round = 0; round < rounds; ++round) {
    std::array<Interval, 3> args{};
    for (int k = 0; k < count; ++k) {
      args[static_cast<std::size_t>(k)] = draws.interval();
    }
    const bool same = count == 2 && round % 8 == 0;
    if (same) {
      args[1] = args[0];
    }
    const Interval result = same ? applyToSame(fn, args[0], Type, arithmetic)
                                 : apply(fn, args.data(), Type, arithmetic);
    for (int sample = 0; sample < 16; ++sample) {
      std::array<T, 3> values{};
      for (int k = 0; k < count; ++k) {
        values[static_cast<std::size_t>(k)] = draws.in(args[static_cast<std::size_t>(k)]);
      }
      if (same) {
        values[1] = values[0];
      }
      // a backend that flushes what is no normal number takes zero for it, too
      const bool flushes = sample % 4 == 3;
      if (flushes && std::any_of(values.begin(), values.end(), [](T value) {
            return value != 0 && flushed(value) == 0;
          })) {
        // where a condition left only such numbers, there is no zero among them
        bool zeros = true;
        for (std::size_t k = 0; std::cmp_less(k, count); ++k) {
          values[k] = flushed(values[k]);
          zeros = zeros && (std::isnan(values[k]) ? args[k].nan : args[k].holds(values[k]));
        }
        if (!zeros) {
          continue;
        }
      }
      T value = applyPw<T>(fn, values.data());
      const bool product = fn == Fn::Pow && values[1] == T(2);
      const int ulps = isElementary(fn) && !product ? arithmetic.ulpsOf(fn, Type)
                       : fn == Fn::Div || fn == Fn::Rcp || fn == Fn::Sqrt ? arithmetic.quotientUlps
                                                                          : 0;
      if (ulps > 0) {
        value = moved(fn, value, static_cast<int>(draws.next() % (2 * ulps + 1)) - ulps);
      }
      if (flushes) {
        value = flushed(value);
      }
      if (!result.holds(static_cast<double>(value))) {
        std::string text = std::string(name(fn)) + (same ? " of the same" : "") + " of ";
        for (std::size_t k = 0; std::cmp_less(k, count); ++k) {
          text += std::to_string(values[k]) + " in [" + args[k].text() + "], ";
        }
        return text + "is " + std::to_string(value) + ", not in [" + result.text() + "]";
      }
    }
  }
  return {};
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The interval of an operation holds what a backend may compute") {
  for (const Fn fn : operations()) {
    CAPTURE(name(fn));
    CHECK(wrongInterval<double>(fn, 1, 20000) == "");
    // with a maths library that OpenCL C allows, and with another one
    CHECK(wrongInterval<float>(fn, 2, 20000) == "");
    CHECK(wrongInterval<float>(fn, 3, 20000) == "");
  }
}

template <typename T>
std::string wrongContraction(std::uint64_t seed, int rounds) {
  constexpr ComputeType Type = sizeof(T) == 4 ? ComputeType::F32 : ComputeType::F64;
  Draws<T> draws(seed);
  for (int round = 0; round < rounds; ++round) {
    const Interval x = draws.interval();
    const bool square = round % 3 == 0;
    const Interval y = square ? x : draws.interval();
    const Interval z = draws.interval();
    const bool negative = round % 2 == 0;
    const Interval result = contracted(x, y, negative, square, z, Type);
    for (int sample = 0; sample < 16; ++sample) {
      const T a = draws.in(x);
      const T b = square ? a : draws.in(y);
      const T c = draws.in(z);
      const T value = std::fma(negative ? -a : a, b, c);
      if (!result.holds(static_cast<double>(value))) {
        return std::to_string(a) + " * " + std::to_string(b) + " + " + std::to_string(c) + " = " +
               std::to_string(value) + ", not in [" + result.text() + "]";
      }
    }
  }
  return {};
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The interval of a product contracted into a sum holds the values rounded once") {
  CHECK(wrongContraction<double>(3, 100000) == "");
  CHECK(wrongContraction<float>(4, 100000) == "");
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The interval of a conversion to binary32 holds the rounded values") {
  Draws<double> draws(5);
  std::string wrong;
  for (int round = 0; round < 100000 && wrong.empty(); ++round) {
    const Interval x = draws.interval();
    const Interval result = convert(x, ComputeType::F32);
    for (int sample = 0; sample < 8; ++sample) {
      const double value = draws.in(x);
      if (std::abs(value) > std::numeric_limits<float>::max() && !std::isinf(value)) {
        continue; // beyond the range of the type, for which C++ defines no conversion
      }
      if (!result.holds(static_cast<double>(static_cast<float>(value)))) {
        wrong = std::to_string(value) + ", not in [" + result.text() + "]";
      }
    }
  }
  CHECK(wrong == "");
  CHECK(convert(Interval::number(1e300, Inf), ComputeType::F32) == Interval::number(Inf, Inf));
  CHECK(convert(Interval::of(0x1.fffffefp127), ComputeType::F32) ==
        Interval::of(std::numeric_limits<float>::max()));
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The values an operation may have rounded lie in the unrounded interval") {
  // every number that rounds, or is flushed, into the interval
  Draws<float> draws(6);
  for (int round = 0; round < 20000; ++round) {
    const Interval x = draws.interval();
    const Interval exact = unrounded(x, ComputeType::F32);
    for (int sample = 0; sample < 8; ++sample) {
      const auto value = static_cast<double>(draws.in(x));
      if (std::isnan(value) || std::isinf(value)) {
        continue;
      }
      const auto single = static_cast<float>(value);
      const double up = std::nextafter(single, std::numeric_limits<float>::infinity());
      const double down = std::nextafter(single, -std::numeric_limits<float>::infinity());
      const double half = std::isinf(up) || std::isinf(down) ? value : 0.5 * value + 0.5 * up;
      REQUIRE(exact.holds(half));
      if (value == 0) {
        REQUIRE(exact.holds(0.999 * std::numeric_limits<float>::min()));
      }
    }
  }
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The numbers of a type in an interval, and the numbers around it") {
  constexpr double Third = 1.0 / 3.0;
  const auto below = static_cast<double>(std::nextafter(static_cast<float>(Third), 0.0F));
  const auto above = static_cast<double>(static_cast<float>(Third));
  REQUIRE(below < Third);
  REQUIRE(Third < above);
  CHECK(fitted(Interval::number(-Third, Third), ComputeType::F32) ==
        Interval::number(-below, below));
  CHECK(fitted(Interval::number(Third, 1.0), ComputeType::F32) == Interval::number(above, 1.0));
  CHECK(fitted(Interval::number(Third, 1.0), ComputeType::F64) == Interval::number(Third, 1.0));
  // no number of the type between them, and none but an infinity beyond the largest
  CHECK(fitted(Interval::of(Third), ComputeType::F32).isNone());
  CHECK(fitted(Interval{Third, Third, true}, ComputeType::F32) == Interval::undefined());
  CHECK(fitted(Interval::number(1e300, Inf), ComputeType::F32) == Interval::of(Inf));
  CHECK(fitted(Interval::number(0.0, 1e300), ComputeType::F32) ==
        Interval::number(0.0, std::numeric_limits<float>::max()));

  const Interval wide = outward(Interval::number(1.0, 2.0));
  CHECK(wide == Interval::number(std::nextafter(1.0, 0.0), std::nextafter(2.0, 3.0)));
  const Interval further = unrounded(Interval::number(1.0, 2.0), ComputeType::F64, 1);
  CHECK(further.lo < wide.lo);
  CHECK(further.hi > wide.hi);
}

/// The interval of `fn` in binary64.
inline Interval of(Fn fn, const Interval& x, const Interval& y = Interval::any()) {
  const std::array<Interval, 3> args{x, y, Interval::any()};
  return apply(fn, args.data(), ComputeType::F64, Arithmetic{});
}

TEST_CASE_FIXTURE(SubnormalNumbers, "Intervals are as tight as the arithmetic") {
  const auto unit = Interval::number(-1.0, 1.0);
  const auto one = Interval::of(1.0);

  // what is rounded correctly has no slack, contracted or not
  CHECK(applyToSame(Fn::Mul, unit, ComputeType::F64, {}) == Interval::number(0.0, 1.0));
  CHECK(contracted(unit, unit, true, true, one, ComputeType::F64) == Interval::number(0.0, 1.0));
  CHECK(of(Fn::Add, Interval::number(0.1, 0.2), Interval::number(0.3, 0.4)) ==
        Interval::number(0.1 + 0.3, 0.2 + 0.4));
  CHECK(of(Fn::Div, Interval::number(1.0, 2.0), Interval::number(3.0, 4.0)) ==
        Interval::number(0.25, 2.0 / 3.0));
  CHECK(of(Fn::Sqrt, Interval::number(0.0, 2.0)) == Interval::number(0.0, std::sqrt(2.0)));
  CHECK(of(Fn::Floor, Interval::number(-0.5, 2.5)) == Interval::number(-1.0, 2.0));

  // a sum of squares is not negative, whatever the numbers, and NaN only of a NaN or an infinity
  const Interval squared = applyToSame(Fn::Mul, Interval::any(), ComputeType::F64, {});
  CHECK(squared == Interval{0.0, Inf, true});
  CHECK(contracted(Interval::any(), Interval::any(), false, true, squared, ComputeType::F64) ==
        Interval{0.0, Inf, true});

  // the errors of a maths library leave the sign, zero and the range of its functions
  CHECK(of(Fn::Sin, Interval::number(0.0, 1.0)).lo == 0.0);
  CHECK(of(Fn::Exp, Interval::number(-Inf, 0.0)).lo == 0.0);
  CHECK(of(Fn::Log, Interval::number(1.0, 2.0)).lo == 0.0);
  CHECK(of(Fn::Cos, unit).hi == 1.0);
  CHECK(of(Fn::Tanh, Interval::number(-Inf, Inf)) == unit);
  const Interval e = of(Fn::Exp, one);
  CHECK(e.lo < std::exp(1.0));
  CHECK(e.hi > std::exp(1.0));
  CHECK(e.hi - e.lo < 1e-14);

  // sine and cosine over a part of a period
  CHECK(of(Fn::Sin, Interval::number(1.0, 2.0)).hi == 1.0);
  CHECK(of(Fn::Sin, Interval::number(1.0, 2.0)).lo == doctest::Approx(std::sin(1.0)));
  CHECK(of(Fn::Cos, Interval::number(3.0, 4.0)).lo == -1.0);
  CHECK(of(Fn::Tan, unit).hi == doctest::Approx(std::tan(1.0)));
  CHECK(of(Fn::Tan, Interval::number(1.0, 2.0)) == Interval::number(-Inf, Inf));

  // a NaN loses against a number in a minimum and a maximum
  CHECK(of(Fn::Max, Interval::of(0.0), Interval::any()) == Interval::number(0.0, Inf));
  CHECK(of(Fn::Min, Interval::of(5.0), Interval::number(7.0, 8.0)) == Interval::of(5.0));

  // the powers of a whole number of a negative base
  CHECK(of(Fn::Pow, Interval::number(-3.0, 2.0), Interval::of(4.0)).lo == 0.0);
  CHECK(of(Fn::Pow, Interval::number(-3.0, 2.0), Interval::of(4.0)).hi == doctest::Approx(81.0));
  CHECK(of(Fn::Pow, Interval::number(-3.0, 2.0), Interval::of(3.0)).lo == doctest::Approx(-27.0));
  CHECK_FALSE(of(Fn::Pow, Interval::number(-3.0, 2.0), Interval::of(3.0)).nan);
  CHECK(of(Fn::Pow, Interval::number(-3.0, 4.0), Interval::of(0.5)).nan);
  CHECK(of(Fn::Pow, Interval::number(-3.0, 4.0), Interval::of(0.5)).lo == 0.0);
  CHECK(of(Fn::Pow, Interval::number(-3.0, 4.0), Interval::of(0.5)).hi == doctest::Approx(2.0));
  // a square is a product, which no maths library computes
  CHECK(of(Fn::Pow, Interval::number(-3.0, 2.0), Interval::of(2.0)) == Interval::number(0.0, 9.0));

  // the remainder has the sign of the divisor
  CHECK(of(Fn::Mod, Interval::number(-10.0, 10.0), Interval::of(3.0)) ==
        Interval::number(0.0, 3.0));
  CHECK(of(Fn::Mod, Interval::number(0.0, 2.0), Interval::of(3.0)) == Interval::number(0.0, 2.0));

  // the angle to the right of the origin does not jump
  CHECK(of(Fn::Atan2, unit, one).hi == doctest::Approx(std::atan(1.0)));
  CHECK(of(Fn::Atan2, unit, unit).hi == doctest::Approx(std::atan2(0.0, -1.0)));

  // what may divide by zero has no bounds, and is undefined only if zero divides zero
  CHECK(of(Fn::Div, one, unit) == Interval::number(-Inf, Inf));
  CHECK(of(Fn::Div, unit, unit) == Interval::any());
  CHECK(applyToSame(Fn::Sub, unit, ComputeType::F64, {}) == Interval::of(0.0));
  CHECK(applyToSame(Fn::Div, Interval::number(1.0, 9.0), ComputeType::F64, {}) == one);
}

TEST_CASE_FIXTURE(SubnormalNumbers, "Conditions on intervals hold, fail or are open") {
  const auto truth = [](const Interval& condition) { return truthOf(condition); };
  const auto low = Interval::number(0.0, 1.0);
  const auto high = Interval::number(1.0, 2.0);
  const Interval highOrNan{.lo = 1.0, .hi = 2.0, .nan = true};
  CHECK(truth(of(Fn::Le, low, high)) == true);
  CHECK(truth(of(Fn::Lt, low, high)) == std::nullopt);
  CHECK(truth(of(Fn::Lt, high, low)) == false);
  CHECK(truth(of(Fn::Lt, high, Interval::of(3.0))) == true);
  // no comparison with a NaN holds
  CHECK(truth(of(Fn::Le, low, highOrNan)) == std::nullopt);
  CHECK(truth(of(Fn::Lt, highOrNan, low)) == false);
  CHECK(truth(of(Fn::Le, Interval::undefined(), low)) == false);
  CHECK(truth(applyToSame(Fn::Eq, low, ComputeType::F64, {})) == true);
  CHECK(truth(applyToSame(Fn::Eq, highOrNan, ComputeType::F64, {})) == std::nullopt);
  CHECK(truth(applyToSame(Fn::Eq, Interval::undefined(), ComputeType::F64, {})) == false);
  // a NaN is true, as every value but zero
  CHECK(truth(Interval::undefined()) == true);
  CHECK(truth(highOrNan) == true);
  CHECK(truth(Interval{0.0, 0.0, true}) == std::nullopt);
  CHECK(truth(of(Fn::And, Interval::truthValue(), Interval::of(0.0))) == false);
  CHECK(truth(of(Fn::Or, Interval::truthValue(), Interval::of(2.0))) == true);
  CHECK(truth(of(Fn::And, high, Interval::undefined())) == true);
}

TEST_CASE_FIXTURE(SubnormalNumbers, "Intervals as text") {
  CHECK(Interval::number(2600.0, 3300.5).text() == "2600 to 3300.5");
  CHECK(Interval::of(2670.0).text() == "2670");
  CHECK(Interval{0.0, Inf, true}.text() == "0 to inf, or NaN");
  CHECK(Interval::undefined().text() == "NaN");
}

} // namespace seissol::expr::test::interval
