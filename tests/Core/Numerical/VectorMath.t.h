// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Numerical/VectorMath.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace vmathtest {

/// the reference is computed in a type with more digits (where there is one, for double)
template <typename T>
using Reference = std::conditional_t<std::is_same_v<T, float>, double, long double>;

/// half a unit for the reference itself where long double is double
template <typename T>
constexpr double tolerance() {
#if defined(__FAST_MATH__) || defined(__NVCOMPILER)
  // there, these are the functions of the compiler (NVHPC: 3.2 for log)
  constexpr double Function = 4.0;
#else
  constexpr double Function = 2.0;
#endif
  constexpr bool Exact =
      std::numeric_limits<Reference<T>>::digits > std::numeric_limits<T>::digits + 8;
  return Exact ? Function : Function + 1.0;
}

/// The error of `value` in units in the last place.
template <typename T>
double error(T value, Reference<T> target) {
  using Wide = Reference<T>;
  const T magnitude = std::abs(static_cast<T>(target));
  const T next = std::nextafter(magnitude, std::numeric_limits<T>::infinity());
  // Next to the smallest numbers, T has this difference only as a subnormal number, and NVHPC turns
  // these into zero.
  const Wide unit = static_cast<Wide>(next) - static_cast<Wide>(magnitude);
  return static_cast<double>(std::abs(static_cast<Wide>(value) - target) / unit);
}

/// The largest error of `function` at `points`.
template <typename T, typename FunctionT, typename ReferenceT>
double largestError(const std::vector<T>& points,
                    const FunctionT& function,
                    const ReferenceT& reference) {
  // as the friction laws call them: in a loop that the compiler may vectorize
  std::vector<T> values(points.size());
#pragma omp simd
  for (std::size_t i = 0; i < points.size(); ++i) {
    values[i] = function(points[i]);
  }
  double largest = 0;
  T worst = 0;
  for (std::size_t i = 0; i < points.size(); ++i) {
    const double current = error<T>(values[i], reference(static_cast<Reference<T>>(points[i])));
    // (true for NaN as well)
    if (!(current <= largest)) {
      largest = current;
      worst = points[i];
    }
  }
  CAPTURE(worst);
  CHECK(largest <= tolerance<T>());
  return largest;
}

/// `count` numbers from `first` to `last`, evenly spaced
template <typename T>
std::vector<T> linear(double first, double last, std::size_t count) {
  std::vector<T> points(count);
  for (std::size_t i = 0; i < count; ++i) {
    points[i] = static_cast<T>(first + (last - first) * static_cast<double>(i) /
                                           static_cast<double>(count - 1));
  }
  return points;
}

/// `sign` times `count` numbers from 10^first to 10^last, evenly spaced in their logarithm
template <typename T>
std::vector<T> logarithmic(double sign, double first, double last, std::size_t count) {
  auto points = linear<T>(first, last, count);
  for (auto& point : points) {
    point = static_cast<T>(sign * std::pow(10.0, static_cast<double>(point)));
  }
  return points;
}

} // namespace vmathtest

TEST_CASE_TEMPLATE("VectorMath accuracy" * doctest::test_suite("numerical"), T, float, double) {
  using namespace vmathtest;
  using Wide = Reference<T>;
  constexpr bool Single = std::is_same_v<T, float>;
  constexpr std::size_t Count = 100'000;

  SUBCASE("exp") {
    const auto function = [](T x) { return vmath::exp(x); };
    const auto reference = [](Wide x) { return std::exp(x); };
    largestError(
        linear<T>(Single ? -86.5 : -707.6, Single ? 88.7 : 709.7, Count), function, reference);
    largestError(linear<T>(-2, 2, Count), function, reference);
  }

  SUBCASE("expm1") {
    const auto function = [](T x) { return vmath::expm1(x); };
    const auto reference = [](Wide x) { return std::expm1(x); };
    largestError(linear<T>(-60, Single ? 88.7 : 709.7, Count), function, reference);
    largestError(linear<T>(-2, 2, Count), function, reference);
    for (const double sign : {-1.0, 1.0}) {
      largestError(logarithmic<T>(sign, Single ? -37 : -300, 1.5, Count), function, reference);
    }
  }

  SUBCASE("log") {
    const auto function = [](T x) { return vmath::log(x); };
    const auto reference = [](Wide x) { return std::log(x); };
    largestError(logarithmic<T>(1, Single ? -37.9 : -307.6, Single ? 38.5 : 308.2, Count),
                 function,
                 reference);
    largestError(linear<T>(0.5, 2.5, Count), function, reference);
    largestError(linear<T>(0.999, 1.001, Count), function, reference);
  }

  SUBCASE("asinh and hypot1") {
    for (const double sign : {-1.0, 1.0}) {
      const auto points =
          logarithmic<T>(sign, Single ? -37 : -300, Single ? 38.5 : 308.2, 2 * Count);
      largestError(
          points, [](T x) { return vmath::asinh(x); }, [](Wide x) { return std::asinh(x); });
      largestError(
          points,
          [](T x) { return vmath::hypot1(x); },
          [](Wide x) { return std::hypot(static_cast<Wide>(1), x); });
      largestError(
          logarithmic<T>(sign, -3, 5, 2 * Count),
          [](T x) { return vmath::asinh(x); },
          [](Wide x) { return std::asinh(x); });
    }
  }

  SUBCASE("hypot") {
    // the other argument stays, or is in proportion
    for (const double sign : {-1.0, 1.0}) {
      const auto points = logarithmic<T>(sign, Single ? -37 : -300, Single ? 37.5 : 307.5, Count);
      largestError(
          points,
          [](T x) { return vmath::hypot(x, T(3)); },
          [](Wide x) { return std::hypot(x, static_cast<Wide>(3)); });
      largestError(
          points,
          [](T x) { return vmath::hypot(T(-3), x); },
          [](Wide x) { return std::hypot(static_cast<Wide>(3), x); });
      largestError(
          points,
          [](T x) { return vmath::hypot(T(4) * x, x); },
          [](Wide x) { return std::hypot(4 * x, x); });
      largestError(
          points, [](T x) { return vmath::hypot(x, x); }, [](Wide x) { return std::hypot(x, x); });
      largestError(
          logarithmic<T>(sign, -2, 2, Count),
          [](T x) { return vmath::hypot(x, T(1)); },
          [](Wide x) { return std::hypot(x, static_cast<Wide>(1)); });
    }
  }
}

TEST_CASE_TEMPLATE("VectorMath exact and special values" * doctest::test_suite("numerical"),
                   T,
                   float,
                   double) {
  CHECK(vmath::exp(T(0)) == T(1));
  CHECK(vmath::expm1(T(0)) == T(0));
  CHECK(vmath::log(T(1)) == T(0));
  CHECK(vmath::asinh(T(0)) == T(0));
  CHECK(vmath::hypot1(T(0)) == T(1));
  CHECK(vmath::hypot(T(0), T(0)) == T(0));
  CHECK(vmath::hypot(T(-7), T(0)) == T(7));
  CHECK(vmath::hypot(T(0), T(7)) == T(7));
  // powers of two have no rounding
  CHECK(vmath::log(T(1024)) == doctest::Approx(10 * std::log(2.0)));

  // out of the range of the result
  CHECK(vmath::exp(T(-1000)) == T(0));
  CHECK(vmath::expm1(T(-1000)) == T(-1));

#if !defined(__FAST_MATH__) && !defined(__INTEL_LLVM_COMPILER)
  // (icpx takes all numbers for finite by default)
  constexpr T Infinity = std::numeric_limits<T>::infinity();
  constexpr T NotANumber = std::numeric_limits<T>::quiet_NaN();
  CHECK(vmath::exp(T(1000)) == Infinity);
  CHECK(vmath::exp(Infinity) == Infinity);
  CHECK(vmath::exp(-Infinity) == T(0));
  CHECK(std::isnan(vmath::exp(NotANumber)));
  CHECK(vmath::expm1(T(1000)) == Infinity);
  CHECK(vmath::expm1(Infinity) == Infinity);
  CHECK(vmath::expm1(-Infinity) == T(-1));
  CHECK(std::isnan(vmath::expm1(NotANumber)));
  CHECK(vmath::log(T(0)) == -Infinity);
  CHECK(vmath::log(-T(0)) == -Infinity);
  CHECK(vmath::log(Infinity) == Infinity);
  CHECK(std::isnan(vmath::log(T(-1))));
  CHECK(std::isnan(vmath::log(NotANumber)));
  CHECK(vmath::asinh(Infinity) == Infinity);
  CHECK(vmath::asinh(-Infinity) == -Infinity);
  CHECK(std::isnan(vmath::asinh(NotANumber)));
  CHECK(vmath::hypot1(-Infinity) == Infinity);
  CHECK(std::isnan(vmath::hypot1(NotANumber)));
  CHECK(vmath::hypot(-Infinity, T(1)) == Infinity);
  CHECK(vmath::hypot(T(0), Infinity) == Infinity);
  CHECK(vmath::hypot(Infinity, -Infinity) == Infinity);
  CHECK(std::isnan(vmath::hypot(NotANumber, T(1))));
  CHECK(std::isnan(vmath::hypot(T(1), NotANumber)));

  // odd functions keep the sign of a zero, a length has none
  CHECK(std::signbit(vmath::expm1(-T(0))));
  CHECK_FALSE(std::signbit(vmath::expm1(T(0))));
  CHECK(std::signbit(vmath::asinh(-T(0))));
  CHECK_FALSE(std::signbit(vmath::asinh(T(0))));
  CHECK_FALSE(std::signbit(vmath::hypot(-T(0), -T(0))));

  // the largest exponent, whose power of two is out of range by itself (the logarithm may have been
  // rounded up)
  const T largest = std::nextafter(std::log(std::numeric_limits<T>::max()), T(0));
  CHECK(std::isfinite(vmath::exp(largest)));
  CHECK(vmath::exp(largest) > T(0.9) * std::numeric_limits<T>::max());

  // subnormal numbers, unless they count as zero
  const volatile T smallest = std::numeric_limits<T>::denorm_min();
  if (smallest * T(2) != T(0)) {
    CHECK(vmath::log(T(smallest)) == doctest::Approx(std::log(T(smallest))));
    CHECK(vmath::log(T(smallest) * T(12345)) == doctest::Approx(std::log(T(smallest) * T(12345))));
  }
#endif
}

} // namespace seissol::unit_test
