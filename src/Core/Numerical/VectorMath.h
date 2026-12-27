// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_VECTORMATH_H_
#define SEISSOL_SRC_CORE_NUMERICAL_VECTORMATH_H_

#include "Core/Common/Marker.h"

#include <bit>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <limits>
#include <numbers>

// The functions of the device's own library serve a device best: there, nothing is vectorized. With
// -ffast-math, a compiler may cancel the additions that the functions below round with, but has
// vectorized functions of its own. So has NVHPC, which does not know std::bit_cast (24.9).
#if defined(__CUDA_ARCH__) || defined(__AMDGCN__) || defined(__NVPTX__) ||                         \
    defined(__SYCL_DEVICE_ONLY__) || defined(__FAST_MATH__) || defined(__NVCOMPILER)
#define SEISSOL_VECTORMATH_NATIVE
#endif

// The same where a compiler reorders additions by default (icpx does).
#ifdef __clang__
#define SEISSOL_VECTORMATH_EXACT_ORDER _Pragma("clang fp reassociate(off)")
#else
#define SEISSOL_VECTORMATH_EXACT_ORDER
#endif

/**
 * Elementary functions for loops that a compiler is to vectorize.
 *
 * A call of std::exp and the like keeps a loop from being vectorized, unless the compiler brings
 * vectorized versions of these functions along; GCC and Clang do so with -ffast-math at most. The
 * functions here consist of a few additions, multiplications and selections instead, without any
 * branch or call: inlined into a loop, they are vectorized with it, by any compiler and for any
 * instruction set.
 *
 * They take any argument the ones of the standard library take and return the same, up to two units
 * in the last place; only what exp would return below the smallest normal number (and up to a
 * factor of two above it) is zero. They set neither errno nor, but for the result itself,
 * floating-point exceptions.
 *
 * GCC vectorizes selections of floating-point operations with -fno-trapping-math only, and square
 * roots with -fno-math-errno, as Clang does the latter.
 */
namespace seissol::vmath {

namespace detail {

/// The numbers of a floating-point format that the functions below take apart.
template <typename T>
struct Format;

template <>
struct Format<double> {
  using Bits = std::uint64_t;
  static constexpr Bits MantissaBits = 52;
  static constexpr Bits Bias = 1023;

  /// 1.5 times 2 to the number of the bits of the mantissa: a number much smaller than this is
  /// rounded to an integer when it is added, which the lowest bits of the sum then are
  static constexpr double Rounding = 0x1.8p52;

  /// log(2) in two parts; the first one times the exponent of a number is exact
  static constexpr double Ln2High = 6.93147180369123816490e-01;
  static constexpr double Ln2Low = 1.90821492927058770002e-10;

  /// the range of exp: beyond, it is zero and infinite
  static constexpr double MinExponent = -707.7;
  static constexpr double MaxExponent = 709.782712893384;
  /// below, expm1 is -1
  static constexpr double MinExponentM1 = -40;

  /// above, x^2 + 1 is x^2
  static constexpr double LargeSquare = 0x1p28;

  /// the Taylor series of (exp(x) - 1 - x) / x^2 for |x| <= log(2) / 2
  static constexpr double expSeries(double x) {
    const double x2 = x * x;
    const double x4 = x2 * x2;
    const double x8 = x4 * x4;
    const double c0 = 1. / 2 + x * (1. / 6);
    const double c1 = 1. / 24 + x * (1. / 120);
    const double c2 = 1. / 720 + x * (1. / 5040);
    const double c3 = 1. / 40320 + x * (1. / 362880);
    const double c4 = 1. / 3628800 + x * (1. / 39916800);
    const double c5 = 1. / 479001600 + x * (1. / 6227020800);
    return ((c0 + x2 * c1) + x4 * (c2 + x2 * c3)) + x8 * (c4 + x2 * c5);
  }

  /// (2 atanh(s) - 2 s) / s for y = s^2 and |s| <= 3 - 2 sqrt(2); the polynomial of fdlibm
  static constexpr double logSeries(double y) {
    const double y2 = y * y;
    const double even = y2 * (3.999999999940941908e-01 +
                              y2 * (2.222219843214978396e-01 + y2 * 1.531383769920937332e-01));
    const double odd = y * (6.666666666666735130e-01 +
                            y2 * (2.857142874366239149e-01 +
                                  y2 * (1.818357216161805012e-01 + y2 * 1.479819860511658591e-01)));
    return even + odd;
  }
};

template <>
struct Format<float> {
  using Bits = std::uint32_t;
  static constexpr Bits MantissaBits = 23;
  static constexpr Bits Bias = 127;

  static constexpr float Rounding = 0x1.8p23F;

  static constexpr float Ln2High = 6.9313812256e-01F;
  static constexpr float Ln2Low = 9.0580006145e-06F;

  static constexpr float MinExponent = -86.6F;
  static constexpr float MaxExponent = 88.722839F;
  static constexpr float MinExponentM1 = -20;

  static constexpr float LargeSquare = 0x1p13F;

  static constexpr float expSeries(float x) {
    const float x2 = x * x;
    const float c0 = 1.F / 2 + x * (1.F / 6);
    const float c1 = 1.F / 24 + x * (1.F / 120);
    const float c2 = 1.F / 720 + x * (1.F / 5040);
    return c0 + x2 * (c1 + x2 * c2);
  }

  static constexpr float logSeries(float y) {
    const float y2 = y * y;
    const float even = y2 * (0.40000972152F + y2 * 0.24279078841F);
    const float odd = y * (0.66666662693F + y2 * 0.28498786688F);
    return even + odd;
  }
};

#ifndef SEISSOL_VECTORMATH_NATIVE

/// exp(x) = 2 scale (1 + remainder), where scale is a power of two and |remainder| < 1/2
template <typename T>
struct Exponential {
  T scale;
  T remainder;
};

/// for x between Format::MinExponent and Format::MaxExponent
template <typename T>
SEISSOL_ALWAYS_INLINE Exponential<T> splitExponential(T x) {
  SEISSOL_VECTORMATH_EXACT_ORDER
  using F = Format<T>;
  using Bits = F::Bits;
  constexpr T Log2E = std::numbers::log2e_v<T>;
  // x = n log(2) + r with an integer n and |r| <= log(2) / 2
  const T rounded = x * Log2E + F::Rounding;
  const T n = rounded - F::Rounding;
  const T r = (x - n * F::Ln2High) - n * F::Ln2Low;
  // The lowest bits of `rounded` are n; as the exponent of a number, 2^(n - 1): 2^n would be out of
  // range for the largest x.
  const Bits exponent = std::bit_cast<Bits>(rounded) + (F::Bias - 1);
  return {std::bit_cast<T>(static_cast<Bits>(exponent << F::MantissaBits)),
          r + r * r * F::expSeries(r)};
}

#endif // SEISSOL_VECTORMATH_NATIVE

} // namespace detail

template <std::floating_point T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T exp(T x) {
#ifdef SEISSOL_VECTORMATH_NATIVE
  return std::exp(x);
#else
  using F = detail::Format<T>;
  const T low = x < F::MinExponent ? F::MinExponent : x;
  const T inRange = low > F::MaxExponent ? F::MaxExponent : low;
  const auto [scale, remainder] = detail::splitExponential(inRange);
  const T result = T(2) * (scale + scale * remainder);
  const T bounded = x > F::MaxExponent ? std::numeric_limits<T>::infinity() : result;
  return x < F::MinExponent ? T(0) : bounded;
#endif
}

template <std::floating_point T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T expm1(T x) {
#ifdef SEISSOL_VECTORMATH_NATIVE
  return std::expm1(x);
#else
  using F = detail::Format<T>;
  const T low = x < F::MinExponentM1 ? F::MinExponentM1 : x;
  const T inRange = low > F::MaxExponent ? F::MaxExponent : low;
  const auto [scale, remainder] = detail::splitExponential(inRange);
  const T result = T(2) * (scale * remainder + (scale - T(0.5)));
  // the sum has lost the sign of a zero
  const T signedResult = x == T(0) ? x : result;
  return x > F::MaxExponent ? std::numeric_limits<T>::infinity() : signedResult;
#endif
}

template <std::floating_point T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T log(T x) {
#ifdef SEISSOL_VECTORMATH_NATIVE
  return std::log(x);
#else
  SEISSOL_VECTORMATH_EXACT_ORDER
  using F = detail::Format<T>;
  using Bits = F::Bits;
  constexpr Bits MantissaMask = (Bits(1) << F::MantissaBits) - 1;
  constexpr T MantissaScale = static_cast<T>(Bits(1) << F::MantissaBits);

  // The sign is looked at in the end only, where it makes a NaN of all but the zero.
  const T a = std::abs(x);

  // a subnormal number has no exponent of its own
  const bool subnormal = a < std::numeric_limits<T>::min();
  const Bits bits = std::bit_cast<Bits>(subnormal ? a * MantissaScale : a);

  // x = 2^n m with m between sqrt(1/2) and sqrt(2). In the mantissa of 2^MantissaBits, the biased
  // exponent of x is an integer that is added to it.
  const T mantissa = std::bit_cast<T>((bits & MantissaMask) | std::bit_cast<Bits>(T(1)));
  const T biased = std::bit_cast<T>((bits >> F::MantissaBits) | std::bit_cast<Bits>(MantissaScale));
  const bool upper = mantissa > std::numbers::sqrt2_v<T>;
  const T m = upper ? mantissa * T(0.5) : mantissa;
  const T n = (biased - (MantissaScale + static_cast<T>(F::Bias))) + (upper ? T(1) : T(0)) -
              (subnormal ? static_cast<T>(F::MantissaBits) : T(0));

  // log(m) = log(1 + f) = 2 atanh(s) with s = f / (2 + f)
  const T f = m - T(1);
  const T s = f / (T(2) + f);
  const T halfSquare = T(0.5) * f * f;
  const T series = s * (halfSquare + F::logSeries(s * s));
  const T result = n * F::Ln2High - ((halfSquare - (series + n * F::Ln2Low)) - f);

  // Infinity and NaN return themselves, zero minus infinity, and a negative number a NaN: all bits
  // are set. As a constant, the NaN would tempt GCC to compile a branch of the caller for it, in
  // which nothing else has to be computed any more; the loads that move into the other branch then
  // keep the loop from being vectorized.
  const T finite = a < std::numeric_limits<T>::infinity() ? result : a;
  const T scaled = finite * (a == T(0) ? std::numeric_limits<T>::infinity() : T(1));
  const Bits negative = Bits(0) - static_cast<Bits>(x < T(0));
  return std::bit_cast<T>(std::bit_cast<Bits>(scaled) | negative);
#endif
}

/// sqrt(1 + x^2), also where x^2 is out of range
template <std::floating_point T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T hypot1(T x) {
#ifdef SEISSOL_VECTORMATH_NATIVE
  return std::hypot(T(1), x);
#else
  using F = detail::Format<T>;
  const T a = std::abs(x);
  const bool large = a > F::LargeSquare;
  const T b = large ? T(0) : a;
  const T root = std::sqrt(T(1) + b * b);
  return large ? a : root;
#endif
}

/// sqrt(x^2 + y^2), also where the squares are out of range; NaN if x or y is, even if the other
/// one is infinite
template <std::floating_point T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T hypot(T x, T y) {
#ifdef SEISSOL_VECTORMATH_NATIVE
  return std::hypot(x, y);
#else
  const T a = std::abs(x);
  const T b = std::abs(y);
  const T larger = a > b ? a : b;
  const T smaller = a > b ? b : a;
  // without the quotients of two zeros and of two infinities
  const T ratio = smaller == larger ? T(1) : smaller / larger;
  return larger * std::sqrt(T(1) + ratio * ratio);
#endif
}

template <std::floating_point T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T asinh(T x) {
#ifdef SEISSOL_VECTORMATH_NATIVE
  return std::asinh(x);
#else
  SEISSOL_VECTORMATH_EXACT_ORDER
  using F = detail::Format<T>;
  const T a = std::abs(x);
  const bool large = a > F::LargeSquare;
  // log(a + sqrt(1 + a^2)) = log(1 + y). The sum is rounded, which `lost` makes up for: all that is
  // left of a small y. For a large a, it is log(2 a).
  const T b = large ? T(0) : a;
  const T square = b * b;
  const T y = b + square / (T(1) + std::sqrt(T(1) + square));
  const T sum = T(1) + y;
  const T lost = (y - (sum - T(1))) / sum;
  const T result = log(large ? a : sum) + (large ? std::numbers::ln2_v<T> : lost);
  return std::copysign(result, x);
#endif
}

} // namespace seissol::vmath

#undef SEISSOL_VECTORMATH_NATIVE
#undef SEISSOL_VECTORMATH_EXACT_ORDER

#endif // SEISSOL_SRC_CORE_NUMERICAL_VECTORMATH_H_
