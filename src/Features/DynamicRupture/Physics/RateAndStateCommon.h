// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_RATEANDSTATECOMMON_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_RATEANDSTATECOMMON_H_

#include "Core/Common/Marker.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/Dual.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <type_traits>

namespace seissol::dr::friction_law::rs {
/**
  The floor the slip rate is clamped to, and with it the lower end of the inversion's bracket.
  Every intermediate of a rate-and-state law has to stay representable there, which is what fixes
  the value:

  - the steady state of the state variable carries 2 V_0 / V, which at 1e-35 in single precision is
    2e29 against a range that ends at 3.4e38. Past the floor it overflows, and the product of an
    infinite steady state with a vanishing relaxation rate is a NaN -- which the residual loop does
    not test for: a NaN fails `g > 0`, the upper end of the bracket takes the iterate, and a bracket
    that has already collapsed there reports convergence.
  - arsinhexp is entered at V / (2 V_0), which at the floor is 5e-30 against a smallest normal of
    1.2e-38. Below 1e-38 it lands in the band where its asymptotic branch stands in for a product of
    order one and returns a negative friction coefficient. The state variable sets how far below:
    the band is tightest just above where exp(Psi / a) stops being representable, and even there the
    floor stays 8.8 decades clear of it.

  Nine decades of margin in single precision, and the clamp is what holds them.
 */
template <typename RealT>
constexpr RealT almostZero() {
  if constexpr (std::is_same<RealT, double>()) {
    return 1e-45;
  } else if constexpr (std::is_same<RealT, float>()) {
    return 1e-35;
  } else {
    return std::numeric_limits<RealT>::min();
  }
}

/**
  The largest argument whose exponential is comfortably representable: log(max()) is 88.7 for float
  and 709.8 for double. The slack leaves the products in arsinhexp in range.
 */
template <typename T>
SEISSOL_HOSTDEVICE constexpr T logMaxExp() {
  return std::is_same_v<T, float> ? T(87) : T(700);
}

/**
  Precomputes exp(c) for arsinhexp. c does not depend on the slip rate, so for a friction law whose
  state variable stays outside the inversion this runs once per point and time step.

  Returns zero where exp(c) is not representable; arsinhexp then takes its asymptotic branch and
  never reads the value. Zero rather than infinity is deliberate: a masked SIMD loop evaluates both
  branches on every lane, and inf * 0 raises FE_INVALID on a locked point where 0 * 0 stays quiet.
  It also survives the licence -ffast-math grants the compiler to assume that no infinities exist.
 */
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE constexpr T computeCExp(T cExpLog) {
  // unqualified so that a dual number picks up the overload next to its own definition, while a
  // plain scalar keeps the standard one
  using vmath::exp;
  using Scalar = decltype(valueOf(T{}));
  return valueOf(cExpLog) < logMaxExp<Scalar>() ? exp(cExpLog) : T(0);
}

/// exp(logMaxExp<T>())
template <typename T>
SEISSOL_HOSTDEVICE constexpr T maxExp() {
  return std::is_same_v<T, float> ? T(6.0760302e37) : T(1.0142320547350045e304);
}

/**
  Whether exp(c) and its product with a number up to `factor` are representable, with c = cExpLog
  and cExp = exp(c) precomputed by computeCExp. The test for the product compares `factor` with a
  quotient, which stays in range for any argument: it never admits a product that overflows. A
  quotient and not the exponent of `factor` from frexp, as the call of a library function would keep
  the loops of the inversion from being vectorized.
 */
template <typename Scalar>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE constexpr bool
    productInRange(Scalar cExpLog, Scalar cExp, Scalar factor) {
  return cExpLog < logMaxExp<Scalar>() && factor < maxExp<Scalar>() / std::max(cExp, Scalar(1));
}

/**
  Computes asinh(x * exp(c)), with c = cExpLog and cExp = exp(c) precomputed by computeCExp. The
  point is that exp(c) alone overflows long before asinh(x * exp(c)) does -- c reaches a few
  hundred for a locked point, while the result stays of the order of c itself.

  Wherever the product cExp * x is representable (see productInRange), the plain formula is what
  runs.

  Where it is not, x * exp(c) lies far beyond 1 / sqrt(eps), and there asinh(z) = log(2z) holds to
  machine precision -- the asymptotic branch therefore needs neither exp nor asinh. It is odd in x,
  like asinh itself, and returns zero at x = 0: the asymptotic form has a logarithmic singularity
  there which the function it stands in for does not.

  The two branches cover everything reachable from a friction law, where x = V / (2 V_0) with V
  clamped from below by almostZero(): the asymptotic branch is then only ever entered at a product
  above 1e8, decades beyond where it becomes exact. Two regions outside that are inaccurate, and a
  caller stepping outside should know which. Where exp(c) overflows while |x| is small enough to
  bring the product back into range -- below 1e-38 in single precision -- the asymptotic branch is
  entered at a product of order one and is simply the wrong formula. Where exp(c) underflows while
  |x| is large enough to lift the product back, mirroring the first, the precomputed factor is zero
  and the plain branch returns zero. Both would need exp(c/2) and two multiplications in place of
  one, which costs a sixth of this function in the folded inversion -- measured -- for accuracy
  outside the domain the friction laws occupy.

  The type `C` of the coefficients is the scalar of a dual number x where they do not depend on the
  slip rate.
 */
template <typename T, typename C>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE constexpr T arsinhexp(T x, C cExpLog, C cExp) {
  using std::abs;
  using vmath::asinh;
  using vmath::log;
  using Scalar = decltype(valueOf(T{}));
  constexpr Scalar Log2 = std::numbers::ln2_v<Scalar>;

  // The plain branch forms cExp * x, and where x carries a derivative it forms cExp * dx beside it.
  // Both have to be admitted: a bound on the value alone lets through a product whose derivative
  // overflows, and a value that comes back representable next to an infinite slope is the worst
  // thing the inversion can be handed -- the Newton step becomes exactly zero, the bracket rejects
  // it, and the solve spends its whole budget halving. The derivative of the argument does not
  // shrink with the argument: the friction laws pass V / (2 V_0), whose derivative is the constant
  // 1 / (2 V_0), so in single precision the two bounds part company over a band of the state
  // variable eleven wide. A plain scalar carries no derivative, which is zero there.
  const Scalar factor = std::max(std::abs(valueOf(x)), std::abs(derivativeOf(x)));

  // the branch selects a formula; the selected formula is what carries the derivative
  if (productInRange(valueOf(cExpLog), valueOf(cExp), factor)) {
    return asinh(cExp * x);
  }
  if (valueOf(x) == 0) {
    return T(0);
  }
  const Scalar xs = valueOf(x) >= 0 ? Scalar(1) : Scalar(-1);
  return xs * (Log2 + cExpLog + log(abs(x)));
}

/// 1 / sqrt(x) of a number x > 0
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T inverseSqrt(T x) {
#if defined(__CUDA_ARCH__) || defined(__AMDGCN__)
  return ::rsqrt(x);
#else
  return static_cast<T>(1) / std::sqrt(x);
#endif
}

/**
  The number e from which on exp(-2 e) vanishes next to e in the precision of T. There,
  asinh(exp(e) / 2) = e, as well as log(2 sinh(e)) = e: the friction coefficient of the laws with a
  regularized logarithm is that logarithm itself.
 */
template <typename T>
SEISSOL_HOSTDEVICE constexpr T asymptoticExponent() {
  return std::is_same_v<T, float> ? T(8) : T(18);
}

/**
  What a friction law of rate and state gives at a slip rate V and a state variable Psi to the
  coupled solve of the time points of a step (see CoupledTimeSolve.h).
 */
template <typename T>
struct FrictionAtPoint {
  T mu{};
  /// V dmu / dV at the state variable, and dmu / dPsi
  T slope{};
  T stateSlope{};
  /// The sum of the magnitudes of what mu is summed up from: where these terms cancel, they, and
  /// not mu, set the rounding error of mu.
  T terms{};
};

/**
  a asinh(exp(e) / 2) with its derivative by e, a q: the friction coefficient
  a asinh(V / (2 V_0) exp(c)) in the exponent e = c + log(V / V_0), in which neither the exponential
  of c nor the product with V leaves the range of the numbers.
 */
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE void
    arsinhOfExponent(T a, T exponent, T& value, T& slope) {
  using std::asinh;
  using std::exp;
  value = a * exponent;
  slope = T(1);
  if (exponent < asymptoticExponent<T>()) {
    const T z = T(0.5) * exp(exponent);
    value = a * asinh(z);
    slope = z * inverseSqrt(T(1) + z * z);
  }
}

/**
  Compute log(sinh(c) / y), the companion of logsinh for an argument that enters as a reciprocal.

  A friction law whose steady state carries 2 V_0 / V has that quotient's derivative to carry with
  it, -2 V_0 / V^2, which leaves single precision at a slip rate where the state variable itself is
  untroubled: at the floor the quotient is 2e29 and its derivative 2e64. Splitting the logarithm
  keeps the reciprocal out of the expression, and the derivative that comes back is -1 / V.

  The result is finite for c = 0 as well, where the smallest normal number takes the place of
  sinh(c). That is the steady state of a fault whose friction strengthens so much with the slip rate
  that nothing is left of it at a tiny one, as on a locked segment that loses its shear traction.
  The state variable moves by V t / L of the way there, which is next to nothing at such a slip
  rate; but of an infinite way, it is infinite.
 */
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T logsinhOver(T y, T c) {
  using std::abs;
  using vmath::expm1;
  using vmath::log;
  using Scalar = decltype(valueOf(T{}));
  constexpr Scalar Smallest = std::numeric_limits<Scalar>::min();
  const Scalar sign = valueOf(c) >= 0 ? Scalar(1) : Scalar(-1);
  const T absC = abs(c);
  const T sinhOverExp = -sign * expm1(Scalar(-2) * absC) / Scalar(2);
  return absC + log(abs(valueOf(sinhOverExp)) < Smallest ? T(Smallest) : sinhOverExp) - log(y);
}

/// max(x, 0) without std::fmax, whose call would keep a loop from being vectorized
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE constexpr T positivePart(T x) {
  return valueOf(x) > 0 ? x : T(0);
}

/**
  The mean of exp(-s) over the interval from zero to z, (1 - exp(-z)) / z.

  This is the weight a state variable's steady state enters its exact integration with, and stating
  it this way keeps two things out of the friction laws: the quotient L / V, whose derivative
  -L / V^2 leaves single precision at a representable slip rate, and the cancellation of a large
  quotient against a small relaxation -- a state that should come back as the time step itself is
  otherwise assembled from 2e33 times 5e-38.

  expm1 is the primitive that makes the quotient stable. But the derivative of the quotient cancels
  as z vanishes, and where z is subnormal, as in single precision at the floor of the slip rate, its
  reciprocal is infinite. So the series takes over there, whose next term, z^2 / 6, is below
  rounding. The function is phi_1(-z) of Core/Numerical/PhiFunctions.h, which reaches for the
  standard library by qualified name and so cannot take a dual number.
 */
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T relaxationWeight(T z) {
  using std::abs;
  using vmath::expm1;
  using Scalar = decltype(valueOf(T{}));
  constexpr Scalar Slight = Scalar(1024) * std::numeric_limits<Scalar>::epsilon();
  if (abs(valueOf(z)) < Slight) {
    return Scalar(1) - z / Scalar(2);
  }
  return -expm1(-z) / z;
}

/**
  The effective normal stress at a trial slip rate, with the pressurization of this step resolved
  rather than lagged.

  The pore pressure is affine in the shear heating, p = offset + slope * tau V, and the heating is
  tau V = mu |sigma| V, so the two close in one step:
    sigma = stick / (1 - mu V slope).
  The slope is negative -- heating lifts the pressure and unloads the fault -- so the divisor
  exceeds one and the fault weakens. A divisor that is not positive would be a runaway with no
  solution on this branch; the fault has no strength left there and the clamp takes it.

  Both executors solve the same algebra, and it depends on nothing a friction law carries.
 */
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T
    effectiveNormalStress(T stick, decltype(valueOf(T{})) pressureSlope, T slipRate, T mu) {
  using Scalar = decltype(valueOf(T{}));
  const T divisor = static_cast<Scalar>(1.0) - mu * slipRate * pressureSlope;
  const T sigma = stick / divisor;
  const bool closed = valueOf(sigma) < 0 && valueOf(divisor) > 0;
  return closed ? sigma : T(static_cast<Scalar>(0.0));
}

/**
  Compute log(x * sinh(c)).
  if c > 0, then
  log(x * (e(c) - e(-c)) / 2)
  = log(e(c) * x / 2 * (1 - e(-2c)))
  = c + log(x / 2 * -expm1(-2c))

  if c < 0, then
  log(x * sinh(c)) = -c + log(x / 2 * expm1(2c))

  In total,
  log(x * sinh(c)) = |c| + log(x / 2 * -sign(c) * expm1(-2|c|))
 */
template <typename T>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE constexpr T logsinh(T x, T c) {
  using std::abs;
  using vmath::expm1;
  using vmath::log;
  using Scalar = decltype(valueOf(T{}));
  const Scalar sign = valueOf(c) >= 0 ? Scalar(1) : Scalar(-1);
  const T absC = abs(c);
  return absC + log(x / Scalar(2) * -sign * expm1(Scalar(-2) * absC));
}

} // namespace seissol::dr::friction_law::rs

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_RATEANDSTATECOMMON_H_
