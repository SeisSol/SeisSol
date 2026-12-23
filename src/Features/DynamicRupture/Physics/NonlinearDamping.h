// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_NONLINEARDAMPING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_NONLINEARDAMPING_H_

#include "Core/Common/Marker.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

/**
 * The nonlinear radiation damping of Barall and Harris (2023, doi 10.1785/0320230001): a shear
 * traction that resists the slip in addition to the strength of the friction law,
 *
 *   tau_damp(V) = C_r ((1 + (V / V_0)^n)^(1/n) - 1) ,
 *
 * where V is the slip rate. It vanishes for V much below V_0 and follows the line
 * C_r (V / V_0 - 1) for V much above it; the larger the exponent n >= 1, the sharper the bend.
 */
namespace seissol::dr::friction_law::nrd {

/// The nonlinear radiation damping at a point of the fault.
template <typename RealT>
struct Damping {
  /// C_r >= 0; zero switches the damping of the point off
  RealT stress{};
  /// V_0 > 0 (not read if C_r is zero)
  RealT slipRate{};
  /// n >= 1
  RealT exponent{};
};

/// No nonlinear radiation damping.
struct NoDamping {};

/// The traction of the damping, and its derivative by the slip rate.
template <typename RealT>
struct DampingTraction {
  RealT value{};
  RealT slope{};
};

/**
 * The traction of the damping at the slip rate `slipRate` >= 0.
 *
 * With x = V / V_0 and z = min(x, 1 / x)^n <= 1, (1 + x^n)^(1/n) = max(x, 1) (1 + z)^(1/n), which
 * neither overflows for a large x nor loses the digits of the traction for a small one.
 */
template <typename RealT>
SEISSOL_HOSTDEVICE inline DampingTraction<RealT> dampingTraction(const Damping<RealT>& damping,
                                                                 RealT slipRate) {
  constexpr auto One = static_cast<RealT>(1.0);
  const RealT x = slipRate / damping.slipRate;
  const RealT z = std::pow(x > One ? One / x : x, damping.exponent);
  // (1 + z)^(1/n) - 1
  const RealT growth = std::expm1(std::log1p(z) / damping.exponent);
  const RealT slope = damping.stress / damping.slipRate * ((One + growth) / (One + z));
  if (x > One) {
    return {damping.stress * ((x - One) + x * growth), slope};
  }
  // z / x = x^(n - 1); at x = 0, that is 1 for n = 1 and 0 for any larger n
  const RealT bend = x > 0 ? z / x : std::pow(x, damping.exponent - One);
  return {damping.stress * growth, slope * bend};
}

/**
 * The slip rate V >= 0 at which the traction `eta` V of the radiated waves takes up the shear
 * traction beyond the strength, `excess`; zero if the traction does not exceed the strength.
 */
template <typename RealT>
SEISSOL_HOSTDEVICE inline RealT slipRateOf(const NoDamping& /*damping*/, RealT eta, RealT excess) {
  return std::max(static_cast<RealT>(0.0), excess / eta);
}

/**
 * The slip rate V >= 0 at which the radiated waves and the damping together take up the shear
 * traction beyond the strength,
 *
 *   eta V + tau_damp(V) = excess ;
 *
 * zero if the traction does not exceed the strength.
 *
 * The left side is convex and increasing, so the Newton iteration never passes the solution once it
 * starts above it. It starts at the smaller one of two upper bounds, which between them are close
 * enough to end the iteration after two or three steps on average, and after at most seven for
 * n <= 32, over wide ranges of all parameters:
 *  - the damping traction is at least its limit for n -> infinity, C_r max(0, V / V_0 - 1);
 *  - up to V_0, it is concave in (V / V_0)^n, and thus at least its chord
 *    C_r (2^(1/n) - 1) (V / V_0)^n.
 */
template <typename RealT>
SEISSOL_HOSTDEVICE inline RealT slipRateOf(const Damping<RealT>& damping, RealT eta, RealT excess) {
  if (!(excess > 0)) {
    return 0;
  }
  if (!(damping.stress > 0)) {
    return excess / eta;
  }

  RealT slipRate = excess <= eta * damping.slipRate
                       ? excess / eta
                       : (excess + damping.stress) / (eta + damping.stress / damping.slipRate);
  const RealT chord = damping.stress * std::expm1(std::numbers::ln2_v<RealT> / damping.exponent);
  if (excess < chord) {
    slipRate = std::min(slipRate,
                        damping.slipRate *
                            std::pow(excess / chord, static_cast<RealT>(1.0) / damping.exponent));
  }

  // The convergence is quadratic: after a step this small, only the rounding is left. (the square
  // of the tolerance is a hundredth of the rounding unit)
  constexpr RealT Tolerance = std::numeric_limits<RealT>::digits > 24 ? 1e-9 : 3e-5;
  constexpr std::uint32_t MaxSteps = 16;
  for (std::uint32_t step = 0; step < MaxSteps; ++step) {
    const auto traction = dampingTraction(damping, slipRate);
    const RealT decrease = (eta * slipRate + traction.value - excess) / (eta + traction.slope);
    slipRate -= decrease;
    if (!(decrease > Tolerance * slipRate)) {
      break;
    }
  }
  return slipRate;
}

} // namespace seissol::dr::friction_law::nrd

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_NONLINEARDAMPING_H_
