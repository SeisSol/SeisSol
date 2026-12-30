// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_WEAKENING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_WEAKENING_H_

#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Physics/SteadyStateFriction.h"
#include "Features/DynamicRupture/Physics/ViscousFlow.h"

#include <cmath>

namespace seissol::dr::friction_law {

/**
 * How a point of a fault loses its strength as a rupture passes it, in the terms of linear slip
 * weakening: what the width of the cohesive zone of the rupture depends on.
 *
 * The strength of the rate-and-state laws depends on the slip rate; here, it is that at
 * rs::SeismicSlipRate all along. It then falls from the one that belongs to the state of the fault
 * before the rupture to the one of the steady state.
 */
struct Weakening {
  /// the strength that the rupture has to overcome (Pa)
  double strength{0};
  /// the strength that remains (Pa)
  double residual{0};
  /// the slip (m) over which a strength that falls linearly from the one to the other takes up the
  /// same energy
  double slip{0};
};

/// Linear slip weakening, with the critical slip distance `dC` (m) and the cohesion `cohesion` (Pa;
/// a negative one strengthens the fault), under the compression `compression` (Pa).
inline Weakening
    linearSlipWeakening(double muS, double muD, double dC, double cohesion, double compression) {
  return {.strength = muS * compression - cohesion,
          .residual = muD * compression - cohesion,
          .slip = dC};
}

namespace rs {

/// The slip rate behind the front of a rupture (m/s), by its order of magnitude; the strength
/// depends on its logarithm.
constexpr double SeismicSlipRate = 1.0;

/// The parameters of a rate-and-state law at a point, with the names of the variables of
/// LTSRateAndState, and the state variable of the fault before a rupture.
struct PointParameters {
  double a{0};
  double b{0};
  /// the characteristic slip distance (m)
  double sl0{0};
  double f0{0};
  /// the reference slip rate (m/s)
  double sr0{0};
  double state{0};
};

/// The friction coefficient a asinh(V / (2 V_0) exp(psi / a)) at SeismicSlipRate.
inline double regularizedFriction(double a, double sr0, double psi) {
  return a * arsinhexp(SeismicSlipRate / (2 * sr0), psi / a, computeCExp(psi / a));
}

/// The aging law. Its strength falls nearly linearly with the slip, by b / L of the compression,
/// as long as the state is far from the steady one (Rubin and Ampuero, 2005).
inline Weakening agingLawWeakening(const PointParameters& point, double compression) {
  const auto frictionOf = [&](double state) {
    return regularizedFriction(
        point.a, point.sr0, point.f0 + point.b * std::log(point.sr0 * state / point.sl0));
  };
  const double peak = frictionOf(point.state);
  const double steady = frictionOf(point.sl0 / SeismicSlipRate);
  return {.strength = peak * compression,
          .residual = steady * compression,
          .slip = point.sl0 * (peak - steady) / point.b};
}

/// The slip law. As for the other laws below, the strength falls exponentially with the slip, over
/// the distance L; a strength that falls linearly takes up the same energy over 2 L.
inline Weakening slipLawWeakening(const PointParameters& point, double compression) {
  const auto aging = agingLawWeakening(point, compression);
  return {.strength = aging.strength, .residual = aging.residual, .slip = 2 * point.sl0};
}

/// Fast velocity weakening, with the slip rate `srW` (m/s) above which the fault weakens, the
/// weakened friction coefficient `muW` and the `exponent` with which the friction falls to it (see
/// FlashHeatingCurve).
inline Weakening fastVelocityWeakening(
    const PointParameters& point, double srW, double muW, double exponent, double compression) {
  const FlashHeatingCurve<double> steady{.a = point.a,
                                         .b = point.b,
                                         .sr0 = point.sr0,
                                         .f0 = point.f0,
                                         .srW = srW,
                                         .muW = muW,
                                         .exponent = exponent};
  return {.strength = regularizedFriction(point.a, point.sr0, point.state) * compression,
          .residual = steady(SeismicSlipRate) * compression,
          .slip = 2 * point.sl0};
}

/// Severe velocity weakening. The strength approaches that of the steady state more slowly than
/// exponentially, but it starts to fall like that.
inline Weakening severeVelocityWeakening(const PointParameters& point, double compression) {
  const double rate = SeismicSlipRate / (SeismicSlipRate + point.sr0);
  const double direct = point.f0 + point.a * rate;
  return {.strength = (direct - point.b * point.state / (point.state + point.sl0)) * compression,
          .residual = (direct - point.b * rate) * compression,
          .slip = 2 * point.sl0};
}

/// What the flow `flow` of the shear zone leaves of the weakening `weakening` of its friction. A
/// strength near the one of the flow falls later than the friction does, so the slip is at least
/// the given one.
inline Weakening flowingWeakening(const Weakening& weakening,
                                  const viscous_flow::Flow<double>& flow) {
  const auto remaining = [&](double strength) {
    return strength * flow.share(SeismicSlipRate, strength).strength;
  };
  return {.strength = remaining(weakening.strength),
          .residual = remaining(weakening.residual),
          .slip = weakening.slip};
}

} // namespace rs

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_WEAKENING_H_
