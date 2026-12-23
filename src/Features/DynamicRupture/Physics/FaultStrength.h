// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_H_

#include "Core/Common/Marker.h"
#include "Features/DynamicRupture/Physics/NonlinearDamping.h"

#include <algorithm>
#include <cmath>

/**
 * The strength of a slip weakening fault at a point during a sub-step. Its friction coefficient is
 * given; what the slip rate V of the sub-step changes is the effective normal stress:
 *  - in an anisotropic medium, the slip compresses the fault by c V (c = `etaNormal`, see
 *    common::projectEtaNormal);
 *  - with thermal pressurization, the shear heating S V raises the pressure of the pore fluid.
 *
 * Both types below supply
 *  - at(slipRate, etaNormal), the strength S at a slip rate, and
 *  - slipRate(damping, eta, etaNormal, traction), the slip rate V >= 0 at which the strength, the
 *    nonlinear radiation damping `damping` (see nrd) and the traction `eta` V of the radiated waves
 *    take up the shear traction `traction` together; zero if that does not exceed the strength at
 *    rest.
 */
namespace seissol::dr::friction_law {

/// The strength without thermal pressurization, S(V) = atRest + slope c V.
template <typename RealT>
struct FaultStrength {
  RealT atRest{};
  /// the derivative by the compression of the fault; zero where the fault is not compressed
  RealT slope{};

  [[nodiscard]] SEISSOL_HOSTDEVICE RealT at(RealT slipRate, RealT etaNormal) const {
    return atRest + slope * etaNormal * slipRate;
  }

  template <typename DampingT>
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT
      slipRate(const DampingT& damping, RealT eta, RealT etaNormal, RealT traction) const {
    return nrd::slipRateOf(damping, eta + slope * etaNormal, traction - atRest);
  }
};

/**
 * The strength with thermal pressurization: the pressure at the end of a sub-step is affine in the
 * shear heating S V, so
 *
 *   S = max(floor, atRest + slope (c V - pressurization S V))
 *     = max(floor, (atRest + slope c V) / (1 + slope pressurization V)) ,
 *
 * where the maximum stands for a fault whose fluid carries all of the normal stress.
 *
 * Whether the strength falls or rises with the slip rate, a traction beyond the strength at rest
 * determines the slip rate. A smaller one might be balanced by a sliding fault as well, if a
 * sub-step is long enough for its heating to weaken the fault by more than the radiated waves take
 * up; the fault stays locked then.
 */
template <typename RealT>
struct PressurizedStrength {
  RealT atRest{};
  /// the derivative by the effective compression of the fault; zero where the fault is not
  /// compressed
  RealT slope{};
  /// the rise of the pressure per unit of the shear heating, >= 0
  RealT pressurization{};
  /// the strength without effective compression, i.e. the cohesion
  RealT floor{};

  [[nodiscard]] SEISSOL_HOSTDEVICE RealT at(RealT slipRate, RealT etaNormal) const {
    return std::max(floor,
                    (atRest + slope * etaNormal * slipRate) /
                        (static_cast<RealT>(1.0) + slope * pressurization * slipRate));
  }

  [[nodiscard]] SEISSOL_HOSTDEVICE RealT slipRate(const nrd::NoDamping& /*damping*/,
                                                  RealT eta,
                                                  RealT etaNormal,
                                                  RealT traction) const {
    const RealT excess = traction - atRest;
    return excess > 0 ? undampedSlipRate(eta, etaNormal, excess) : static_cast<RealT>(0.0);
  }

  /**
   * As nrd::slipRateOf, with the strength as a part of the equation. The strength is convex in the
   * slip rate, as is the damping, so the Newton iteration descends to the solution from an upper
   * bound here as well. (The strength is concave where an anisotropic medium strengthens the fault
   * by more than the heating weakens it; but that bends the equation so little that an iteration
   * that passes the solution comes back at once.)
   */
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT slipRate(const nrd::Damping<RealT>& damping,
                                                  RealT eta,
                                                  RealT etaNormal,
                                                  RealT traction) const {
    const RealT excess = traction - atRest;
    if (!(excess > 0)) {
      return 0;
    }
    RealT rate = undampedSlipRate(eta, etaNormal, excess);
    if (!(damping.stress > 0)) {
      return rate;
    }

    if (rate > damping.slipRate) {
      // the damping traction is at least its limit for n -> infinity, C_r max(0, V / V_0 - 1)
      rate = undampedSlipRate(
          eta + damping.stress / damping.slipRate, etaNormal, excess + damping.stress);
    }
    const RealT initialSlope = slopeAtRest(etaNormal);
    if (eta + initialSlope >= 0) {
      // the radiated waves outweigh the weakening, so that the damping takes up `excess` at most
      rate = nrd::boundByChord(damping, excess, rate);
    }
    return nrd::descendToSlipRate(
        damping, eta, excess, rate, [&](RealT at, RealT& value, RealT& derivative) {
          // S(V) - S(0), without the cancellation of the two
          const RealT growth = static_cast<RealT>(1.0) + slope * pressurization * at;
          value = initialSlope * at / growth;
          derivative = initialSlope / (growth * growth);
          if (value < floor - atRest) {
            value = floor - atRest;
            derivative = 0;
          }
        });
  }

  private:
  /// the derivative of the strength by the slip rate at rest
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT slopeAtRest(RealT etaNormal) const {
    return slope * (etaNormal - pressurization * atRest);
  }

  /**
   * The solution V > 0 of eta V + S(V) = traction for a traction that exceeds the strength at rest
   * by `excess` > 0. Without the maximum in S(V), it solves the quadratic equation
   *   eta w V^2 + (eta + S'(0) - w excess) V - excess = 0 ,   w = slope pressurization ,
   * which has one positive root; at the strength `floor`, it is linear. The smaller one of the two
   * solutions is the one of the larger one of the two strengths.
   */
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT undampedSlipRate(RealT eta,
                                                          RealT etaNormal,
                                                          RealT excess) const {
    const RealT weakening = slope * pressurization;
    const RealT linear = eta + slopeAtRest(etaNormal) - weakening * excess;
    const RealT quadratic = 2 * eta * weakening;
    const RealT root = std::sqrt(linear * linear + 2 * quadratic * excess);
    // the form in which nothing cancels
    const RealT rate = linear > 0 ? 2 * excess / (linear + root) : (root - linear) / quadratic;
    return std::min(rate, (excess + (atRest - floor)) / eta);
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_H_
