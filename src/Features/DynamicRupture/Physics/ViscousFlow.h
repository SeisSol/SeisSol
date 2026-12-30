// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_VISCOUSFLOW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_VISCOUSFLOW_H_

#include "Core/Common/Marker.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"

#include <algorithm>
#include <cmath>
#include <limits>

/**
 * A shear zone that flows like a viscous fluid where that takes less traction than its friction:
 * rock that is hot enough, or magma between the walls of a fault. The strength goes over from the
 * one of the friction, \f$S_f\f$, to the one of the flow, \f$S_v\f$, which grows with the slip rate
 * \f$V\f$ (Shimamoto and Noda, 2014, doi:10.1002/2014JB011170, in the steady state of the flow),
 * \f[ S = S_v \tanh\frac{S_f}{S_v}, \qquad S_v = S_r \left(\frac{V}{V_r}\right)^{1/n}. \f]
 */
namespace seissol::dr::friction_law::viscous_flow {

/// What the flow leaves of the strength of the friction.
template <typename T>
struct Share {
  /// \f$S / S_f\f$
  T strength{};
  /// \f$\partial S / \partial S_f\f$, which is not larger
  T slope{};
};

/// The flow of the shear zone at a point of a fault.
template <typename T>
struct Flow {
  /// \f$S_r\f$, the traction (Pa) under which the shear zone flows at the reference slip rate;
  /// infinite where it does not flow
  T stress{};
  /// \f$1/n\f$: one for a Newtonian fluid, and zero for a strength that no slip rate lifts above
  /// \f$S_r\f$
  T inverseExponent{};
  /// \f$\ln V_r\f$, of the reference slip rate (m/s)
  T logReferenceSlipRate{};

  /// \f$S_v\f$ (Pa) at the slip rate `slipRate` > 0 (m/s)
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T strengthAt(T slipRate) const {
    // In double precision: the logarithms of the slip rates near zero are large, and their rounding
    // in single precision would leave a staircase of the slip rate, on which its solve finds no
    // root. The power must not vanish, for an infinite stress to stay infinite; exp() is zero below
    // -logMaxExp.
    const double logPower =
        rs::larger((vmath::log(static_cast<double>(slipRate)) - logReferenceSlipRate) *
                       static_cast<double>(inverseExponent),
                   static_cast<double>(1 - rs::logMaxExp<T>()));
    return stress * static_cast<T>(vmath::exp(logPower));
  }

  /// What the flow at the slip rate `slipRate` > 0 (m/s) leaves of the strength
  /// `frictionalStrength` >= 0 (Pa) of the friction.
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE Share<T>
      share(T slipRate, T frictionalStrength) const {
    // The ratio of the two has to stay representable. No other part of a fault notices a strength
    // that is that many times smaller than the one of the friction.
    constexpr T SmallestShare = 1e-30;
    const T flowing =
        rs::larger(strengthAt(slipRate),
                   rs::larger(frictionalStrength * SmallestShare, std::numeric_limits<T>::min()));
    const T ratio = frictionalStrength / flowing;
    // tanh(x) = -m / (2 + m) and 1 - tanh(x)^2 = 4 (1 + m) / (2 + m)^2, with m = exp(-2 x) - 1,
    // which keeps all digits for a small x
    const T decay = vmath::expm1(-2 * ratio);
    const T sum = 2 + decay;
    const T divisor = ratio > 0 ? ratio : static_cast<T>(1.0);
    const T strength = ratio > 0 ? -decay / (sum * divisor) : static_cast<T>(1.0);
    return {.strength = strength, .slope = 4 * (1 + decay) / (sum * sum)};
  }

  /// The friction coefficient that a fault with the friction coefficient `mu` shows at the slip
  /// rate `slipRate` > 0 (m/s) under the normal stress `pressing` >= 0 (Pa, here positive in
  /// compression): the strength over the normal stress.
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T friction(T slipRate,
                                                                    T mu,
                                                                    T pressing) const {
    return mu * share(slipRate, mu * pressing).strength;
  }

  /**
   * The same with derivatives by the slip rate, for its solve: `mu` becomes the friction
   * coefficient that the fault shows, with its derivative under a normal stress that stays. The
   * result is the factor by which a change of the normal stress counts in the strength. With the
   * share \f$p = S / S_f\f$ of the strength, the share \f$q = \partial S / \partial S_f\f$ of its
   * changes, and the normal stress \f$P\f$,
   * \f[ \mu_e = p \mu, \qquad
   *     \frac{\partial \mu_e}{\partial V}\Big|_P = q \mu' + (p - q) \frac{\mu}{n V}, \qquad
   *     S' = P \frac{\partial \mu_e}{\partial V}\Big|_P + \frac{q}{p} P' \mu_e, \f]
   * and the factor is \f$q / p\f$.
   */
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T limit(Dual<T> slipRate,
                                                                 Dual<T>& mu,
                                                                 T pressing) const {
    const Share<T> remains = share(slipRate.value, mu.value * pressing);
    // the derivative of ln S_v
    const T growth = inverseExponent / slipRate.value * slipRate.derivative;
    mu = Dual<T>(mu.value * remains.strength,
                 mu.derivative * remains.slope +
                     mu.value * (remains.strength - remains.slope) * growth);
    return remains.slope / remains.strength;
  }

  /// The strength (Pa) that the friction has if the fault carries `traction` >= 0 (Pa) at the slip
  /// rate `slipRate` > 0 (m/s): the inverse of the above; infinite from \f$S_v\f$ on, which no
  /// friction lets the fault exceed. Not for the kernels of the devices.
  [[nodiscard]] T frictionalStrength(T slipRate, T traction) const {
    const T ratio = traction / strengthAt(slipRate);
    if (ratio >= 1) {
      return std::numeric_limits<T>::infinity();
    }
    return ratio > 0 ? traction * (std::atanh(ratio) / ratio) : traction;
  }

  /**
   * The strength (Pa) of the friction of a fault that starts at the slip rate `slipRate` > 0 (m/s)
   * under `traction` >= 0 (Pa), where the friction has the strength `steadyStrength` (Pa) once the
   * fault has been slipping like that for long. Where the flow is weaker than this, the traction
   * tells nothing about the friction, which starts in its steady state: magma may start without any
   * traction. Else, friction and flow carry the traction together. As that takes an infinite
   * friction where the traction reaches \f$S_v\f$, the friction stays below the larger one of the
   * two. Not for the kernels of the devices.
   */
  [[nodiscard]] T initialStrength(T slipRate, T traction, T steadyStrength) const {
    const T flowing = strengthAt(slipRate);
    if (steadyStrength >= flowing) {
      return steadyStrength;
    }
    return std::min(frictionalStrength(slipRate, traction), std::max(flowing, traction));
  }
};

} // namespace seissol::dr::friction_law::viscous_flow

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_VISCOUSFLOW_H_
