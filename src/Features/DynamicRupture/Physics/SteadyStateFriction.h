// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_H_

#include "Core/Common/Marker.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"

/**
  The friction coefficient of a fault that has been slipping at one slip rate for long, by this slip
  rate: the curve that a rate-and-state law approaches while the fault slips. A curve is a struct
  with its parameters at a point. Its call operator is generic over the scalar of the slip rate, so
  that a dual number carries the slope out with the value.
 */
namespace seissol::dr::friction_law::rs {

/**
 * The curve of a fault whose contacts lose their strength in flashes of heat (Rice, 2006), in the
 * smooth form of the benchmarks TPV103 to TPV105:
 * \f[ \mu_{ss}(V) = \mu_w + \frac{\mu_{lv}(V) - \mu_w}{(1 + (V / V_w)^{8p})^{1/8}},\qquad
 *     \mu_{lv}(V) = \max\left(0, f_0 - (b - a) \ln\frac{V}{V_0}\right). \f]
 * Below the slip rate \f$ V_w \f$, it is the curve of the slip law; above, it falls to
 * \f$ \mu_w \f$ as \f$ (V_w / V)^p \f$. The exponent \f$ p \f$ is 1 where a contact stays weak from
 * the moment on in which it is hot, and 1/2 where it melts and the melt keeps it at the melting
 * point: then the friction gives the heat that flows from there into the rock.
 */
template <typename T>
struct FlashHeatingCurve {
  /// the parameters a and b of the law
  T a{};
  T b{};
  /// the reference slip rate (m/s), and the friction coefficient at it
  T sr0{};
  T f0{};
  /// the slip rate above which the fault weakens (m/s), and the weakened friction coefficient
  T srW{};
  T muW{};
  /// the exponent p of the weakening, 1 or 1/2
  T exponent{1};

  /// the friction coefficient at the slip rate `slipRate` (m/s)
  template <typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S operator()(S slipRate) const {
    return muW + excess(slipRate) / weakening(slipRate / srW);
  }

  /// The same with the slip rate `weakeningSlipRate` (m/s) in the place of srW. It may fall to
  /// zero; the fault is fully weakened then.
  template <typename S>
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S at(S slipRate,
                                                              S weakeningSlipRate) const {
    using std::sqrt;
    // Where V_w is a smaller part of V than this, the 1 in 1 + (V / V_w)^(8p) is lost in rounding,
    // and (V_w / V)^p is all that is left. That stays in the range of single precision. The power
    // does not, and its slope leaves it all the sooner the slower a hot fault slips.
    const T smallestShare = static_cast<T>(exponent < 1 ? 1e-4 : 1e-2);
    const S smallest = slipRate * smallestShare;
    const S share = weakeningSlipRate / slipRate;
    // (the root has no slope at zero)
    const S left = exponent < 1 ? sqrt(larger(share, S(static_cast<T>(1e-16)))) : share;
    const S excessThere = excess(slipRate);
    return muW + (valueOf(weakeningSlipRate) >= valueOf(smallest)
                      ? excessThere / weakening(slipRate / larger(weakeningSlipRate, smallest))
                      : excessThere * left);
  }

  private:
  /// by how much the friction coefficient of the slip law exceeds the weakened one at the slip rate
  /// `slipRate` (m/s)
  template <typename S>
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S excess(S slipRate) const {
    using vmath::log;
    const S lowVelocityFriction = positivePart(f0 - (b - a) * log(slipRate / sr0));
    return lowVelocityFriction - muW;
  }

  /// what divides that at a slip rate which is `ratio` times the one above which the fault weakens
  template <typename S>
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S weakening(S ratio) const {
    // the power 8 p of the ratio
    const S fourth = misc::power<4>(ratio);
    const S power = fourth * (exponent < 1 ? S(static_cast<T>(1.0)) : fourth);
    return eighthRoot(static_cast<T>(1.0) + power);
  }
};

/**
 * How the slip rate \f$ V_w \f$ of FlashHeatingCurve falls while the shear zone warms up (Rice,
 * 2006; Noda et al., 2009, doi:10.1029/2008JB006143, eq. 4): the warmer a contact is when it forms,
 * the sooner its flash of heat reaches the temperature \f$ T_w \f$ that weakens it,
 * \f[ V_w(T) = V_w(T_0) \left( \frac{T_w - T}{T_w - T_0} \right)^2. \f]
 */
template <typename T>
struct FlashTemperature {
  /// the temperature \f$ T_0 \f$ (K) that the slip rate is given at
  T initial{};
  /// \f$ 1 / (T_w - T_0) \f$ (1/K); zero if the slip rate does not depend on the temperature
  T inverseRange{};

  /// \f$ V_w \f$ (m/s) at the temperature `temperature` (K) of the shear zone; it vanishes from
  /// \f$ T_w \f$ on. `srW` is the one at \f$ T_0 \f$.
  template <typename S>
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S weakeningSlipRate(T srW,
                                                                             S temperature) const {
    const S share = positivePart(static_cast<T>(1.0) - (temperature - initial) * inverseRange);
    return srW * (share * share);
  }
};

} // namespace seissol::dr::friction_law::rs

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_H_
