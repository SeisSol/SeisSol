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
 * \f[ \mu_{ss}(V) = \mu_w + \frac{\mu_{lv}(V) - \mu_w}{(1 + (V / V_w)^8)^{1/8}},\qquad
 *     \mu_{lv}(V) = \max\left(0, f_0 - (b - a) \ln\frac{V}{V_0}\right). \f]
 * Below the slip rate \f$ V_w \f$, it is the curve of the slip law; above, it falls to
 * \f$ \mu_w \f$ as \f$ V_w / V \f$.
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

  /// the friction coefficient at the slip rate `slipRate` (m/s)
  template <typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S operator()(S slipRate) const {
    using vmath::log;
    const S lowVelocityFriction = positivePart(f0 - (b - a) * log(slipRate / sr0));
    return muW + (lowVelocityFriction - muW) /
                     eighthRoot(static_cast<T>(1.0) + misc::power<8>(slipRate / srW));
  }
};

} // namespace seissol::dr::friction_law::rs

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_STEADYSTATEFRICTION_H_
