// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_PRAKASHCLIFTON_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_PRAKASHCLIFTON_H_

#include "Core/Common/Marker.h"
#include "Core/Numerical/VectorMath.h"

#include <algorithm>

/**
 * The regularization after Prakash and Clifton: the friction does not follow a change of the normal
 * stress at once, but over some slip. A quantity x that is regularized relaxes towards the value y
 * that the stresses give it,
 *
 *   dx/dt = -(|V| + v*) / L (x - y) ,
 *
 * over the slip L while the fault slips at the rate V, and over the time L / v* while it rests.
 * Between two media, the slip changes the normal stress; without a delay, the friction may then
 * let waves along the fault grow, the shorter they are the faster (Cochard and Rice, 2000,
 * doi:10.1029/2000JB900230).
 */
namespace seissol::dr::friction_law::prakash_clifton {

/**
 * The share of the difference between a regularized quantity and its target that is gone after the
 * time `duration` (s) at the slip rate `slipRate` (m/s), 1 - exp(-(V + v*) t / L), for the slip
 * rate `vStar` (m/s) and the length `length` (m) of the regularization.
 */
template <typename RealT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE RealT
    relaxedShare(RealT slipRate, RealT duration, RealT vStar, RealT length) {
  const auto exponent = -(std::max(static_cast<RealT>(0.0), slipRate) + vStar) * duration / length;
  return -vmath::expm1(exponent);
}

/**
 * The regularized quantity that has begun as `previous`, once the share `share` of the way to the
 * constant target `target` lies behind it (see relaxedShare). In this form, the target is its exact
 * fixed point in any precision (see FastVelocityWeakeningLaw::stateVariableAt); it may be a number
 * that carries its derivative.
 */
template <typename T, typename RealT>
SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T relax(RealT previous, T target, RealT share) {
  return previous + (target - previous) * share;
}

} // namespace seissol::dr::friction_law::prakash_clifton

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_PRAKASHCLIFTON_H_
