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

namespace seissol::dr::friction_law {

/**
 * The strength of a slip weakening fault at a point during a sub-step. Its friction coefficient is
 * given; what the slip rate V of the sub-step changes in an anisotropic medium is the normal
 * stress: the slip compresses the fault by c V (c = `etaNormal`, see common::projectEtaNormal), so
 * the strength is S(V) = atRest + slope c V.
 */
template <typename RealT>
struct FaultStrength {
  RealT atRest{};
  /// the derivative by the compression of the fault; zero where the fault is not compressed
  RealT slope{};

  [[nodiscard]] SEISSOL_HOSTDEVICE RealT at(RealT slipRate, RealT etaNormal) const {
    return atRest + slope * etaNormal * slipRate;
  }

  /// The slip rate V >= 0 at which the strength, the nonlinear radiation damping `damping` (see
  /// nrd) and the traction `eta` V of the radiated waves take up the shear traction `traction`
  /// together; zero if that does not exceed the strength at rest.
  template <typename DampingT>
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT
      slipRate(const DampingT& damping, RealT eta, RealT etaNormal, RealT traction) const {
    return nrd::slipRateOf(damping, eta + slope * etaNormal, traction - atRest);
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSTRENGTH_H_
