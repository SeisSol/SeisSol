// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_ROUGHNESSDRAG_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_ROUGHNESSDRAG_H_

#include "Core/Common/Marker.h"

#include <algorithm>
#include <limits>

/**
 * The drag of the roughness that the mesh of a fault does not resolve, after Fang and Dunham (2013,
 * doi 10.1002/jgrb.50262). The two sides of a rough fault do not fit any more once it has slipped,
 * and the stress that this leaves around the bumps resists the slip in addition to the friction,
 *
 *   tau_drag = 8 pi^3 alpha^2 G / (1 - nu) D / lambda_min ,
 *
 * where D is the slip, alpha the ratio of the amplitude to the wavelength of the roughness, and
 * lambda_min its shortest wavelength. The factor of D is the stiffness of the drag here. The rock
 * next to the fault can only take a part of its strength, which limits the drag.
 */
namespace seissol::dr::friction_law::drag {

/// The drag of the roughness at a point of the fault.
template <typename RealT>
struct RoughnessDrag {
  /// how much the drag grows per slip (Pa/m), >= 0
  RealT stiffness{};
  /// the largest drag (Pa), >= 0; it may be infinite
  RealT limit{std::numeric_limits<RealT>::infinity()};

  /// The drag divided by the slip, `slip` >= 0 (m) being the magnitude of the latter. The traction
  /// of the drag is this factor times the vector of the slip, against it.
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT perSlip(RealT slip) const {
    // far below any slip that matters; it only keeps the quotient from being 0 / 0
    constexpr auto Tiny = static_cast<RealT>(1e-30);
    return std::min(stiffness * slip, limit) / std::max(slip, Tiny);
  }
};

} // namespace seissol::dr::friction_law::drag

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_ROUGHNESSDRAG_H_
