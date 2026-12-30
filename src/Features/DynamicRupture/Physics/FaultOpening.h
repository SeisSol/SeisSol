// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTOPENING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTOPENING_H_

#include "Core/Common/Marker.h"

#include <algorithm>

/**
 * A fault that opens. Without it, the two sides of a fault stay together under any tension, and
 * only slide past each other. With it, there may be a gap between them, whose width g grows by the
 * opening rate V, the jump of the velocity along the normal of the fault. The rock on both sides
 * takes up the difference between the effective normal stress sigma_stick that the fault would have
 * if the two sides stayed together, and the one that it has (tension is positive),
 *
 *   eta V = sigma_stick - sigma ,
 *
 * and either of two conditions says what sigma is:
 *
 *   the two sides touch:  g = 0 ,  sigma <= S ;
 *   the fault is open:    g > 0 ,  sigma = S + min(p g / w, p) .
 *
 * S is the tension that the bond between the two sides takes: the tensile strength of the fault,
 * which falls to zero while the two sides move against and away from each other by the distance
 * delta,
 *
 *   S = T max(0, 1 - (D + G) / delta) ,
 *
 * where D is the slip, and G is all the opening so far, which closing does not take back. The other
 * term stands for the pore fluid. It fills the gap, and presses the two sides apart with its
 * pressure; that is why it is the effective normal stress that vanishes at an open fault. This is
 * the pressure that the fluid had at the start: there is too little of the fluid that thermal
 * pressurization heats in the shear zone to fill a gap. A gap that opens faster than the fluid can
 * flow in loses this pressure: up to p, in a gap of the width w or more.
 */
namespace seissol::dr::friction_law::opening {

/// The effective normal stress (Pa) that a friction law sees at a point where the fault is open: a
/// tension beyond anything that the pressure of a pore fluid might turn into a compression.
template <typename RealT>
constexpr RealT NoContact = static_cast<RealT>(1e30);

/// The share of the bond between the two sides of a fault that is left after the slip `slip` and
/// all the opening `opening` (m) there has been. The bond is broken once the two add up to
/// `distance` (m).
template <typename RealT>
[[nodiscard]] SEISSOL_HOSTDEVICE RealT bondShare(RealT slip, RealT opening, RealT distance) {
  return std::max(static_cast<RealT>(1.0) - (slip + opening) / distance, static_cast<RealT>(0.0));
}

/// The gap between the two sides of a fault at a point during a sub-step, and what pulls them
/// together across it.
template <typename RealT>
struct Gap {
  /// its width at the start of the sub-step (m), >= 0; zero where the two sides touch
  RealT width{};
  /// how long the opening rate of the sub-step counts (s), > 0
  RealT duration{};
  /// S, the tension that the bond takes (Pa), >= 0
  RealT bond{};
  /// p, the pressure that the pore fluid loses in a wide gap (Pa), >= 0
  RealT pressureLoss{};
  /// w, the width from which on it has lost all of it (m), > 0
  RealT pressureLossWidth{1};

  /// The opening rate at which the two sides touch at the end of the sub-step, <= 0.
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT closingRate() const { return -width / duration; }

  /// How much more tension the gap takes per width while its fluid loses the pressure (Pa/m).
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT stiffness() const {
    return pressureLoss / pressureLossWidth;
  }

  /**
   * The opening rate V of a gap that is still there at the end of the sub-step, under the effective
   * normal stress `stick` that the fault would have without it:
   *
   *   stick - eta V = S + min(p (g + V dt) / w, p) .
   *
   * The left side falls with V, and the right one does not. So there is one solution, the larger
   * one of the two that belong to the two terms of the minimum.
   */
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT openingRate(RealT stick, RealT eta) const {
    const RealT excess = stick - bond;
    const RealT whileFalling = (excess - stiffness() * width) / (eta + stiffness() * duration);
    const RealT withoutPressure = (excess - pressureLoss) / eta;
    return std::max(whileFalling, withoutPressure);
  }

  /// The effective normal stress of a fault that is open by `at` (m).
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT tensionAt(RealT at) const {
    return bond + std::min(stiffness() * at, pressureLoss);
  }
};

} // namespace seissol::dr::friction_law::opening

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTOPENING_H_
