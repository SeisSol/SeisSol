// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_DAMPING_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_DAMPING_H_

#include "Features/Equilibrium/EquilibriumParameters.h"

#include <array>
#include <optional>

namespace seissol::equilibrium {

/// A model as a block of one medium: its extents, and the means of its density and its moduli over
/// its volume.
struct Block {
  /// along x, y and z [m]
  std::array<double, 3> extents{};
  double density{0};
  double lambda{0};
  /// zero for a fluid
  double mu{0};
};

/**
 * About the angular frequency of the slowest oscillation of the block `block` [rad/s], with a free
 * surface at its top and `sides` around it and below it.
 */
double slowestFrequency(const Block& block, initializer::parameters::EquilibriumSides sides);

/// The damping under which an oscillation of the angular frequency `frequency` [rad/s] comes to
/// rest the soonest [1/s]: with less, it swings back, and with more, it creeps.
double criticalDamping(double frequency);

/**
 * The angular frequency [rad/s] of what creeps under the damping `damping` [1/s], if the factor
 * `factor` of it is left after every `interval` [s]; nothing if it is no creep that fades by this
 * factor.
 */
std::optional<double> frequencyOfCreep(double factor, double interval, double damping);

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_DAMPING_H_
