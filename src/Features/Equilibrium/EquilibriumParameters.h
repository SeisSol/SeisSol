// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_EQUILIBRIUMPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_EQUILIBRIUMPARAMETERS_H_

#include <optional>
#include <string>

namespace seissol::initializer::parameters {

/// What holds the sides and the bottom of the model in the pre-run for the equilibrium.
enum class EquilibriumSides {
  /// rollers: nothing moves across them, and they keep the shear traction of the given stress
  Rollers,
  /// nothing: rigid walls
  Fixed
};

/// The initial stress of the rock, and its balance with the weight (section `equilibrium`).
struct EquilibriumParameters {
  /// The easi file that gives the stress of the rock before the run; empty if it is the one of the
  /// plasticity.
  std::string stressFile;

  // all others are for the pre-run (seissol --equilibrium)

  /// The stress that the rock may still lack to carry its weight when the pre-run ends [Pa].
  double tolerance{1.0e5};
  /// The name of the configuration that the rock of the pre-run computes in; empty for the one of
  /// the run.
  std::string configuration;
  EquilibriumSides sides{EquilibriumSides::Rollers};
  /// The rate at which the motion fades [1/s]; the size of the model and its wave speeds decide
  /// without.
  std::optional<double> damping;
  /// The simulated time after which the pre-run gives up [s]; a multiple of the time the motion
  /// takes to fade without.
  std::optional<double> maximumTime;

  /// Whether this run is the pre-run; the command line says so, not the parameter file.
  bool balancing{false};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_EQUILIBRIUMPARAMETERS_H_
