// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_EQUILIBRIUMPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_EQUILIBRIUMPARAMETERS_H_

#include <string>

namespace seissol::initializer::parameters {

/// The initial stress of the rock, and its balance with the weight (section `equilibrium`).
struct EquilibriumParameters {
  /// The easi file that gives the stress of the rock before the run; empty if it is the one of the
  /// plasticity.
  std::string stressFile;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_EQUILIBRIUMPARAMETERS_H_
