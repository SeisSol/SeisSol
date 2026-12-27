// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PLASTICITYPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PLASTICITYPARAMETERS_H_

#include <unordered_set>

namespace seissol::initializer::parameters {

/// The off-fault plasticity of a run (section `equations`).
struct PlasticityParameters {
  bool enabled{false};
  /// whether each node of a cell has parameters of its own, rather than all those at the barycenter
  bool pointwise{true};
  /// the mesh groups whose cells have none
  std::unordered_set<int> disabledGroups;
  /// the relaxation time [s]; zero for a return to the yield surface in every step
  double tv{0.1};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_PLASTICITYPARAMETERS_H_
