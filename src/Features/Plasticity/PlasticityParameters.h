// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PLASTICITYPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PLASTICITYPARAMETERS_H_

#include <cstdint>
#include <unordered_set>

namespace seissol::initializer::parameters {

/// The strain that the mechanisms of an attenuating solid take up.
enum class AttenuationStrain : std::uint8_t {
  /// all of the strain, also the plastic one
  Total,
  /// the strain that is not plastic: a solid that flows at its yield stress keeps this stress
  Elastic
};

/// The off-fault plasticity of a run (section `equations`).
struct PlasticityParameters {
  bool enabled{false};
  /// whether each node of a cell has parameters of its own, rather than all those at the barycenter
  bool pointwise{true};
  /// the mesh groups whose cells have none
  std::unordered_set<int> disabledGroups;
  /// the relaxation time [s]; zero for a return to the yield surface in every step
  double tv{0.1};
  /// what the attenuation of a solid acts on where it yields
  AttenuationStrain attenuationStrain{AttenuationStrain::Total};
  /// the exponent of the backbone curve of the soils with hysteresis, in (0, 1] (see
  /// model::plasticity::Backbone)
  double backboneExponent{1};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_PLASTICITYPARAMETERS_H_
