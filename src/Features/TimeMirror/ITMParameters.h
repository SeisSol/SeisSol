// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_TIMEMIRROR_ITMPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_TIMEMIRROR_ITMPARAMETERS_H_

namespace seissol::initializer::parameters {

/// Which waves the time mirror reflects, i.e. whose impedance it changes: P and S waves together
/// with their speeds (BothWaves) or without (BothWavesVelocity), or only one of the two. The values
/// are those of the parameter `itmreflectiontype`; anisotropic materials support BothWaves only.
enum class ReflectionType { BothWaves = 1, BothWavesVelocity, Pwave, Swave };

/// The instantaneous time mirror of a run (section `equations`): from `itmStartingTime` on, for
/// `itmDuration` (both in s), the materials of the cells are changed by the factor
/// `itmVelocityScalingFactor`, in the way that `itmReflectionType` asks for.
struct ITMParameters {
  bool itmEnabled{false};
  double itmStartingTime{0.0};
  double itmDuration{0.0};
  double itmVelocityScalingFactor{1.0};
  ReflectionType itmReflectionType{ReflectionType::BothWaves};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_TIMEMIRROR_ITMPARAMETERS_H_
