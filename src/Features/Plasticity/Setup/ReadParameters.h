// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_READPARAMETERS_H_

#include "Core/Data/ParameterReader.h"
#include "Features/Plasticity/PlasticityParameters.h"

namespace seissol::initializer::parameters {

/// The plasticity of a run (in the section `equations`).
PlasticityParameters readPlasticityParameters(ParameterReader* baseReader);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_READPARAMETERS_H_
