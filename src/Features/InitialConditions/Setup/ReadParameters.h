// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_READPARAMETERS_H_

#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Features/InitialConditions/InitializationParameters.h"

namespace seissol::initializer::parameters {

/// The initial conditions of a run in the configurations `runConfigs` (section `inicondition`),
/// with a file for each of its simulations.
InitializationParameters readInitializationParameters(ParameterReader* baseReader,
                                                      const RunConfigs& runConfigs);
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_READPARAMETERS_H_
