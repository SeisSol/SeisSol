// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_READPARAMETERS_H_

#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Features/DynamicRupture/DRParameters.h"

namespace seissol::initializer::parameters {

/// The parameters of the dynamic rupture of a run in the configurations `runConfigs` (section
/// `dynamicrupture`), with a fault file for each of its simulations.
DRParameters readDRParameters(ParameterReader* baseReader, const RunConfigs& runConfigs);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_READPARAMETERS_H_
