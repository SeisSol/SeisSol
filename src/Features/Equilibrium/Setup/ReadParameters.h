// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_READPARAMETERS_H_

#include "Core/Data/ParameterReader.h"
#include "Features/Equilibrium/EquilibriumParameters.h"

namespace seissol::initializer::parameters {

/// The section `equilibrium` of the parameter file.
EquilibriumParameters readEquilibriumParameters(ParameterReader* baseReader);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_READPARAMETERS_H_
