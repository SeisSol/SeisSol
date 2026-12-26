// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SETUP_READPARAMETERS_H_

#include "Core/Data/ParameterReader.h"
#include "Features/Sponge/SpongeParameters.h"

namespace seissol::initializer::parameters {

/// The sponge of a run (in the section `equations`).
SpongeParameters readSpongeParameters(ParameterReader* baseReader);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_SPONGE_SETUP_READPARAMETERS_H_
