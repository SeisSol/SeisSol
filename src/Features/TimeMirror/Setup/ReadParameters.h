// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_TIMEMIRROR_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_TIMEMIRROR_SETUP_READPARAMETERS_H_

#include "Core/Data/ParameterReader.h"
#include "Features/TimeMirror/ITMParameters.h"

namespace seissol::initializer::parameters {

/// The instantaneous time mirror of a run (in the section `equations`).
ITMParameters readITMParameters(ParameterReader* baseReader);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_TIMEMIRROR_SETUP_READPARAMETERS_H_
