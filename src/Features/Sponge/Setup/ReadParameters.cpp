// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Features/Sponge/SpongeParameters.h"

namespace seissol::initializer::parameters {

SpongeParameters readSpongeParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("equations");
  return SpongeParameters{.fileName = reader->readPath("spongefilename").value_or("")};
}

} // namespace seissol::initializer::parameters
