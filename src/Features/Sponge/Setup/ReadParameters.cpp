// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Features/Sponge/SpongeParameters.h"

namespace seissol::initializer::parameters {

SpongeParameters readSpongeParameters(ParameterReader* baseReader,
                                      const AbsorbingLayerParameters& layers) {
  const SpongeParameters defaults{};
  auto* reader = baseReader->readSubNode("equations");
  return {.fileName = reader->readPath("spongefilename").value_or(defaults.fileName),
          .layers = layers};
}

} // namespace seissol::initializer::parameters
