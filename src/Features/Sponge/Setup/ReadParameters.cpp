// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Features/Sponge/SpongeParameters.h"

#include <cmath>
#include <utils/logger.h>

namespace seissol::initializer::parameters {

SpongeParameters readSpongeParameters(ParameterReader* baseReader) {
  const SpongeParameters defaults{};
  auto* reader = baseReader->readSubNode("equations");
  auto* layerReader = baseReader->readSubNode("absorbinglayer");
  const SpongeParameters parameters{
      .fileName = reader->readPath("spongefilename").value_or(defaults.fileName),
      .layerThickness = layerReader->readWithDefault("thickness", defaults.layerThickness),
      .layerStrength = layerReader->readWithDefault("strength", defaults.layerStrength)};
  if (!(parameters.layerStrength >= 0) || !std::isfinite(parameters.layerStrength)) {
    // a wave that grew would blow up
    logError() << "The strength of the absorbing layer has to be at least zero, but is"
               << parameters.layerStrength << ".";
  }
  return parameters;
}

} // namespace seissol::initializer::parameters
