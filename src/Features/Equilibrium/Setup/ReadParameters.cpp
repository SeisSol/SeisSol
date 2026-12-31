// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Features/Equilibrium/EquilibriumParameters.h"

namespace seissol::initializer::parameters {

EquilibriumParameters readEquilibriumParameters(ParameterReader* baseReader) {
  const EquilibriumParameters defaults{};
  auto* reader = baseReader->readSubNode("equilibrium");
  return {.stressFile = reader->readPath("stressfile").value_or(defaults.stressFile)};
}

} // namespace seissol::initializer::parameters
