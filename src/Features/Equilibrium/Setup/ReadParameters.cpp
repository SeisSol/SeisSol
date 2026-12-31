// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Features/Equilibrium/EquilibriumParameters.h"

#include <utils/logger.h>

namespace seissol::initializer::parameters {

EquilibriumParameters readEquilibriumParameters(ParameterReader* baseReader) {
  const EquilibriumParameters defaults{};
  auto* reader = baseReader->readSubNode("equilibrium");
  EquilibriumParameters parameters{
      .stressFile = reader->readPath("stressfile").value_or(defaults.stressFile),
      .tolerance = reader->readWithDefault("tolerance", defaults.tolerance),
      .configuration = reader->readWithDefault("configuration", defaults.configuration),
      .sides = reader->readWithDefaultStringEnum<EquilibriumSides>(
          "sides",
          defaults.sides,
          {{"rollers", EquilibriumSides::Rollers}, {"fixed", EquilibriumSides::Fixed}}),
      .damping = reader->read<double>("damping"),
      .maximumTime = reader->read<double>("maximumtime")};
  if (!(parameters.tolerance > 0)) {
    logError() << "The tolerance of the equilibrium has to be positive, but it is"
               << parameters.tolerance << "Pa.";
  }
  if (parameters.damping.has_value() && !(parameters.damping.value() > 0)) {
    logError() << "The damping of the pre-run for the equilibrium has to be positive, but it is"
               << parameters.damping.value() << "1/s.";
  }
  if (parameters.maximumTime.has_value() && !(parameters.maximumTime.value() > 0)) {
    logError() << "The maximumtime of the pre-run for the equilibrium has to be positive, but it is"
               << parameters.maximumTime.value() << "s.";
  }
  return parameters;
}

} // namespace seissol::initializer::parameters
