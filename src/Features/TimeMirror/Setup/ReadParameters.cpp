// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Features/TimeMirror/ITMParameters.h"

#include <utils/logger.h>

namespace seissol::initializer::parameters {

ITMParameters readITMParameters(ParameterReader* baseReader) {
  const ITMParameters defaults{};
  auto* reader = baseReader->readSubNode("equations");
  const auto itmEnabled = reader->readWithDefault("itmenable", defaults.itmEnabled);
  const auto itmStartingTime = reader->readWithDefault("itmstartingtime", defaults.itmStartingTime);
  const auto itmDuration = reader->readWithDefault("itmtime", defaults.itmDuration);
  const auto itmVelocityScalingFactor =
      reader->readWithDefault("itmvelocityscalingfactor", defaults.itmVelocityScalingFactor);
  const auto reflectionType =
      reader->readWithDefaultEnum<ReflectionType>("itmreflectiontype",
                                                  defaults.itmReflectionType,
                                                  {ReflectionType::BothWaves,
                                                   ReflectionType::BothWavesVelocity,
                                                   ReflectionType::Pwave,
                                                   ReflectionType::Swave});
  if (itmEnabled) {
    if (itmDuration <= 0.0) {
      logError() << "ITM Time is not positive. It should be positive!";
    }
    if (itmVelocityScalingFactor < 0.0) {
      logError() << "ITM Velocity Scaling Factor is less than zero. It should be positive!";
    }
    if (itmStartingTime < 0.0) {
      logError() << "ITM Starting Time can not be less than zero";
    }
  } else {
    reader->markUnused(
        {"itmstartingtime", "itmtime", "itmvelocityscalingfactor", "itmreflectiontype"});
  }
  return ITMParameters{.itmEnabled = itmEnabled,
                       .itmStartingTime = itmStartingTime,
                       .itmDuration = itmDuration,
                       .itmVelocityScalingFactor = itmVelocityScalingFactor,
                       .itmReflectionType = reflectionType};
}

} // namespace seissol::initializer::parameters
