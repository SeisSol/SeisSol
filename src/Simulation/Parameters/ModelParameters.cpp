// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ModelParameters.h"

#include "Core/Common/MultipleSimulations.h"
#include "Core/Data/ParameterReader.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cstddef>
#include <string>
#include <unordered_set>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>

namespace seissol::initializer::parameters {

ITMParameters readITMParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("equations");
  const auto itmEnabled = reader->readWithDefault<bool>("itmenable", false);
  const auto itmStartingTime = reader->readWithDefault<double>("itmstartingtime", 0.0);
  const auto itmDuration = reader->readWithDefault<double>("itmtime", 0.0);
  const auto itmVelocityScalingFactor =
      reader->readWithDefault<double>("itmvelocityscalingfactor", 1.0);
  const auto reflectionType =
      reader->readWithDefaultEnum<ReflectionType>("itmreflectiontype",
                                                  ReflectionType::BothWaves,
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
  return ITMParameters{
      itmEnabled, itmStartingTime, itmDuration, itmVelocityScalingFactor, reflectionType};
}

DamageParameters readDamageParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("equations");

  constexpr auto IsDamage = model::MaterialT::Type == model::MaterialType::Damage;

  DamageParameters parameters{};
  parameters.breakageRate = reader->readWithDefault<double>("breakagerate", 0.0);
  parameters.healingRate = reader->readWithDefault<double>("healingrate", 0.0);
  parameters.betaAlpha = reader->readWithDefault<double>("betaalpha", 1.0);
  for (std::size_t i = 0; i < parameters.granular.size(); ++i) {
    parameters.granular[i] = reader->readWithDefault<double>("ab" + std::to_string(i), 0.0);
  }

  if constexpr (IsDamage) {
    if (parameters.betaAlpha <= 0.0) {
      logError() << "The betaAlpha parameter is the width of the step from damage to"
                 << "breakage and divides; it must be positive.";
    }
    if (parameters.breakageRate < 0.0 || parameters.healingRate < 0.0) {
      logError() << "The breakage and healing rates must not be negative.";
    }
    const bool noGranularBranch = std::all_of(parameters.granular.begin(),
                                              parameters.granular.end(),
                                              [](double value) { return value == 0.0; });
    if (parameters.breakageRate > 0.0 && noGranularBranch) {
      // A cell that has broken all the way then has no moduli at all: its
      // stress is identically zero, so it carries no waves, and a face that
      // scales its dissipation with a bound formed from those moduli scales it
      // with zero. Nothing about that is caught later -- a run of it looks like
      // a uniform state that will not stay uniform.
      logWarning() << "Breakage is switched on, but every coefficient of the granular branch"
                   << "is zero. A fully broken cell then has no stress and no wave speed;"
                   << "set ab0 to mu0 and ab2 to lambda0 / 2 for a branch that carries the"
                   << "same waves as the solid one.";
    }
  }

  return parameters;
}

ModelParameters readModelParameters(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("equations");

  const auto boundaryFileName = reader->readPath("boundaryfilename");
  const std::string materialFileName =
      reader->readPathOrFail("materialfilename", "No material file given.");
  std::vector<std::string> plasticityFileNames(seissol::multisim::NumSimulations);

  for (std::size_t i = 0; i < plasticityFileNames.size(); ++i) {
    const auto fieldname = "plasticityfilename" + (i == 0 ? std::string{} : std::to_string(i));
    plasticityFileNames[i] = reader->readPath(fieldname).value_or(materialFileName);
  }

  const bool hasBoundaryFile = !boundaryFileName.value_or("").empty();

  const bool plasticity = reader->readWithDefault("plasticity", false);

  const bool plasticityPointwise = reader->readWithDefault("plasticitypointwise", true);

  const auto plasticityDisabledGroupsRaw =
      reader->readWithDefault<std::string>("plasticitydisabledgroups", "");
  std::unordered_set<int> plasticityDisabledGroups;
  {
    const auto groups = utils::StringUtils::split(plasticityDisabledGroupsRaw, ',');
    for (const auto& group : groups) {
      plasticityDisabledGroups.emplace(std::stoi(group));
    }
  }

  const bool useCellHomogenizedMaterial =
      reader->readWithDefault("usecellhomogenizedmaterial", true);

  const double gravitationalAcceleration =
      reader->readWithDefault("gravitationalacceleration", 9.81);
  const double tv = reader->readWithDefault("tv", 0.1);

  constexpr auto IsAnelastic = model::MaterialT::Mechanisms > 0;

  const auto freqCentral = reader->readIfRequired<double>("freqcentral", IsAnelastic);
  const auto freqRatio = reader->readIfRequired<double>("freqratio", IsAnelastic);
  if constexpr (IsAnelastic) {
    if (freqRatio <= 0) {
      logError() << "The freqratio parameter must be positive; but that is currently not the case.";
    }
  }

  const ITMParameters itmParameters = readITMParameters(baseReader);

  const DamageParameters damageParameters = readDamageParameters(baseReader);

  reader->warnDeprecated({"adjoint", "adjfilename", "anisotropy"});

  const auto flux =
      reader->readWithDefaultStringEnum<NumericalFlux>("numflux",
                                                       "godunov",
                                                       {
                                                           {"godunov", NumericalFlux::Godunov},
                                                           {"rusanov", NumericalFlux::Rusanov},
                                                       });

  const auto fluxNearFault =
      reader->readWithDefaultStringEnum<NumericalFlux>("numfluxnearfault",
                                                       "godunov",
                                                       {
                                                           {"godunov", NumericalFlux::Godunov},
                                                           {"rusanov", NumericalFlux::Rusanov},
                                                       });

  return ModelParameters{hasBoundaryFile,
                         plasticity,
                         plasticityPointwise,
                         plasticityDisabledGroups,
                         useCellHomogenizedMaterial,
                         freqCentral,
                         freqRatio,
                         gravitationalAcceleration,
                         tv,
                         boundaryFileName.value_or(""),
                         materialFileName,
                         plasticityFileNames,
                         itmParameters,
                         flux,
                         fluxNearFault,
                         damageParameters};
}

std::string fluxToString(NumericalFlux flux) {
  if (flux == NumericalFlux::Godunov) {
    return "Godunov flux";
  }
  if (flux == NumericalFlux::Rusanov) {
    return "Rusanov flux";
  }
  return "(unknown flux)";
}

} // namespace seissol::initializer::parameters
