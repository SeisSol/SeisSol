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
#include "WavePropagation/Physics/OperatorLayout.h"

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

  // A build that forms the operator where the material is sampled needs the
  // samples of every cell, so it takes them unless told otherwise, and it
  // cannot run without them.
  const bool materialNodal = reader->readWithDefault("materialnodal", NodalMaterial);
  if (NodalMaterial && !materialNodal) {
    logError() << "This build forms the operator where the material is sampled inside each cell "
                  "(MATERIAL_NODAL=ON), so it needs materialnodal = 1.";
  }
  if (!NodalMaterial && materialNodal) {
    logWarning() << "materialnodal = 1 samples the material inside each cell for the timestep, "
                    "the plasticity and the material output only; this build keeps one operator "
                    "per cell (MATERIAL_NODAL=OFF).";
  }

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
  if (NodalMaterial && itmParameters.itmEnabled) {
    logError() << "The instantaneous time mirror rescales the material of a cell, not its samples, "
                  "so it cannot be combined with a material that varies inside a cell "
                  "(MATERIAL_NODAL=ON).";
  }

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

  // Where the material jumps inside a cell, lifting the fluxes with the material at the face is
  // unstable; such a cell lifts them without material and applies it afterwards (WeightAdjustable).
  // A build that can do that does it by default where the impedances of a cell spread by more than
  // a factor of two.
  double weightAdjustedRatio =
      reader->readWithDefault("weightadjustedratio", WeightAdjustable ? 2.0 : 0.0);
  if (weightAdjustedRatio < 0.0) {
    logError() << "weightadjustedratio has to be zero, which weight-adjusts no cell, or positive; "
                  "but it is"
               << weightAdjustedRatio << ".";
  }
  if (weightAdjustedRatio > 0.0 && !WeightAdjustable) {
    logWarning() << "weightadjustedratio is ignored: a cell is weight-adjusted where the material "
                    "varies inside it (MATERIAL_NODAL=ON).";
    weightAdjustedRatio = 0.0;
  }
  // A material that varies smoothly inside a cell keeps the plain lift stable where a jump of the
  // same spread does not; a cell whose impedances spread by more than the ratio is weight-adjusted
  // where they, less their projection onto the polynomials of one degree below the cell's, still
  // spread by more than this (ImpedanceJump).
  const double weightAdjustedJumpRatio = reader->readWithDefault("weightadjustedjumpratio", 2.0);
  if (weightAdjustedRatio > 0.0 &&
      (flux == NumericalFlux::Rusanov || fluxNearFault == NumericalFlux::Rusanov)) {
    // the Rusanov penalty acts on the state, which a cell without material at its faces would
    // have to weigh with the material there first
    logWarning() << "A weight-adjusted cell takes the Godunov flux on all of its faces; the "
                    "Rusanov flux applies to the other cells only.";
  }

  return ModelParameters{hasBoundaryFile,
                         plasticity,
                         plasticityPointwise,
                         plasticityDisabledGroups,
                         useCellHomogenizedMaterial,
                         materialNodal,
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
                         weightAdjustedRatio,
                         weightAdjustedJumpRatio};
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
