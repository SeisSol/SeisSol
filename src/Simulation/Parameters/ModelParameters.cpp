// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ModelParameters.h"

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <string>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>

namespace seissol::initializer::parameters {

namespace {

ConfigId configByName(std::string name) {
  sanitize(name);
  const auto config = findConfig(name);
  if (!config.has_value()) {
    logError() << "The configuration" << name
               << "is not built into this executable. It has:" << builtConfigNames();
  }
  return config.value();
}

} // namespace

ConfigId readConfig(ParameterReader* baseReader) {
  auto* reader = baseReader->readSubNode("equations");
  const auto name = reader->read<std::string>("configuration");
  if (!name.has_value()) {
    return defaultConfig();
  }
  const auto config = configByName(name.value());
  // the parameter file is the more specific of the two
  const auto fromEnvironment = environmentConfig();
  if (fromEnvironment.has_value() && fromEnvironment.value() != config) {
    logWarning() << "SEISSOL_CONFIGURATION names"
                 << configName(configValue(fromEnvironment.value()))
                 << "but the parameter file names" << configName(configValue(config))
                 << "which takes precedence.";
  }
  return config;
}

std::unordered_map<int, ConfigId> readGroupConfigs(ParameterReader* baseReader, ConfigId config) {
  auto* reader = baseReader->readSubNode("equations");
  const auto configMap = reader->readWithDefault<std::string>("configmap", "");

  std::unordered_map<int, ConfigId> groupConfigs;
  for (const auto& entry : utils::StringUtils::split(configMap, ';')) {
    auto trimmed = entry;
    if (utils::StringUtils::trim(trimmed).empty()) {
      continue;
    }
    const auto groupsAndName = utils::StringUtils::split(entry, ':');
    if (groupsAndName.size() != 2) {
      logError() << "The configmap entry" << entry
                 << "does not have the form \"group,group,...:configuration\".";
    }
    const auto groupConfig = configByName(groupsAndName[1]);
    if (configValue(groupConfig).numSimulations != configValue(config).numSimulations) {
      logError() << "The configuration" << configName(configValue(groupConfig))
                 << "fuses another number of simulations than" << configName(configValue(config))
                 << "; all configurations of a run fuse the same number.";
    }
    for (auto group : utils::StringUtils::split(groupsAndName[0], ',')) {
      utils::StringUtils::trim(group);
      int groupId = 0;
      const auto* groupEnd = group.data() + group.size();
      const auto parsed = std::from_chars(group.data(), groupEnd, groupId);
      if (group.empty() || parsed.ec != std::errc{} || parsed.ptr != groupEnd) {
        logError() << "The configmap entry" << entry << "names" << group
                   << "as a mesh group, which is not an integer.";
      }
      const auto [found, inserted] = groupConfigs.emplace(groupId, groupConfig);
      if (!inserted && found->second != groupConfig) {
        logError() << "The configmap gives the mesh group" << groupId
                   << "more than one configuration.";
      }
    }
  }
  return groupConfigs;
}

std::size_t readSimulationCount(ParameterReader* baseReader, ConfigId config) {
  auto* reader = baseReader->readSubNode("equations");
  const auto simulationCount =
      reader->readWithDefault<std::size_t>("simcount", configValue(config).numSimulations);
  if (simulationCount == 0) {
    logError() << "The number of simulations (simcount) has to be positive.";
  }
  return simulationCount;
}

RunConfigs readRunConfigs(ParameterReader* baseReader) {
  const ConfigId config = readConfig(baseReader);
  auto groupConfigs = readGroupConfigs(baseReader, config);
  const auto simulationCount = readSimulationCount(baseReader, config);
  return RunConfigs{.config = config,
                    .groupConfigs = std::move(groupConfigs),
                    .simulationCount = simulationCount};
}

ModelParameters readModelParameters(ParameterReader* baseReader, const RunConfigs& runConfigs) {
  auto* reader = baseReader->readSubNode("equations");

  const auto simulationCount = runConfigs.simulationCount;

  // the easi boundary condition of every simulation, the one of the first if not given
  std::vector<std::string> boundaryFileNames(simulationCount);
  boundaryFileNames[0] = reader->readPath("boundaryfilename").value_or("");
  for (std::size_t i = 1; i < simulationCount; ++i) {
    boundaryFileNames[i] =
        reader->readPath("boundaryfilename" + std::to_string(i)).value_or(boundaryFileNames[0]);
  }

  // The material of every simulation, the one of the first if not given. The plasticity of every
  // simulation likewise, the one of the first if not given, and else its own material file. An
  // empty file name counts as none.
  std::vector<std::string> materialFileNames(simulationCount);
  std::vector<std::string> plasticityFileNames(simulationCount);
  const auto plasticityFileName = reader->readPath("plasticityfilename").value_or("");
  for (std::size_t i = 0; i < simulationCount; ++i) {
    if (i == 0) {
      materialFileNames[i] = reader->readPathOrFail("materialfilename", "No material file given.");
    } else {
      materialFileNames[i] =
          reader->readPath("materialfilename" + std::to_string(i)).value_or(materialFileNames[0]);
    }
    plasticityFileNames[i] =
        i == 0 ? plasticityFileName
               : reader->readPath("plasticityfilename" + std::to_string(i)).value_or("");
    if (plasticityFileNames[i].empty()) {
      plasticityFileNames[i] = plasticityFileName;
    }
    if (plasticityFileNames[i].empty()) {
      plasticityFileNames[i] = materialFileNames[i];
    }
  }

  // The simulations fused into a cell share its material, and so have to name the same file.
  const auto fusedCount = configValue(runConfigs.config).numSimulations;
  for (std::size_t i = 0; i < simulationCount; ++i) {
    const auto first = i - i % fusedCount;
    if (materialFileNames[i] != materialFileNames[first]) {
      logError() << "The simulations" << first << "and" << i
                 << "are fused into the same cell, which has one material, but they name "
                    "different material files:"
                 << materialFileNames[first] << "for the first and" << materialFileNames[i]
                 << "for the second.";
    }
  }

  const bool hasBoundaryFile =
      std::ranges::any_of(boundaryFileNames, [](const auto& name) { return !name.empty(); });

  reader->warnDeprecated({"adjoint", "adjfilename", "anisotropy"});

  return ModelParameters{.hasBoundaryFile = hasBoundaryFile,
                         .boundaryFileNames = boundaryFileNames,
                         .materialFileNames = materialFileNames,
                         .plasticityFileNames = plasticityFileNames};
}

WavePropagationParameters readWavePropagationParameters(ParameterReader* baseReader,
                                                        const RunConfigs& runConfigs) {
  const WavePropagationParameters defaults{};
  auto* reader = baseReader->readSubNode("equations");

  const bool useCellHomogenizedMaterial =
      reader->readWithDefault("usecellhomogenizedmaterial", defaults.useCellHomogenizedMaterial);

  const double gravitationalAcceleration =
      reader->readWithDefault("gravitationalacceleration", defaults.gravitationalAcceleration);

  const bool isAnelastic = std::ranges::any_of(runConfigs.configs(), [](ConfigId config) {
    return configValue(config).relaxationMechanisms > 0;
  });

  const auto freqCentral = reader->readIfRequired("freqcentral", isAnelastic, defaults.freqCentral);
  const auto freqRatio = reader->readIfRequired("freqratio", isAnelastic, defaults.freqRatio);
  if (isAnelastic && (freqRatio <= 0)) {
    logError() << "The freqratio parameter must be positive; but that is currently not the case.";
  }

  const auto flux =
      reader->readWithDefaultStringEnum<NumericalFlux>("numflux",
                                                       defaults.flux,
                                                       {
                                                           {"godunov", NumericalFlux::Godunov},
                                                           {"rusanov", NumericalFlux::Rusanov},
                                                       });

  const auto fluxNearFault =
      reader->readWithDefaultStringEnum<NumericalFlux>("numfluxnearfault",
                                                       defaults.fluxNearFault,
                                                       {
                                                           {"godunov", NumericalFlux::Godunov},
                                                           {"rusanov", NumericalFlux::Rusanov},
                                                       });

  // A build that can form the operator where the material is sampled needs the samples of every
  // cell, which decide where it does that (see OperatorVariant), so it takes them unless told
  // otherwise, and it cannot run without them.
  const bool materialNodal =
      reader->readWithDefault("materialnodal", AnyNodalMaterial || defaults.materialNodal);
  if (AnyNodalMaterial && !materialNodal) {
    logError() << "This build forms the operator of a cell where the material is sampled inside it "
                  "wherever the cell needs that (MATERIAL_NODAL=ON or CURVILINEAR=ON), so it needs "
                  "materialnodal = 1.";
  }
  if (!AnyNodalMaterial && materialNodal) {
    logWarning() << "materialnodal = 1 samples the material inside each cell for the time step, "
                    "the plasticity and the material output only; this build keeps one operator "
                    "per cell (MATERIAL_NODAL=OFF).";
  }

  // Where the material jumps inside a cell, lifting the fluxes with the material at the face is
  // unstable; such a cell lifts them without material and applies it afterwards (WeightAdjustable).
  // A build that can do that does it by default where the impedances of a cell spread by more than
  // a factor of two.
  double weightAdjustedRatio = reader->readWithDefault(
      "weightadjustedratio", AnyWeightAdjustable ? 2.0 : defaults.weightAdjustedRatio);
  if (weightAdjustedRatio < 0.0) {
    logError() << "weightadjustedratio has to be zero, which weight-adjusts no cell, or positive; "
                  "but it is"
               << weightAdjustedRatio << ".";
  }
  if (weightAdjustedRatio > 0.0 && !AnyWeightAdjustable) {
    logWarning() << "weightadjustedratio is ignored: a cell is weight-adjusted where the material "
                    "varies inside it (MATERIAL_NODAL=ON).";
    weightAdjustedRatio = 0.0;
  }
  // A material that varies smoothly inside a cell keeps the plain lift stable where a jump of the
  // same spread does not; a cell whose impedances spread by more than the ratio is weight-adjusted
  // where they, less their projection onto the polynomials of one degree below the cell's, still
  // spread by more than this (ImpedanceJump).
  const double weightAdjustedJumpRatio =
      reader->readWithDefault("weightadjustedjumpratio", defaults.weightAdjustedJumpRatio);
  if (weightAdjustedRatio > 0.0 &&
      (flux == NumericalFlux::Rusanov || fluxNearFault == NumericalFlux::Rusanov)) {
    // the Rusanov penalty acts on the state, which a cell without material at its faces would
    // have to weigh with the material there first
    logWarning() << "The faces of a weight-adjusted cell take the Godunov flux; the Rusanov flux "
                    "applies to the faces between other cells only.";
  }

  // the parameters of the damage-breakage rheology that belong to the model (see DamageParameters)
  const bool isDamaged = std::ranges::any_of(runConfigs.configs(), [](ConfigId config) {
    return configValue(config).materialType == model::MaterialType::Damage;
  });
  DamageParameters damage{};
  damage.breakageRate = reader->readWithDefault("breakagerate", defaults.damage.breakageRate);
  damage.healingRate = reader->readWithDefault("healingrate", defaults.damage.healingRate);
  damage.betaAlpha = reader->readWithDefault("betaalpha", defaults.damage.betaAlpha);
  for (std::size_t i = 0; i < damage.granular.size(); ++i) {
    damage.granular[i] =
        reader->readWithDefault("ab" + std::to_string(i), defaults.damage.granular[i]);
  }
  damage.heldBackground = reader->readWithDefault("heldbackground", defaults.damage.heldBackground);
  damage.saturation = reader->readWithDefaultStringEnum<DamageSaturation>(
      "damagesaturation",
      defaults.damage.saturation,
      {
          {"critical", DamageSaturation::Critical},
          {"one", DamageSaturation::One},
          {"convex", DamageSaturation::Convex},
      });
  damage.stop = reader->readWithDefaultStringEnum<DamageStop>("damagestop",
                                                              defaults.damage.stop,
                                                              {
                                                                  {"cell", DamageStop::Cell},
                                                                  {"point", DamageStop::Point},
                                                                  {"limiter", DamageStop::Limiter},
                                                              });
  if (isDamaged) {
    if (damage.betaAlpha <= 0.0) {
      logError() << "The betaAlpha parameter is the width of the step from damage to"
                 << "breakage and divides; it must be positive.";
    }
    if (damage.breakageRate < 0.0 || damage.healingRate < 0.0) {
      logError() << "The breakage and healing rates must not be negative.";
    }
    const bool noGranularBranch =
        std::ranges::all_of(damage.granular, [](double value) { return value == 0.0; });
    if (damage.breakageRate > 0.0 && noGranularBranch) {
      // A cell that has broken all the way then has no moduli at all: its stress is identically
      // zero, so it carries no waves, and a face that scales its dissipation with a bound formed
      // from those moduli scales it with zero. Nothing about that is caught later -- a run of it
      // looks like a uniform state that will not stay uniform.
      logWarning() << "Breakage is switched on, but every coefficient of the granular branch"
                   << "is zero. A fully broken cell then has no stress and no wave speed;"
                   << "set ab0 to mu0 and ab2 to lambda0 / 2 for a branch that carries the"
                   << "same waves as the solid one.";
    }
    if (damage.stop != DamageStop::Cell && damage.saturation == DamageSaturation::Critical) {
      // A point that has reached the critical damage of its strain direction follows that bound: it
      // grows again wherever a small strain raises it, but does not heal where it falls. Even a
      // uniform state at rest does not stay at rest that way.
      logError() << "Points that stop on their own (damagestop = 'point' or 'limiter') need a bound"
                 << "that does not move with their strain. Set damagesaturation = 'convex', the"
                 << "smallest critical damage of all strain directions, or 'one' with a breakage"
                 << "that is quick against the damage.";
    }
    if (damage.stop != DamageStop::Cell && damage.saturation == DamageSaturation::One &&
        damage.breakageRate == 0.0) {
      logWarning() << "The damage grows up to one without a breakage to take over at the critical"
                   << "damage. Where gammaR is large enough for that to be below one, the solid"
                   << "carries no waves past it, and the velocities overflow."
                   << "damagesaturation = 'convex' stops the damage before that.";
    }
  }

  return WavePropagationParameters{.flux = flux,
                                   .fluxNearFault = fluxNearFault,
                                   .freqCentral = freqCentral,
                                   .freqRatio = freqRatio,
                                   .useCellHomogenizedMaterial = useCellHomogenizedMaterial,
                                   .materialNodal = materialNodal,
                                   .weightAdjustedRatio = weightAdjustedRatio,
                                   .weightAdjustedJumpRatio = weightAdjustedJumpRatio,
                                   .gravitationalAcceleration = gravitationalAcceleration,
                                   .damage = damage};
}

} // namespace seissol::initializer::parameters
