// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "EquilibriumRun.h"

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"

#include <algorithm>
#include <limits>
#include <string>
#include <utils/logger.h>

namespace seissol {

namespace {

using namespace initializer::parameters;

/// Lets the cells of the run `configs` compute in the configuration `name` in the pre-run: all that
/// have the material of the configuration of the run.
void chooseConfig(RunConfigs& configs, std::string name) {
  sanitize(name);
  const auto chosen = findConfig(name);
  if (!chosen.has_value()) {
    logError() << "The configuration" << name << "for the pre-run (equilibrium.configuration) is"
               << "not built into this executable. It has:" << builtConfigNames();
    return;
  }
  const auto material = configValue(configs.config).materialType;
  configs.config = chosen.value();
  for (auto& [group, config] : configs.groupConfigs) {
    if (configValue(config).materialType == material) {
      config = chosen.value();
    }
    if (configValue(config).numSimulations != configValue(chosen.value()).numSimulations) {
      logError() << "The configuration" << name << "for the pre-run (equilibrium.configuration)"
                 << "fuses another number of simulations than" << configName(configValue(config))
                 << ", which the mesh group" << group << "computes in.";
    }
  }
}

/// Ends the program if the pre-run has no part for something in the run with the parameters
/// `parameters`.
void checkSupported(const SeisSolParameters& parameters) {
  if (stressModelFile(parameters).empty()) {
    logError() << "The pre-run for the equilibrium starts from a stress, but the run has none:"
               << "equilibrium.stressfile names the easi file that gives it.";
  }
  for (const auto config : parameters.runConfigs.configs()) {
    if (configValue(config).materialType == model::MaterialType::Poroelastic) {
      // (its file gives the density of the grains; and the fluid in the pores would flow)
      logError() << "The pre-run for the equilibrium cannot do poroelastic cells yet.";
    }
  }
  const auto& materials = parameters.model.materialFileNames;
  if (std::ranges::any_of(materials,
                          [&](const auto& material) { return material != materials.front(); })) {
    logError() << "The pre-run for the equilibrium finds one stress for all simulations of the run,"
               << "but these have different materials.";
  }
}

} // namespace

std::string stressModelFile(const SeisSolParameters& parameters) {
  if (!parameters.equilibrium.stressFile.empty()) {
    return parameters.equilibrium.stressFile;
  }
  return parameters.plasticity.enabled ? parameters.model.plasticityFileNames.front()
                                       : std::string();
}

SeisSolParameters equilibriumRun(const SeisSolParameters& parameters) {
  checkSupported(parameters);

  auto run = parameters;
  auto& equilibrium = run.equilibrium;
  equilibrium.balancing = true;
  equilibrium.stressFile = stressModelFile(parameters);
  if (!equilibrium.configuration.empty()) {
    chooseConfig(run.runConfigs, equilibrium.configuration);
  }
  // all simulations have the same stress, so that one suffices (or those that a cell fuses)
  run.runConfigs.simulationCount = configValue(run.runConfigs.config).numSimulations;
  auto& model = run.model;
  model.materialFileNames.assign(run.runConfigs.simulationCount,
                                 parameters.model.materialFileNames.front());
  model.plasticityFileNames.assign(run.runConfigs.simulationCount, equilibrium.stressFile);
  model.boundaryFileNames.assign(run.runConfigs.simulationCount, "");
  model.hasBoundaryFile = false;
  // (what it looks for)
  model.initialStressFile.clear();

  // nothing moves the rock but its weight, and it neither breaks nor yields
  run.initialization = InitializationParameters{};
  run.initialization.type = InitializationType::Zero;
  run.source = SourceParameters{};
  run.timeMirror = ITMParameters{};
  run.drParameters = DRParameters{};
  run.drParameters.isDynamicRuptureEnabled = false;
  run.drParameters.faultFileNames.resize(run.runConfigs.simulationCount);
  run.plasticity = PlasticityParameters{};
  run.plasticity.enabled = false;
  // the motion fades everywhere by itself
  run.sponge = SpongeParameters{};
  run.wavePropagation.attenuation = false;
  run.wavePropagation.flux = FluxSetting{};
  run.wavePropagation.fluxNearFault = FluxSetting{};
  run.wavePropagation.fluxRules.clear();

  // until the stress is at rest (see equilibrium::EquilibriumFeature)
  auto& timeStepping = run.timeStepping;
  timeStepping.endTime = std::numeric_limits<double>::infinity();
  timeStepping.vertexWeight.measuredCosts.clear();
  timeStepping.vertexWeight.cycles = 0;

  auto& output = run.output;
  output.outputName += "-equilibrium";
  output.outputs.clear();
  output.energy.reset();
  output.checkpoint.reset();
  output.epochInterval = 0;
  output.vertexWeightOutput = false;
  return run;
}

} // namespace seissol
