// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Simulation/EquilibriumRun.h"
#include "Simulation/Parameters/SeisSolParameters.h"

#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace seissol::unit_test {

namespace equilibriumruntest {

/// A run with all that the pre-run does without, in the configuration `config`.
inline initializer::parameters::SeisSolParameters runIn(ConfigId config) {
  using namespace initializer::parameters;
  SeisSolParameters parameters;
  auto& configs = parameters.runConfigs;
  configs.config = config;
  configs.simulationCount = 3 * configValue(config).numSimulations;
  parameters.model.materialFileNames.assign(configs.simulationCount, "rock.yaml");
  parameters.model.plasticityFileNames.assign(configs.simulationCount, "strength.yaml");
  parameters.model.boundaryFileNames.assign(configs.simulationCount, "boundary.yaml");
  parameters.model.hasBoundaryFile = true;
  parameters.plasticity.enabled = true;
  parameters.drParameters.isDynamicRuptureEnabled = true;
  parameters.drParameters.faultFileNames.assign(configs.simulationCount, "fault.yaml");
  parameters.initialization.type = InitializationType::Easi;
  parameters.timeStepping.endTime = 10;
  parameters.output.outputName = "output/run";
  return parameters;
}

} // namespace equilibriumruntest

TEST_CASE("The initial stress of a run comes from its own file, or from that of the plasticity" *
          doctest::test_suite("initializer")) {
  auto parameters = equilibriumruntest::runIn(defaultConfig());
  CHECK(stressModelFile(parameters) == "strength.yaml");
  parameters.equilibrium.stressFile = "stress.yaml";
  CHECK(stressModelFile(parameters) == "stress.yaml");
  parameters.plasticity.enabled = false;
  CHECK(stressModelFile(parameters) == "stress.yaml");
  parameters.equilibrium.stressFile = "";
  CHECK(stressModelFile(parameters).empty());
}

TEST_CASE("The pre-run has the rock of the run, and nothing that moves it" *
          doctest::test_suite("initializer")) {
  using namespace initializer::parameters;
  // (it cannot do porous cells)
  std::optional<ConfigId> first;
  std::optional<ConfigId> last;
  std::optional<ConfigId> other;
  const auto material = [](ConfigId config) { return configValue(config).materialType; };
  for (std::size_t i = 0; i < builtConfigCount(); ++i) {
    const auto config = static_cast<ConfigId>(i);
    if (material(config) == model::MaterialType::Poroelastic) {
      continue;
    }
    if (!first.has_value()) {
      first = config;
    }
    if (configValue(config).numSimulations == configValue(first.value()).numSimulations) {
      last = material(config) == material(first.value()) ? config : last;
      other = material(config) != material(first.value()) ? config : other;
    }
  }
  if (!first.has_value()) {
    return;
  }

  auto parameters = equilibriumruntest::runIn(first.value());
  parameters.runConfigs.groupConfigs = {{1, first.value()}};
  if (other.has_value()) {
    parameters.runConfigs.groupConfigs.insert({2, other.value()});
  }
  parameters.equilibrium.stressFile = "stress.yaml";
  // (what the run takes, of an earlier pre-run)
  parameters.model.initialStressFile = "output/run-equilibrium.h5";

  const auto run = equilibriumRun(parameters);
  CHECK(run.equilibrium.balancing);
  CHECK(run.model.initialStressFile.empty());
  CHECK(run.equilibrium.stressFile == "stress.yaml");
  CHECK_FALSE(run.plasticity.enabled);
  CHECK_FALSE(run.drParameters.isDynamicRuptureEnabled);
  CHECK_FALSE(run.wavePropagation.attenuation);
  CHECK_FALSE(run.model.hasBoundaryFile);
  CHECK(run.initialization.type == InitializationType::Zero);
  CHECK(std::isinf(run.timeStepping.endTime));
  CHECK(run.output.outputName == "output/run-equilibrium");
  CHECK_FALSE(run.output.energy.has_value());
  CHECK_FALSE(run.output.checkpoint.has_value());
  CHECK(run.output.outputs.empty());
  // one stress for all simulations
  const auto simulations = configValue(first.value()).numSimulations;
  CHECK(run.runConfigs.simulationCount == simulations);
  CHECK(run.model.materialFileNames == std::vector<std::string>(simulations, "rock.yaml"));
  // the configurations as they are
  CHECK(run.runConfigs.config == first.value());
  CHECK(run.runConfigs.groupConfigs == parameters.runConfigs.groupConfigs);

  // another configuration for the medium of the run, and only for that
  parameters.equilibrium.configuration = configName(configValue(last.value()));
  const auto chosen = equilibriumRun(parameters);
  CHECK(chosen.runConfigs.config == last.value());
  CHECK(chosen.runConfigs.groupConfigs.at(1) == last.value());
  if (other.has_value()) {
    CHECK(chosen.runConfigs.groupConfigs.at(2) == other.value());
  }
}

} // namespace seissol::unit_test
