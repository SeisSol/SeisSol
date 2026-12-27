// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Data/SimulationFiles.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/Plasticity/Setup/ReadParameters.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "TestHelper.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <cstddef>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {
using namespace seissol::initializer::parameters;

// ---------------------------------------------------------------------------
// fluxToString
// ---------------------------------------------------------------------------

TEST_CASE("fluxToString" * doctest::test_suite("initializer")) {
  CHECK(fluxToString(NumericalFlux::Godunov) == "Godunov flux");
  CHECK(fluxToString(NumericalFlux::Rusanov) == "Rusanov flux");
}

// ---------------------------------------------------------------------------
// readConfig
// ---------------------------------------------------------------------------

TEST_CASE("readConfig takes the first configuration if none is named" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    equations:
      materialfilename: mat.yaml
  )");
  ParameterReader reader(node, "", false);
  CHECK(readConfig(&reader) == defaultConfig());
}

TEST_CASE("readConfig finds every configuration built by its name" *
          doctest::test_suite("initializer")) {
  for (std::size_t id = 0; id < builtConfigCount(); ++id) {
    const auto name = configName(configValue(static_cast<ConfigId>(id)));
    CAPTURE(name);
    const YAML::Node node = YAML::Load("equations:\n  configuration: ' " + name + " '\n");
    ParameterReader reader(node, "", false);
    CHECK(readConfig(&reader) == id);
  }
}

TEST_CASE("readConfig takes the configuration of SEISSOL_CONFIGURATION if the file names none" *
          doctest::test_suite("initializer")) {
  const auto last = static_cast<ConfigId>(builtConfigCount() - 1);
  const ScopedEnvironment environment("SEISSOL_CONFIGURATION", configName(configValue(last)));

  SUBCASE("the parameter file names no configuration") {
    const YAML::Node node = YAML::Load("equations:\n  materialfilename: mat.yaml\n");
    ParameterReader reader(node, "", false);
    CHECK(readConfig(&reader) == last);
  }

  SUBCASE("the configuration of the parameter file applies") {
    const YAML::Node node =
        YAML::Load("equations:\n  configuration: " + configName(configValue(0)) + "\n");
    ParameterReader reader(node, "", false);
    CHECK(readConfig(&reader) == 0);
  }
}

// ---------------------------------------------------------------------------
// readGroupConfigs
// ---------------------------------------------------------------------------

TEST_CASE("readGroupConfigs gives no group a configuration of its own by default" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    equations:
      materialfilename: mat.yaml
  )");
  ParameterReader reader(node, "", false);
  CHECK(readGroupConfigs(&reader, defaultConfig()).empty());
}

TEST_CASE("readGroupConfigs reads the groups of each configuration" *
          doctest::test_suite("initializer")) {
  // the last configuration that may share a run with the default one: all configurations of a run
  // fuse the same number of simulations
  auto last = defaultConfig();
  for (std::size_t id = 0; id < builtConfigCount(); ++id) {
    if (configValue(static_cast<ConfigId>(id)).numSimulations ==
        configValue(defaultConfig()).numSimulations) {
      last = static_cast<ConfigId>(id);
    }
  }
  const auto name = configName(configValue(last));
  const auto defaultName = configName(configValue(defaultConfig()));
  const YAML::Node node =
      YAML::Load("equations:\n  configmap: ' 1, 2 : " + name + " ; 7:" + defaultName + ";'\n");
  ParameterReader reader(node, "", false);
  const auto groupConfigs = readGroupConfigs(&reader, defaultConfig());
  CHECK(groupConfigs.size() == 3);
  CHECK(groupConfigs.at(1) == last);
  CHECK(groupConfigs.at(2) == last);
  CHECK(groupConfigs.at(7) == defaultConfig());
}

// ---------------------------------------------------------------------------
// RunConfigs::configOfGroup, RunConfigs::configs
// ---------------------------------------------------------------------------

TEST_CASE("The groups without a configuration of their own take the one of the run" *
          doctest::test_suite("initializer")) {
  RunConfigs params{};
  params.config = defaultConfig();
  params.groupConfigs = {{3, 5}, {1, 4}, {2, 5}};
  CHECK(params.configOfGroup(0) == defaultConfig());
  CHECK(params.configOfGroup(1) == 4);
  CHECK(params.configOfGroup(3) == 5);
  const auto configs = params.configs();
  REQUIRE(configs.size() == 3);
  CHECK(configs[0] == defaultConfig());
  CHECK(configs[1] == 4);
  CHECK(configs[2] == 5);
}

// ---------------------------------------------------------------------------
// readLowerOrders
// ---------------------------------------------------------------------------

TEST_CASE("readRunConfigs reads the lower orders of a run" * doctest::test_suite("initializer")) {
  const YAML::Node without = YAML::Load("equations:\n  materialfilename: mat.yaml\n");
  ParameterReader withoutReader(without, "", false);
  const auto plain = readRunConfigs(&withoutReader);
  CHECK(plain.lowerOrders.orders.empty());
  CHECK(plain.configs().size() == 1);

  // a configuration of the build with a lower order, if there is one
  for (std::size_t id = 0; id < builtConfigCount(); ++id) {
    const auto config = static_cast<ConfigId>(id);
    RunConfigs every;
    every.config = config;
    for (std::size_t order = 1; order < configValue(config).convergenceOrder; ++order) {
      every.lowerOrders.orders.push_back(order);
    }
    const auto lower = every.lowerConfigs(config);
    if (lower.empty()) {
      continue;
    }
    std::string orders;
    for (const auto lowerConfig : lower) {
      orders += std::to_string(configValue(lowerConfig).convergenceOrder) + " ";
    }
    CAPTURE(configName(configValue(config)));
    CAPTURE(orders);
    const auto text = "equations:\n  configuration: " + configName(configValue(config)) +
                      "\n  lowerorders: '" + orders + "'\n  lowerorderfrequency: 2.5\n";
    ParameterReader reader(YAML::Load(text), "", false);
    const auto run = readRunConfigs(&reader);
    CHECK(run.lowerConfigs(config) == lower);
    CHECK(run.configs().size() == lower.size() + 1);
    CHECK(run.lowerOrders.frequency == doctest::Approx(2.5));
    CHECK(run.lowerOrders.faultWavelengths == doctest::Approx(1.5));

    ParameterReader closer(YAML::Load(text + "  lowerorderfaultwavelengths: 0.25\n"), "", false);
    CHECK(readRunConfigs(&closer).lowerOrders.faultWavelengths == doctest::Approx(0.25));

    // by a time step instead, or as well
    CHECK(run.lowerOrders.timestep == 0);
    ParameterReader both(YAML::Load(text + "  lowerordertimestep: 1.0e-3\n"), "", false);
    CHECK(readRunConfigs(&both).lowerOrders.frequency == doctest::Approx(2.5));
    CHECK(readRunConfigs(&both).lowerOrders.timestep == doctest::Approx(1e-3));
    ParameterReader timestep(
        YAML::Load("equations:\n  configuration: " + configName(configValue(config)) +
                   "\n  lowerorders: '" + orders + "'\n  lowerordertimestep: 2.0e-4\n"),
        "",
        false);
    const auto byTimestep = readRunConfigs(&timestep).lowerOrders;
    CHECK(byTimestep.orders == run.lowerOrders.orders);
    CHECK(byTimestep.frequency == 0);
    CHECK(byTimestep.timestep == doctest::Approx(2e-4));
  }
}

// ---------------------------------------------------------------------------
// readModelParameters
// ---------------------------------------------------------------------------

TEST_CASE("readModelParameters parses YAML" * doctest::test_suite("initializer")) {
  // Provide a minimal-but-complete equations section.
  // materialfilename is required, so it must be present.
  const YAML::Node node = YAML::Load(R"(
    equations:
      materialfilename: material.yaml
      plasticity: 1
      plasticitypointwise: 0
      usecellhomogenizedmaterial: 0
      gravitationalacceleration: 10.0
      tv: 0.2
      numflux: Rusanov
      numfluxnearfault: Godunov
      freqcentral: 1
      freqratio: 1
  )");
  ParameterReader reader(node, "", false);
  auto params = readModelParameters(&reader, readRunConfigs(&reader));

  CHECK(params.materialFileNames.front() == "material.yaml");
  CHECK(params.hasBoundaryFile == false);

  const auto plasticity = readPlasticityParameters(&reader);
  CHECK(plasticity.enabled == true);
  CHECK(plasticity.pointwise == false);
  CHECK(plasticity.tv == doctest::Approx(0.2));

  const auto wavePropagation = readWavePropagationParameters(&reader, readRunConfigs(&reader));
  CHECK(wavePropagation.useCellHomogenizedMaterial == false);
  CHECK(wavePropagation.gravitationalAcceleration == doctest::Approx(10.0));
  CHECK(wavePropagation.flux == NumericalFlux::Rusanov);
  CHECK(wavePropagation.fluxNearFault == NumericalFlux::Godunov);
}

TEST_CASE("readModelParameters defaults" * doctest::test_suite("initializer")) {
  // (qp and qs are necessary for visco to not fail)

  const YAML::Node node = YAML::Load(R"(
    equations:
      materialfilename: mat.yaml
      freqcentral: 1
      freqratio: 1
  )");
  ParameterReader reader(node, "", false);
  const auto params = readModelParameters(&reader, readRunConfigs(&reader));

  // Check all defaults
  CHECK(params.hasBoundaryFile == false);
  // the plasticity of a simulation without a file of its own is in its material file
  CHECK(params.plasticityFileNames.front() == "mat.yaml");

  const auto plasticity = readPlasticityParameters(&reader);
  CHECK(plasticity.enabled == false);
  CHECK(plasticity.pointwise == true);
  CHECK(plasticity.tv == doctest::Approx(0.1));

  const auto wavePropagation = readWavePropagationParameters(&reader, readRunConfigs(&reader));
  CHECK(wavePropagation.useCellHomogenizedMaterial == true);
  CHECK(wavePropagation.gravitationalAcceleration == doctest::Approx(9.81));
  CHECK(wavePropagation.flux == NumericalFlux::Godunov);
  CHECK(wavePropagation.fluxNearFault == NumericalFlux::Godunov);
}

TEST_CASE("readModelParameters simulation count" * doctest::test_suite("initializer")) {
  SUBCASE("the fused simulations of the configuration by default") {
    const YAML::Node node = YAML::Load(R"(
      equations:
        materialfilename: mat.yaml
        freqcentral: 1
        freqratio: 1
    )");
    ParameterReader reader(node, "", false);
    const auto params = readModelParameters(&reader, readRunConfigs(&reader));

    const std::size_t fused = configValue(defaultConfig()).numSimulations;
    CHECK(readRunConfigs(&reader).simulationCount == fused);
    CHECK(params.plasticityFileNames.size() == fused);
  }

  SUBCASE("a plasticity file per simulation") {
    const YAML::Node node = YAML::Load(R"(
      equations:
        materialfilename: mat.yaml
        plasticityfilename: plasticity.yaml
        plasticityfilename2: plasticity-2.yaml
        simcount: 3
        freqcentral: 1
        freqratio: 1
    )");
    ParameterReader reader(node, "", false);
    const auto params = readModelParameters(&reader, readRunConfigs(&reader));

    CHECK(readRunConfigs(&reader).simulationCount == 3);
    REQUIRE(params.plasticityFileNames.size() == 3);
    CHECK(params.plasticityFileNames[0] == "plasticity.yaml");
    // a simulation without a plasticity file of its own takes the one of the first simulation
    CHECK(params.plasticityFileNames[1] == "plasticity.yaml");
    CHECK(params.plasticityFileNames[2] == "plasticity-2.yaml");
  }

  SUBCASE("the material file stands in for a missing plasticity file") {
    // as an empty name does
    const YAML::Node node = YAML::Load(R"(
      equations:
        materialfilename: mat.yaml
        plasticityfilename: ''
        plasticityfilename2: plasticity-2.yaml
        simcount: 3
        freqcentral: 1
        freqratio: 1
    )");
    ParameterReader reader(node, "", false);
    const auto params = readModelParameters(&reader, readRunConfigs(&reader));

    REQUIRE(params.plasticityFileNames.size() == 3);
    CHECK(params.plasticityFileNames[0] == "mat.yaml");
    CHECK(params.plasticityFileNames[1] == "mat.yaml");
    CHECK(params.plasticityFileNames[2] == "plasticity-2.yaml");
  }

  SUBCASE("a material file per copy of the cells") {
    // the simulations fused into a cell share its material, so the second copy of the cells is
    // the first that can take another one
    const std::size_t fused = configValue(defaultConfig()).numSimulations;
    YAML::Node node;
    node["equations"]["materialfilename"] = "mat.yaml";
    for (std::size_t i = fused; i < 2 * fused; ++i) {
      node["equations"]["materialfilename" + std::to_string(i)] = "mat-2.yaml";
    }
    node["equations"]["plasticityfilename" + std::to_string(2 * fused - 1)] = "plasticity.yaml";
    node["equations"]["simcount"] = 2 * fused;
    node["equations"]["freqcentral"] = 1;
    node["equations"]["freqratio"] = 1;
    ParameterReader reader(node, "", false);
    const auto params = readModelParameters(&reader, readRunConfigs(&reader));

    REQUIRE(params.materialFileNames.size() == 2 * fused);
    REQUIRE(params.plasticityFileNames.size() == 2 * fused);
    for (std::size_t i = 0; i < 2 * fused; ++i) {
      CHECK(params.materialFileNames[i] == (i < fused ? "mat.yaml" : "mat-2.yaml"));
    }
    // a simulation without a plasticity file of its own takes the plasticity from its material
    for (std::size_t i = 0; i + 1 < 2 * fused; ++i) {
      CHECK(params.plasticityFileNames[i] == params.materialFileNames[i]);
    }
    CHECK(params.plasticityFileNames.back() == "plasticity.yaml");
  }

  SUBCASE("a boundary file per simulation") {
    const YAML::Node node = YAML::Load(R"(
      equations:
        materialfilename: mat.yaml
        boundaryfilename: boundary.yaml
        boundaryfilename2: boundary-2.yaml
        simcount: 3
        freqcentral: 1
        freqratio: 1
    )");
    ParameterReader reader(node, "", false);
    const auto params = readModelParameters(&reader, readRunConfigs(&reader));

    CHECK(params.hasBoundaryFile);
    REQUIRE(params.boundaryFileNames.size() == 3);
    CHECK(params.boundaryFileNames[0] == "boundary.yaml");
    // the file of the first simulation stands in for a missing one
    CHECK(params.boundaryFileNames[1] == "boundary.yaml");
    CHECK(params.boundaryFileNames[2] == "boundary-2.yaml");
  }

  SUBCASE("a boundary file for a later simulation only") {
    const YAML::Node node = YAML::Load(R"(
      equations:
        materialfilename: mat.yaml
        boundaryfilename1: boundary.yaml
        simcount: 2
        freqcentral: 1
        freqratio: 1
    )");
    ParameterReader reader(node, "", false);
    const auto params = readModelParameters(&reader, readRunConfigs(&reader));

    CHECK(params.hasBoundaryFile);
    REQUIRE(params.boundaryFileNames.size() == 2);
    CHECK(params.boundaryFileNames[0].empty());
    CHECK(params.boundaryFileNames[1] == "boundary.yaml");
  }
}

TEST_CASE("SimulationFiles" * doctest::test_suite("initializer")) {
  const SimulationFiles files({"a.yaml", "b.yaml", "a.yaml", "c.yaml", "b.yaml"});

  REQUIRE(files.files.size() == 3);
  CHECK(files.files[0] == "a.yaml");
  CHECK(files.files[1] == "b.yaml");
  CHECK(files.files[2] == "c.yaml");
  CHECK(files.fileOfSimulation == std::vector<std::size_t>{0, 1, 0, 2, 1});
}

} // namespace seissol::unit_test
