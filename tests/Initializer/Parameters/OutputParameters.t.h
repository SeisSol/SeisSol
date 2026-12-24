// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/ConfigLayout.h"
#include "Common/ConfigRegistry.h"
#include "Initializer/Parameters/OutputParameters.h"
#include "Initializer/Parameters/ParameterReader.h"

#include <cstddef>
#include <numeric>
#include <string>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {
using namespace seissol::initializer::parameters;

TEST_CASE("readOutputParameters: without a time series setting, the format of an output decides" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK_FALSE(params.waveFieldParameters.timeSeries.has_value());
  CHECK_FALSE(params.freeSurfaceParameters.timeSeries.has_value());
  CHECK_FALSE(params.elementwiseParameters.timeSeries.has_value());
}

TEST_CASE("readOutputParameters: epochs end at the outputs only by default" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.epochInterval == 0.0);
}

TEST_CASE("readOutputParameters: an epoch interval of its own" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      epochinterval: 0.25
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.epochInterval == 0.25);
}

TEST_CASE("readOutputParameters: one setting reaches every mesh output" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputtimeseries: 'monolith'
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.waveFieldParameters.timeSeries == TimeSeriesMode::Monolith);
  CHECK(params.freeSurfaceParameters.timeSeries == TimeSeriesMode::Monolith);
  CHECK(params.elementwiseParameters.timeSeries == TimeSeriesMode::Monolith);
}

TEST_CASE("readOutputParameters: an output keeps its own setting" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputtimeseries: 'incremental'
      wavefieldtimeseries: 'monolith'
      surfacetimeseries: 'snapshot'
    elementwise:
      timeseries: 'monolith'
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.waveFieldParameters.timeSeries == TimeSeriesMode::Monolith);
  CHECK(params.freeSurfaceParameters.timeSeries == TimeSeriesMode::Snapshot);
  CHECK(params.elementwiseParameters.timeSeries == TimeSeriesMode::Monolith);
}

TEST_CASE("readOutputParameters: the fault output follows the shared setting" *
          doctest::test_suite("initializer")) {
  // The fault output reads its override from a section of its own, so the fallback has to travel
  // there as well as to the two that sit next to the shared field.
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputtimeseries: 'incremental'
    elementwise:
      vtkorder: 2
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.elementwiseParameters.timeSeries == TimeSeriesMode::Incremental);
}

TEST_CASE("readOutputParameters: each mesh output lists further times of its own" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      wavefieldextratimes: '0.5 2'
      surfaceextratimes: 1.25
    elementwise:
      extratimes: '3 4.5'
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.waveFieldParameters.extraTimes == std::vector<double>{0.5, 2});
  CHECK(params.freeSurfaceParameters.extraTimes == std::vector<double>{1.25});
  CHECK(params.elementwiseParameters.extraTimes == std::vector<double>{3, 4.5});
}

TEST_CASE("readOutputParameters: the fault output lists further times" *
          doctest::test_suite("initializer")) {
  const auto extraTimes = [](const std::string& elementwise) {
    const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
)" + elementwise);
    ParameterReader reader(node, "", false);
    return readOutputParameters(&reader, {defaultConfig()}).elementwiseParameters.extraTimes;
  };

  CHECK(extraTimes("").empty());
  CHECK(extraTimes("    elementwise:\n      extratimes: 1.25\n") == std::vector<double>{1.25});
  CHECK(extraTimes("    elementwise:\n      extratimes: '2.5 1e-1  4'\n") ==
        std::vector<double>{2.5, 0.1, 4});
  CHECK(extraTimes("    elementwise:\n      extratimes: '2.5;1; 4;'\n") ==
        std::vector<double>{2.5, 1, 4});
}

TEST_CASE("readOutputParameters: every configuration of the run masks its own quantities" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1 1 1 1 1 1 1 1 1'
      integrationmask: '0 1'
  )");
  ParameterReader reader(node, "", false);
  std::vector<ConfigId> configs(builtConfigCount());
  std::iota(configs.begin(), configs.end(), 0);
  const auto params = readOutputParameters(&reader, configs);

  for (const auto config : configs) {
    const auto& layout = configLayout(config);
    const auto& outputMask = params.waveFieldParameters.outputMask.at(config);
    const auto& integrationMask = params.waveFieldParameters.integrationMask.at(config);
    const auto& surfaceMask = params.freeSurfaceParameters.outputMask.at(config);
    REQUIRE(outputMask.size() == layout.numQuantities);
    REQUIRE(integrationMask.size() == layout.numQuantities);
    REQUIRE(surfaceMask.size() == layout.numQuantities);
    for (std::size_t quantity = 0; quantity < layout.numQuantities; ++quantity) {
      CHECK(outputMask[quantity] == (quantity < 9));
      CHECK(integrationMask[quantity] == (quantity == 1));
      // the free surface writes the velocities by default
      CHECK(surfaceMask[quantity] ==
            (quantity >= layout.velocityOffset && quantity < layout.velocityOffset + 3));
    }
  }
}

TEST_CASE("readOutputParameters: the receivers and the checkpoints are on where their parameters "
          "say what to write" *
          doctest::test_suite("initializer")) {
  SUBCASE("neither of them without their parameters") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'out'
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK_FALSE(params.receiverParameters.enabled);
    CHECK_FALSE(params.checkpointParameters.enabled);
  }

  SUBCASE("the receivers with their points, the checkpoints with their interval") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'out'
        ioutputmask: '1'
        rfilename: 'receivers.dat'
        checkpointinterval: 0.5
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.receiverParameters.enabled);
    CHECK(params.checkpointParameters.enabled);
    CHECK(params.checkpointParameters.interval == 0.5);
  }

  SUBCASE("both of them switched off in spite of their parameters") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'out'
        ioutputmask: '1'
        receiveroutput: 0
        rfilename: 'receivers.dat'
        checkpoint: 0
        checkpointinterval: 0.5
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK_FALSE(params.receiverParameters.enabled);
    CHECK_FALSE(params.checkpointParameters.enabled);
  }
}

TEST_CASE("readOutputParameters: the directory and the name of the outputs" *
          doctest::test_suite("initializer")) {
  SUBCASE("from outdir and outname") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outdir: 'runs/strong-16'
        outname: 'data'
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath == "runs/strong-16");
    CHECK(params.outputName == "data");
    CHECK_FALSE(params.outputDirPerSim);
  }

  SUBCASE("from the prefix in outputfile") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'runs/strong-16/data'
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath == "runs/strong-16");
    CHECK(params.outputName == "data");
  }

  SUBCASE("in the working directory, from a prefix without a directory") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'data'
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath.empty());
    CHECK(params.outputName == "data");
  }

  SUBCASE("outdir in place of the directory of outputfile") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'runs/strong-16/data'
        outdir: 'runs/strong-32'
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath == "runs/strong-32");
    CHECK(params.outputName == "data");
  }

  SUBCASE("outname in place of the name of outputfile") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'runs/strong-16/data'
        outname: 'other'
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath == "runs/strong-16");
    CHECK(params.outputName == "other");
  }

  SUBCASE("outname alone, in the working directory") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outname: 'data'
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath.empty());
    CHECK(params.outputName == "data");
  }

  SUBCASE("outdir and outname before outputfile") {
    const YAML::Node node = YAML::Load(R"(
      output:
        outputfile: 'elsewhere/other'
        outdir: 'runs'
        outname: 'data'
        outsimdir: 1
        receiveroutput: 0
        ioutputmask: '1'
    )");
    ParameterReader reader(node, "", false);
    const auto params = readOutputParameters(&reader, {defaultConfig()});

    CHECK(params.outputPath == "runs");
    CHECK(params.outputName == "data");
    CHECK(params.outputDirPerSim);
  }
}

TEST_CASE("readOutputParameters: the wave field output lists the groups it writes" *
          doctest::test_suite("initializer")) {
  // one text, as the converter of the parameter file makes of OutputGroups = 1 2
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputgroups: 1 2
  )");
  ParameterReader reader(node, "", false);
  const auto groups = readOutputParameters(&reader, {defaultConfig()}).waveFieldParameters.groups;

  CHECK(groups.size() == 2);
  CHECK(groups.contains(1));
  CHECK(groups.contains(2));
}

TEST_CASE("readOutputParameters: the wave field output writes all groups by default" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
  )");
  ParameterReader reader(node, "", false);
  const auto params = readOutputParameters(&reader, {defaultConfig()});

  CHECK(params.waveFieldParameters.groups.empty());
}

TEST_CASE("readOutputParameters: a zero is a bound of the wave field output as any other" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputregionbounds: -5e3 5e3 -10e3 10e3 -8e3 0e0
  )");
  ParameterReader reader(node, "", false);
  const auto bounds = readOutputParameters(&reader, {defaultConfig()}).waveFieldParameters.bounds;

  CHECK(bounds.enabled);
  CHECK(bounds.contains(0, 0, -1e3));
  CHECK_FALSE(bounds.contains(0, 0, 1e3));
}

TEST_CASE("readOutputParameters: six zeros, the default, do not bound the wave field output" *
          doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
  )");
  ParameterReader reader(node, "", false);
  const auto bounds = readOutputParameters(&reader, {defaultConfig()}).waveFieldParameters.bounds;

  CHECK_FALSE(bounds.enabled);
  CHECK(bounds.contains(0, 0, 1e3));
}

} // namespace seissol::unit_test
