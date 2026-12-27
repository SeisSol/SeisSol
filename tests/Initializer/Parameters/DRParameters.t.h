// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Initializer/Parameters/DRParameters.h"
#include "Initializer/Parameters/ParameterReader.h"
#include "TestHelper.h"

#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

TEST_CASE("Dynamic rupture parameters take thermal pressurization with rate and state") {
  for (const int law : {3, 4, 7, 103}) {
    CAPTURE(law);
    YAML::Node node = YAML::Load(R"(
      dynamicrupture:
        modelfilename: fault.yaml
        rs_f0: 0.6
        rs_b: 0.012
        rs_sr0: 1.0e-6
        rs_muw: 0.2
        rs_inisliprate1: 1.0e-16
        rs_inisliprate2: 0.0
        thermalpress: 1
        tp_initemp: 483.15
        tp_inipressure: -80.0e6
        tp_thermaldiffusivity: 1.0e-6
        tp_heatcapacity: 2.7e6
        tp_undrainedtpresponse: 0.1e6
    )");
    node["dynamicrupture"]["fl"] = law;
    initializer::parameters::ParameterReader reader(node, "", false);
    const auto params = initializer::parameters::readDRParameters(&reader);

    CHECK(params.isDynamicRuptureEnabled);
    CHECK(params.isThermalPressureOn);
    CHECK(params.initialPressure == doctest::Approx(-80.0e6));
    CHECK(params.thermalDiffusivity == doctest::Approx(1.0e-6));
  }
}

TEST_CASE("Dynamic rupture parameters take the fault files of single simulations") {
  const auto read = [](const std::string& text) {
    const YAML::Node node = YAML::Load(text);
    initializer::parameters::ParameterReader reader(node, "", false);
    return initializer::parameters::readDRParameters(&reader);
  };
  SUBCASE("one for all") {
    const auto params = read(R"(
      dynamicrupture:
        modelfilename: all.yaml
    )");
    CHECK(params.isDynamicRuptureEnabled);
    CHECK(params.faultFileNames[0] == "all.yaml");
  }
  SUBCASE("one of its own") {
    const auto params = read(R"(
      dynamicrupture:
        modelfilename0: first.yaml
    )");
    CHECK(params.isDynamicRuptureEnabled);
    CHECK(params.faultFileNames[0] == "first.yaml");
  }
  SUBCASE("an empty name is no file") {
    const auto params = read(R"(
      dynamicrupture:
        modelfilename: ''
        modelfilename0: ''
    )");
    CHECK_FALSE(params.isDynamicRuptureEnabled);
    CHECK_FALSE(params.faultFileNames[0].has_value());
  }
}

TEST_CASE("Dynamic rupture parameters need no thermal pressurization without a fault") {
  // Slip weakening takes no thermal pressurization, which is an error if there is a fault. Without
  // a fault file there is none, and the parameters of the pressurization are not asked for either.
  const YAML::Node node = YAML::Load(R"(
    dynamicrupture:
      fl: 16
      thermalpress: 1
  )");
  initializer::parameters::ParameterReader reader(node, "", false);
  const auto params = initializer::parameters::readDRParameters(&reader);

  CHECK_FALSE(params.isDynamicRuptureEnabled);
  CHECK_FALSE(params.isThermalPressureOn);
}

TEST_CASE("Dynamic rupture parameters take a choice of the state resampling") {
  using initializer::parameters::StateResampling;
  const auto resampling = [](const std::string& entry) {
    const YAML::Node node =
        YAML::Load("dynamicrupture:\n  fl: 16\n  modelfilename: fault.yaml\n" + entry);
    initializer::parameters::ParameterReader reader(node, "", false);
    return initializer::parameters::readDRParameters(&reader).stateResampling;
  };

  CHECK(resampling("") == StateResampling::Full);
  CHECK(resampling("  stateresampling: full\n") == StateResampling::Full);
  CHECK(resampling("  stateresampling: none\n") == StateResampling::None);
  CHECK(resampling("  stateresampling: None\n") == StateResampling::None);
}

} // namespace seissol::unit_test
