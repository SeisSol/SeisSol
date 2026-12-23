// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigRegistry.h"
#include "Core/Data/ParameterReader.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "Simulation/Parameters/LtsParameters.h"

#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

namespace ltsparameterstest {

inline initializer::parameters::TimeSteppingParameters
    timeSteppingOf(const std::string& discretization) {
  // with the band of the mechanisms, which a build with an anelastic configuration requires
  const YAML::Node node = YAML::Load(
      "{equations: {freqcentral: 0.5, freqratio: 100}, discretization: {clusteredlts: 1" +
      discretization + "}}");
  initializer::parameters::ParameterReader reader(node, "", false);
  return initializer::parameters::readTimeSteppingParameters(&reader, {defaultConfig()});
}

} // namespace ltsparameterstest

TEST_CASE("The rule for the time step" * doctest::test_suite("initializer")) {
  using initializer::parameters::CflRule;
  using ltsparameterstest::timeSteppingOf;

  SUBCASE("without a CFL number") {
    const auto parameters = timeSteppingOf("");
    CHECK(parameters.cflRule == CflRule::TraceConstant);
    CHECK(parameters.cfl == 0.5);
  }
  SUBCASE("with CFL") {
    const auto parameters = timeSteppingOf(", cfl: 0.4");
    CHECK(parameters.cflRule == CflRule::Insphere);
    CHECK(parameters.cfl == 0.4);
  }
  SUBCASE("with TraceCFL") {
    const auto parameters = timeSteppingOf(", tracecfl: 0.45");
    CHECK(parameters.cflRule == CflRule::TraceConstant);
    CHECK(parameters.cfl == 0.45);
  }
  SUBCASE("with both") {
    const auto parameters = timeSteppingOf(", cfl: 0.4, tracecfl: 0.45");
    CHECK(parameters.cflRule == CflRule::TraceConstant);
    CHECK(parameters.cfl == 0.45);
  }
}

} // namespace seissol::unit_test
