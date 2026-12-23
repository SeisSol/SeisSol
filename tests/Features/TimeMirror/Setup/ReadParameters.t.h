// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Data/ParameterReader.h"
#include "Features/TimeMirror/ITMParameters.h"
#include "Features/TimeMirror/Setup/ReadParameters.h"

#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {
using namespace seissol::initializer::parameters;

// ---------------------------------------------------------------------------
// ITMParameters defaults
// ---------------------------------------------------------------------------

TEST_CASE("readITMParameters defaults" * doctest::test_suite("initializer")) {
  // Provide an empty equations section → all defaults should apply
  const YAML::Node node = YAML::Load(R"(
    equations: {}
  )");
  ParameterReader reader(node, "", false);
  auto itm = readITMParameters(&reader);

  CHECK(itm.itmEnabled == false);
  CHECK(itm.itmStartingTime == doctest::Approx(0.0));
  CHECK(itm.itmDuration == doctest::Approx(0.0));
  CHECK(itm.itmVelocityScalingFactor == doctest::Approx(1.0));
  CHECK(itm.itmReflectionType == ReflectionType::BothWaves);
}

TEST_CASE("readITMParameters custom values" * doctest::test_suite("initializer")) {
  const YAML::Node node = YAML::Load(R"(
    equations:
      itmenable: 0
      itmstartingtime: 2.5
      itmtime: 5.0
      itmvelocityscalingfactor: 0.8
      itmreflectiontype: 3
  )");
  ParameterReader reader(node, "", false);
  auto itm = readITMParameters(&reader);

  // Even though values are provided, itmEnabled=false means they're marked unused
  // but still parsed. We can verify the parsing happened.
  CHECK(itm.itmEnabled == false);
  CHECK(itm.itmStartingTime == doctest::Approx(2.5));
  CHECK(itm.itmDuration == doctest::Approx(5.0));
  CHECK(itm.itmVelocityScalingFactor == doctest::Approx(0.8));
  CHECK(itm.itmReflectionType == ReflectionType::Pwave);
}

} // namespace seissol::unit_test
