// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Features/InitialConditions/Setup/ReadParameters.h"

#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {
using namespace seissol::initializer::parameters;

TEST_CASE("readInitializationParameters accepts the acoustic travelling wave with ITM" *
          doctest::test_suite("initializer")) {
  // spelled as in the documentation; the parser compares in lower case
  const YAML::Node node = YAML::Load(R"(
    inicondition:
      cictype: AcousticTravellingwithITM
      k: 6.283
  )");
  ParameterReader reader(node, "", false);
  // the configuration only gives the default of the amplitudes, which this test does not read
  const auto params = readInitializationParameters(&reader, RunConfigs{});

  CHECK(params.type == InitializationType::AcousticTravellingWithITM);
  CHECK(params.k == doctest::Approx(6.283));
}

} // namespace seissol::unit_test
