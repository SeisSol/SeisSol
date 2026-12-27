// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Initializer/Parameters/OutputParameters.h"
#include "Initializer/Parameters/ParameterReader.h"
#include "TestHelper.h"

#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

TEST_CASE("Output parameters take a zero as a bound of the wave field output as any other") {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputregionbounds: -5e3 5e3 -10e3 10e3 -8e3 0e0
  )");
  initializer::parameters::ParameterReader reader(node, "", false);
  const auto bounds =
      initializer::parameters::readOutputParameters(&reader).waveFieldParameters.bounds;

  CHECK(bounds.enabled);
  CHECK(bounds.contains(0, 0, -1e3));
  CHECK_FALSE(bounds.contains(0, 0, 1e3));
}

TEST_CASE("Output parameters do not bound the wave field output by six zeros, the default") {
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
  )");
  initializer::parameters::ParameterReader reader(node, "", false);
  const auto bounds =
      initializer::parameters::readOutputParameters(&reader).waveFieldParameters.bounds;

  CHECK_FALSE(bounds.enabled);
  CHECK(bounds.contains(0, 0, 1e3));
}

TEST_CASE("Output parameters list the groups that the wave field output writes") {
  // one text, as the converter of the parameter file makes of OutputGroups = 1 2
  const YAML::Node node = YAML::Load(R"(
    output:
      outputfile: 'out'
      receiveroutput: 0
      ioutputmask: '1'
      outputgroups: 1 2
  )");
  initializer::parameters::ParameterReader reader(node, "", false);
  const auto groups =
      initializer::parameters::readOutputParameters(&reader).waveFieldParameters.groups;

  CHECK(groups.size() == 2);
  CHECK(groups.count(1) == 1);
  CHECK(groups.count(2) == 1);
}

} // namespace seissol::unit_test
