// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigRegistry.h"
#include "Core/Data/ParameterReader.h"
#include "Simulation/Parameters/FluxParameters.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <optional>
#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {
using namespace seissol::initializer::parameters;

// the parameters of the wave propagation with the fields `flux` in the section of the equations
inline WavePropagationParameters readFluxes(const std::string& flux) {
  const YAML::Node node = YAML::Load(R"(
    equations:
      materialfilename: mat.yaml
      freqcentral: 1
      freqratio: 1
)" + flux);
  ParameterReader reader(node, "", false);
  return readWavePropagationParameters(&reader, readRunConfigs(&reader));
}

TEST_CASE("readWavePropagationParameters: the Godunov flux is the default" *
          doctest::test_suite("initializer")) {
  const auto params = readFluxes("");
  CHECK(params.flux == FluxSetting{});
  CHECK(params.fluxNearFault == FluxSetting{});
  CHECK(params.flux.flux == NumericalFlux::Godunov);
  CHECK(params.flux.damping == std::array<double, 6>{1, 1, 1, 1, 1, 1});
  CHECK(params.fluxRules.empty());
}

TEST_CASE("readWavePropagationParameters: the flux and the shares of its damping" *
          doctest::test_suite("initializer")) {
  const auto params = readFluxes(R"(
      numflux: upwind
      numfluxnearfault: godunov
      fluxdamping: 1 0.5 1 0
      fluxdampingnearfault: 1 1 1 0 0.25 0.75
)");
  // with four shares, the fluid takes the normal ones
  CHECK(params.flux ==
        FluxSetting{.flux = NumericalFlux::Godunov, .damping = {1, 0.5, 1, 0, 1, 1}});
  CHECK(params.fluxNearFault ==
        FluxSetting{.flux = NumericalFlux::Godunov, .damping = {1, 1, 1, 0, 0.25, 0.75}});
}

TEST_CASE("readWavePropagationParameters: a preset sets the parts of its flux" *
          doctest::test_suite("initializer")) {
  const auto params = readFluxes(R"(
      numfluxnearfault: godunov-shearcentered
)");
  CHECK(params.flux.flux == NumericalFlux::Godunov);
  CHECK(params.fluxNearFault.flux == NumericalFlux::Mixed);
  CHECK(params.fluxNearFault.gpart == 1.0);
  CHECK(params.fluxNearFault.rpart == doctest::Approx(0.1));
  CHECK(params.fluxNearFault.damping == std::array<double, 6>{1, 1, 1, 0, 1, 1});
}

TEST_CASE("parseFaceFluxRules: the entries of a face map with a flux" *
          doctest::test_suite("initializer")) {
  const auto rules = parseFaceFluxRules(YAML::Load(R"(
        regular:
            - 0, 6
            - tags: 100-110
              numflux: godunov-shearcentered
            - groups: 2, 5-
              numfluxnearfault: mixed
              fluxgpartnearfault: 0.5
              fluxdampingnearfault: 1 1 1 0.5
            - tags: [120, 130-139]
            - tags: 140
              groups: 3
              fluxdamping: 1 0 1 1
        dynamicRupture:
            - 3
            - tags: 65-99
    )"));

  // the entries that give a flux are its rules, in their order; tags alone are none
  REQUIRE(rules.size() == 3);

  CHECK(rules[0].name == "the entry 2 of regular in the face map, tags 100-110");
  CHECK(rules[0].tags.has_value());
  CHECK_FALSE(rules[0].groups.has_value());
  CHECK(rules[0].flux ==
        FluxSetting{
            .flux = NumericalFlux::Mixed, .gpart = 1, .rpart = 0.1, .damping = {1, 1, 1, 0, 1, 1}});
  CHECK_FALSE(rules[0].fluxNearFault.has_value());
  CHECK(rules[0].selects(100, 0, 0));
  CHECK(rules[0].selects(110, 7, 8));
  CHECK_FALSE(rules[0].selects(111, 0, 0));

  CHECK_FALSE(rules[1].tags.has_value());
  CHECK_FALSE(rules[1].flux.has_value());
  CHECK(rules[1].fluxNearFault == FluxSetting{.flux = NumericalFlux::Mixed,
                                              .gpart = 0.5,
                                              .rpart = 0,
                                              .damping = {1, 1, 1, 0.5, 1, 1}});
  // a cell of one of the groups on either side
  CHECK(rules[1].selects(0, 2, 1));
  CHECK(rules[1].selects(0, 1, 7));
  CHECK_FALSE(rules[1].selects(0, 1, 3));

  CHECK(rules[2].flux ==
        FluxSetting{.flux = NumericalFlux::Godunov, .damping = {1, 0, 1, 1, 1, 1}});
  CHECK(rules[2].selects(140, 3, 1));
  CHECK_FALSE(rules[2].selects(140, 1, 1));
  CHECK_FALSE(rules[2].selects(0, 3, 3));
}

TEST_CASE("readFaceFluxRules: no rules without a face map" * doctest::test_suite("initializer")) {
  CHECK(readFaceFluxRules(std::nullopt).empty());
}

TEST_CASE("The shares of a flux" * doctest::test_suite("initializer")) {
  const auto check = [](const FluxSetting& setting, double godunovShare, double rusanovFactor) {
    CAPTURE(setting.describe());
    CHECK(setting.godunovShare() == godunovShare);
    CHECK(setting.rusanovFactor() == rusanovFactor);
  };
  // only the mixed flux takes its shares from the parameters
  check(FluxSetting{.flux = NumericalFlux::Godunov, .gpart = 0.25, .rpart = 0.5}, 1, 0);
  check(FluxSetting{.flux = NumericalFlux::Rusanov, .gpart = 0.25, .rpart = 0.5}, 0, 1);
  check(FluxSetting{.flux = NumericalFlux::Centered, .gpart = 0.25, .rpart = 0.5}, 0, 0);
  check(FluxSetting{.flux = NumericalFlux::Mixed, .gpart = 0.25, .rpart = 0.5}, 0.25, 0.5);
}

TEST_CASE("A flux describes its parts" * doctest::test_suite("initializer")) {
  CHECK(FluxSetting{.flux = NumericalFlux::Godunov}.describe() == "Godunov flux");
  CHECK(FluxSetting{.flux = NumericalFlux::Godunov, .damping = {1, 1, 1, 0, 1, 1}}.describe() ==
        "Godunov flux (shares of the damping 1 1 1 0 1 1)");
  CHECK(FluxSetting{.flux = NumericalFlux::Rusanov}.describe() == "Rusanov flux");
  CHECK(FluxSetting{.flux = NumericalFlux::Centered}.describe() == "centered flux");
  CHECK(FluxSetting{.flux = NumericalFlux::Mixed, .gpart = 0.5}.describe() ==
        "0.5 x Godunov flux + 0.5 x centered flux");
  CHECK(FluxSetting{
            .flux = NumericalFlux::Mixed, .gpart = 1, .rpart = 0.1, .damping = {1, 1, 1, 0, 1, 1}}
            .describe() ==
        "1 x Godunov flux (shares of the damping 1 1 1 0 1 1) + 0.1 x damping of the Rusanov flux");
  CHECK(FluxSetting{.flux = NumericalFlux::Mixed, .rpart = 0.5}.describe() ==
        "1 x centered flux + 0.5 x damping of the Rusanov flux");
}

TEST_CASE("The first rule of the face map that sets a flux for a face decides it" *
          doctest::test_suite("initializer")) {
  WavePropagationParameters params;
  params.fluxNearFault = FluxSetting{.flux = NumericalFlux::Mixed, .gpart = 1.0, .rpart = 0.1};

  const FluxSetting centered{.flux = NumericalFlux::Centered};
  const FluxSetting rusanov{.flux = NumericalFlux::Rusanov};

  FaceFluxRule byTag;
  byTag.tags.emplace();
  byTag.tags->addRange(100, 110, true);
  byTag.flux = centered;

  FaceFluxRule byGroup;
  byGroup.groups.emplace();
  byGroup.groups->addEntry(2, true);
  byGroup.flux = rusanov;
  byGroup.fluxNearFault = rusanov;

  params.fluxRules = {byTag, byGroup};

  // the parameter file, where no rule selects the face
  CHECK(params.fluxOf(0, 1, 1, false) == params.flux);
  CHECK(params.fluxOf(0, 1, 1, true) == params.fluxNearFault);
  CHECK_FALSE(params.fluxRuleOf(0, 1, 1, false).has_value());

  // the first rule in the order of the face map
  CHECK(params.fluxRuleOf(105, 2, 1, false) == 0);
  CHECK(params.fluxOf(105, 2, 1, false) == centered);
  // the first rule sets no flux near the fault, the second does
  CHECK(params.fluxRuleOf(105, 2, 1, true) == 1);
  CHECK(params.fluxOf(105, 2, 1, true) == rusanov);
  // the group on either side
  CHECK(params.fluxOf(0, 1, 2, false) == rusanov);
  CHECK(params.fluxOf(0, 2, 1, true) == rusanov);
  // a tag of the first rule near the fault, without a group of the second
  CHECK(params.fluxOf(105, 1, 1, true) == params.fluxNearFault);
}

} // namespace seissol::unit_test
