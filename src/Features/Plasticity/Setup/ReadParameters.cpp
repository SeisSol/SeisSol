// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Data/ParameterReader.h"
#include "Features/Plasticity/PlasticityParameters.h"

#include <string>
#include <unordered_set>
#include <utils/logger.h>
#include <utils/stringutils.h>

namespace seissol::initializer::parameters {

PlasticityParameters readPlasticityParameters(ParameterReader* baseReader) {
  const PlasticityParameters defaults{};
  auto* reader = baseReader->readSubNode("equations");

  const bool plasticity = reader->readWithDefault("plasticity", defaults.enabled);

  const bool plasticityPointwise =
      reader->readWithDefault("plasticitypointwise", defaults.pointwise);

  const auto plasticityDisabledGroups = reader->readWithDefaultConverted(
      "plasticitydisabledgroups", defaults.disabledGroups, [](const std::string& text) {
        std::unordered_set<int> groups;
        for (const auto& group : utils::StringUtils::split(text, ',')) {
          groups.emplace(std::stoi(group));
        }
        return groups;
      });

  const double tv = reader->readWithDefault("tv", defaults.tv);

  const auto attenuationStrain = reader->readWithDefaultStringEnum<AttenuationStrain>(
      "attenuationstrain",
      defaults.attenuationStrain,
      {{"total", AttenuationStrain::Total}, {"elastic", AttenuationStrain::Elastic}});

  const double backboneExponent =
      reader->readWithDefault("backboneexponent", defaults.backboneExponent);
  const bool isBackbone = backboneExponent > 0 && backboneExponent <= 1;
  if (!isBackbone) {
    logError() << "The exponent of the backbone curve of soils (BackboneExponent) is"
               << backboneExponent << "but has to be larger than 0 and at most 1. With a larger one"
               << "the stress would decrease again at large strains.";
  }

  return PlasticityParameters{.enabled = plasticity,
                              .pointwise = plasticityPointwise,
                              .disabledGroups = plasticityDisabledGroups,
                              .tv = tv,
                              .attenuationStrain = attenuationStrain,
                              .backboneExponent = backboneExponent};
}

} // namespace seissol::initializer::parameters
