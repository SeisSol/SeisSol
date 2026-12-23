// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RunConfigs.h"

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Typedefs.h"

#include <algorithm>
#include <cstdint>
#include <vector>

namespace seissol::initializer::parameters {

ConfigId RunConfigs::configOfGroup(int group) const {
  const auto found = groupConfigs.find(group);
  return found == groupConfigs.end() ? config : found->second;
}

ConfigId RunConfigs::configOfCell(int group, std::uint8_t variant) const {
  const auto chosen = configOfGroup(group);
  // a companion chosen for the group is the least its cells compute in
  const auto least = static_cast<std::uint8_t>(configValue(chosen).variant);
  return variantConfig(baseConfig(chosen),
                       static_cast<OperatorVariant>(std::max<std::uint8_t>(variant, least)));
}

std::vector<ConfigId> RunConfigs::configsWithCompanions() const {
  auto result = configs();
  const auto add = [&](ConfigId id) {
    if (std::ranges::find(result, id) == result.end()) {
      result.push_back(id);
    }
  };
  // what configOfCell gives for the variants a cell of each of them may need
  for (const auto chosen : configs()) {
    const auto base = baseConfig(chosen);
    for (auto variant = static_cast<std::uint8_t>(configValue(chosen).variant);
         variant <= static_cast<std::uint8_t>(OperatorVariant::Curved);
         ++variant) {
      add(variantConfig(base, static_cast<OperatorVariant>(variant)));
    }
  }
  return result;
}

std::vector<ConfigId> RunConfigs::configs() const {
  std::vector<ConfigId> ofGroups;
  ofGroups.reserve(groupConfigs.size());
  for (const auto& [group, groupConfig] : groupConfigs) {
    ofGroups.push_back(groupConfig);
  }
  std::ranges::sort(ofGroups);
  std::vector<ConfigId> result{config};
  for (const auto groupConfig : ofGroups) {
    if (std::ranges::find(result, groupConfig) == result.end()) {
      result.push_back(groupConfig);
    }
  }
  return result;
}

} // namespace seissol::initializer::parameters
