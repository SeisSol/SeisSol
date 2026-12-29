// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_DATA_RANGELIST_H_
#define SEISSOL_SRC_CORE_DATA_RANGELIST_H_

#include "Core/Common/SegmentMap.h"

#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace YAML {
class Node;
} // namespace YAML

namespace seissol {

/// A range of numbers. Its bounds are inclusive; it is open where it has none.
struct NumberRange {
  std::optional<std::int64_t> lower;
  std::optional<std::int64_t> upper;
};

/// The ranges that a YAML value lists: a comma-separated list of numbers and ranges, such as
/// "1, 3-5, 65-", or a sequence of such lists.
std::vector<NumberRange> rangesOf(const YAML::Node& value);

/// The text of such a value, for the log.
std::string rangeText(const YAML::Node& value);

/// Gives all numbers in `ranges` the value `value` in `map`. The run ends if the map cannot have
/// one of their bounds as a key.
template <typename KeyT, typename ValueT>
void addRanges(SegmentMap<KeyT, ValueT>& map,
               const std::vector<NumberRange>& ranges,
               const ValueT& value) {
  const auto bound = [](const std::optional<std::int64_t>& number) -> std::optional<KeyT> {
    if (!number.has_value()) {
      return std::nullopt;
    }
    if (!std::in_range<KeyT>(number.value())) {
      logError() << "The number" << number.value() << "is too large.";
    }
    return static_cast<KeyT>(number.value());
  };
  for (const auto& range : ranges) {
    map.addRange(bound(range.lower), bound(range.upper), value);
  }
}

} // namespace seissol

#endif // SEISSOL_SRC_CORE_DATA_RANGELIST_H_
