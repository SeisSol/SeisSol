// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RangeList.h"

#include <charconv>
#include <cstdint>
#include <optional>
#include <string>
#include <system_error>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol {

namespace {

/// The number that `text` names in the list `list`; none if it is empty.
std::optional<std::int64_t> numberOf(const std::string& text, const std::string& list) {
  if (text.empty()) {
    return {};
  }
  std::int64_t number{};
  const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), number);
  if (error != std::errc() || end != text.data() + text.size()) {
    logError() << "The list" << list << "of numbers and ranges has" << text
               << "where there should be a number.";
  }
  return number;
}

/// Adds the ranges that `list` holds to `ranges`, e.g. "40-41, 44, 65-".
void addRangesOfList(const std::string& list, std::vector<NumberRange>& ranges) {
  auto parts = utils::StringUtils::split(list, ',');
  if (utils::StringUtils::endsWith(list, ",")) {
    // FIXME: the StringUtils::split does not consider TRAILING ','s in this case.
    parts.emplace_back();
  }

  for (auto& part : parts) {
    utils::StringUtils::trim(part);
    auto ends = utils::StringUtils::split(part, '-');
    if (utils::StringUtils::endsWith(part, "-")) {
      // FIXME: the StringUtils::split does not consider TRAILING '-'s in this case.
      ends.emplace_back();
    }
    for (auto& end : ends) {
      utils::StringUtils::trim(end);
    }
    if (ends.size() == 1 && !ends[0].empty()) {
      const auto number = numberOf(ends[0], list);
      ranges.push_back({.lower = number, .upper = number});
    } else if (ends.size() == 2) {
      ranges.push_back({.lower = numberOf(ends[0], list), .upper = numberOf(ends[1], list)});
    } else {
      logError() << "The list" << list << "of numbers and ranges has" << part
                 << "where there should be a number, or a range such as 3-5, 3- or -5.";
    }
  }
}

} // namespace

std::vector<NumberRange> rangesOf(const YAML::Node& value) {
  std::vector<NumberRange> ranges;
  if (value.IsSequence()) {
    for (const auto& list : value) {
      addRangesOfList(list.as<std::string>(), ranges);
    }
  } else {
    addRangesOfList(value.as<std::string>(), ranges);
  }
  return ranges;
}

std::string rangeText(const YAML::Node& value) {
  if (!value.IsSequence()) {
    return value.as<std::string>();
  }
  std::string text;
  for (const auto& list : value) {
    text += (text.empty() ? "" : ", ") + list.as<std::string>();
  }
  return text;
}

} // namespace seissol
