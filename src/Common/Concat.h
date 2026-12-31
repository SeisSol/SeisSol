// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_COMMON_CONCAT_H_
#define SEISSOL_SRC_COMMON_CONCAT_H_

#include <cstddef>
#include <initializer_list>
#include <string>
#include <string_view>

namespace seissol {

/// The texts `parts`, one after the other: a sum of strings makes one string per sign, this one.
inline std::string concat(std::initializer_list<std::string_view> parts) {
  std::size_t size = 0;
  for (const auto part : parts) {
    size += part.size();
  }
  std::string text;
  text.reserve(size);
  for (const auto part : parts) {
    text += part;
  }
  return text;
}

} // namespace seissol

#endif // SEISSOL_SRC_COMMON_CONCAT_H_
