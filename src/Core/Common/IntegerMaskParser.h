// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_COMMON_INTEGERMASKPARSER_H_
#define SEISSOL_SRC_CORE_COMMON_INTEGERMASKPARSER_H_

#include <optional>
#include <string>
#include <vector>

namespace seissol {
/// Turns a text such as `4,0-2,{3,7}` into lists of numbers, one list per entry: an entry is a
/// number, a range (its ends included), or several numbers in braces. The environment variable
/// SEISSOL_FREE_CPUS_MASK gives the free CPUs of each process of a node like this.
class IntegerMaskParser {
  public:
  using MaskType = std::vector<std::vector<int>>;
  /// The entries of `mask` up to the first one that it cannot read, which it does not report;
  /// nothing if there are none.
  static auto parse(const std::string& mask) -> std::optional<MaskType>;

  private:
  using OptionalIntVectorType = std::optional<std::vector<int>>;
  static auto parseIntRange(const std::string& str) -> OptionalIntVectorType;
  static auto parseIntList(const std::string& str) -> OptionalIntVectorType;
};
} // namespace seissol

#endif // SEISSOL_SRC_CORE_COMMON_INTEGERMASKPARSER_H_
