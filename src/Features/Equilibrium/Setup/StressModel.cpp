// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "StressModel.h"

#include "Core/Data/DataTable.h"

#include <cassert>
#include <cstddef>
#include <set>
#include <string>
#include <vector>

namespace seissol::equilibrium {

std::vector<std::string> missingStresses(const std::set<std::string>& supplied) {
  std::vector<std::string> missing;
  for (const auto* name : StressNames) {
    if (!supplied.contains(name)) {
      missing.emplace_back(name);
    }
  }
  return missing;
}

void bindStress(data::DataTable& table, std::vector<PointStress>& stress, bool withPressure) {
  assert(!stress.empty());
  constexpr std::size_t Stride = sizeof(PointStress) / sizeof(double);
  static_assert(Stride * sizeof(double) == sizeof(PointStress));
  for (std::size_t i = 0; i < StressNames.size(); ++i) {
    table.bindView<double>(StressNames[i], data::Direction::Out, stress[0].given.data(), Stride, i);
  }
  if (withPressure) {
    table.bindView<double>(PressureName, data::Direction::Out, &stress[0].pressure, Stride);
  }
}

} // namespace seissol::equilibrium
