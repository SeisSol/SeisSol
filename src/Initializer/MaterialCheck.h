// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_INITIALIZER_MATERIALCHECK_H_
#define SEISSOL_SRC_INITIALIZER_MATERIALCHECK_H_

#include "Model/MaterialType.h"
#include "Reader/Scripting/DataTable.h"

#include <algorithm>
#include <cstddef>
#include <sstream>
#include <string>
#include <vector>

namespace seissol::expr {
class Program;
} // namespace seissol::expr

namespace seissol::initializer {

/// Adds the conditions of a run on a material of the type `type` (Material::violatedCondition()) to
/// `program`, whose outputs are its parameters by the names of a material file: as checks after its
/// own, each by the text of its condition. Gives whether those are all: that every wave in an
/// anisotropic material has a real speed is none a program can state.
bool addConditions(expr::Program& program, model::MaterialType type);

/// What is wrong with `materials`, those the file `fileName` gave at the points of `table`, or the
/// averages over `pointsPerMaterial` of its points each: the first one that does not meet the
/// conditions on its parameters (Material::violatedCondition()), where it is, and how many of them
/// there are. Empty if all meet the conditions.
template <typename MaterialT>
std::string describeViolation(const std::vector<MaterialT>& materials,
                              const reader::scripting::DataTable& table,
                              const std::string& fileName,
                              std::size_t pointsPerMaterial = 1) {
  std::size_t first = materials.size();
  std::size_t count = 0;
#pragma omp parallel for schedule(static) reduction(min : first) reduction(+ : count)
  for (std::size_t i = 0; i < materials.size(); ++i) {
    if (!materials[i].violatedCondition().empty()) {
      first = std::min(first, i);
      ++count;
    }
  }
  if (count == 0) {
    return {};
  }

  const bool averaged = pointsPerMaterial > 1;
  const auto& material = materials[first];
  std::ostringstream text;
  // a coordinate of a projected system to a centimeter at least
  text.precision(10);
  text << "The material file " << fileName << " gives no valid " << MaterialT::Text << " material";
  const char* separator = averaged ? " on average over the cell with the point " : " at ";
  for (const auto& entry : table.dataEntries()) {
    if (entry.direction == reader::scripting::Direction::In && entry.name != "sim") {
      text << separator << entry.name << " = "
           << entry.getValueAs<double>(first * pointsPerMaterial);
      separator = ", ";
    }
  }
  text << ": " << material.violatedCondition() << " does not hold";
  separator = " for ";
  for (const auto& parameter : MaterialT::ParameterList) {
    text << separator << parameter.first << " = " << material.*parameter.second;
    separator = ", ";
  }
  if constexpr (requires { MaterialT::OptionalParameterMap; }) {
    for (const auto& parameter : MaterialT::OptionalParameterMap) {
      text << separator << parameter.first << " = " << material.*parameter.second;
    }
  }
  text << ". " << count << " of the " << materials.size() << (averaged ? " cells" : " points")
       << " of this rank have no valid material.";
  return text.str();
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_MATERIALCHECK_H_
