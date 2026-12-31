// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYNODES_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYNODES_H_

#include "Core/Common/Constants.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "GeneratedCode/init.h"

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::initializer {

/// The nodes of the plasticity of the configuration `Cfg`, in reference coordinates.
template <typename Cfg>
std::vector<std::array<double, Cell::Dim>> plasticityNodes() {
  const auto nodes = init::vNodes<Cfg>::view::create(init::vNodes<Cfg>::Values);
  std::vector<std::array<double, Cell::Dim>> points(model::PlasticityData<Cfg>::PointCount);
  for (std::size_t i = 0; i < points.size(); ++i) {
    for (std::size_t j = 0; j < Cell::Dim; ++j) {
      if (nodes.isInRange(i, j)) {
        points[i][j] = nodes(i, j);
      }
    }
  }
  return points;
}

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYNODES_H_
