// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "doctest.h"

#include "Common/Real.h"
#include "Config.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Initializer/Model/BoundaryMappings.h"
#include "Numerical/Functions.h"
#include "Numerical/Projection.h"
#include "Solver/MultipleSimulations.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <algorithm>
#include <cstddef>
#include <limits>

namespace seissol::unit_test {

// The values at the nodes of a boundary face go through the generated MV2nTo2m to the coefficients
// of the face basis. So with its functions at the nodes, this matrix gives the unit matrix,
// whichever layout the configuration has for the generated nodes2D and MV2nTo2m.
TEST_CASE_TEMPLATE("The reference nodes of a boundary face are the nodes of the face basis",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  const auto nodalToModal =
      nodal::init::MV2nTo2m<Cfg>::view::create(nodal::init::MV2nTo2m<Cfg>::Values);
  const auto indices = numerical::projection::modalIndices<2>(Cfg::ConvergenceOrder);
  const std::size_t nodeCount = nodal::tensor::nodes2D<Cfg>::Shape[multisim::BasisDim<Cfg>];
  REQUIRE(nodeCount == indices.size());

  // what the code generator ships is stored in the precision of the configuration
  constexpr double Tolerance = std::max(1e-10, 1e3 * std::numeric_limits<Real<Cfg>>::epsilon());
  for (std::size_t row = 0; row < indices.size(); ++row) {
    for (std::size_t column = 0; column < indices.size(); ++column) {
      double sum = 0;
      for (std::size_t p = 0; p < nodeCount; ++p) {
        const auto node = initializer::referenceFaceNode<Cfg>(p);
        const auto entry = multisim::multisimTranspose<Cfg>(
            [&](std::size_t i, std::size_t j) {
              return nodalToModal.isInRange(i, j) ? static_cast<double>(nodalToModal(i, j)) : 0.0;
            },
            row,
            p);
        sum += entry * functions::dubinerP<2>(indices[column], {node[0], node[1]});
      }
      REQUIRE(sum == AbsApprox(row == column ? 1.0 : 0.0).epsilon(Tolerance));
    }
  }
}

} // namespace seissol::unit_test
