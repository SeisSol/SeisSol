// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_RANKLEVELING_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_RANKLEVELING_H_

#include <cstddef>
#include <vector>

namespace seissol::initializer::placement {

/// Cells of a rank next to another one, all of one kind (a time cluster and a configuration).
struct Layer {
  int from{0};
  int to{0};
  std::size_t kind{0};
  double weight{0};
};

/**
 * The indices of the layers that move for the costs of all ranks to be in proportion to their
 * shares; those between the ranks that exchange the most come first.
 *
 * What goes from rank to rank comes from a diffusion: of all flows between ranks that layers
 * connect which level the costs, those with the smallest sum of squares, each relative to the
 * weight of the layers between the two ranks. So a rank also passes on what it gets. A layer moves
 * as a whole, the heaviest first, if that brings the flow between its ranks closer to what it is to
 * be.
 */
std::vector<std::size_t> levelingLayers(const std::vector<double>& costs,
                                        const std::vector<double>& shares,
                                        const std::vector<Layer>& layers);

} // namespace seissol::initializer::placement

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_RANKLEVELING_H_
