// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_CELLPATCHES_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_CELLPATCHES_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <vector>

namespace seissol::initializer::placement {

/// A cell of the smallest time cluster. Every rank knows all of them.
struct SmallCell {
  static constexpr auto NoCell = std::numeric_limits<std::uint64_t>::max();

  std::uint64_t id{NoCell};
  /// the cells behind its faces, of any cluster
  std::array<std::uint64_t, Cell::NumFaces> neighbors{NoCell, NoCell, NoCell, NoCell};
  double weight{0};
  ConfigId config{0};
  /// whether it has faces of dynamic rupture
  bool rupture{false};
  std::array<double, Cell::Dim> center{};
};

/// A cell of another time cluster next to one of the smallest cluster.
struct RingCell {
  std::uint64_t id{SmallCell::NoCell};
  double weight{0};
};

/// Cells of the smallest time cluster that go to one rank as a whole, with those around them.
struct Patch {
  /// the indices of its cells of the smallest cluster, and those of the cells around them
  std::vector<std::size_t> cells;
  std::vector<std::size_t> ring;
  /// of all these cells
  double weight{0};
  /// of those of the smallest cluster: their configurations, whether they have faces of dynamic
  /// rupture, and the mean of their centers
  std::set<ConfigId> configs;
  bool rupture{false};
  std::array<double, Cell::Dim> center{};
  /// the ranks of the cells next to the patch, with the number of faces towards them
  std::map<int, std::uint64_t> neighbors;
};

/// What a rank pays for the steps of the smallest time cluster besides the weight of its cells.
struct StepCosts {
  /// for each configuration it has cells of there, and for its faces of dynamic rupture there
  double layer{0};
  /// for each rank next to its patches
  double neighbor{0};
};

/// The patches of `cells` (sorted by their ids): cells that touch are in the same one.
std::vector<Patch> connectedPatches(const std::vector<SmallCell>& cells);

/// The ids of the cells of other clusters behind the faces of `cells`, in ascending order.
std::vector<std::uint64_t> ringOf(const std::vector<SmallCell>& cells);

/// The patches with the cells of `ring` (sorted by their ids) around them. Patches that share some
/// become one if that weighs no more than `limit`. If it does, a cell between them goes along with
/// the one it shares more faces with.
std::vector<Patch> withRing(const std::vector<Patch>& patches,
                            const std::vector<SmallCell>& cells,
                            const std::vector<RingCell>& ring,
                            double limit);

/// The number of layers with a fixed cost on a rank that has some of all patches: one for each
/// configuration, and the faces of dynamic rupture.
std::size_t layersOf(const std::vector<Patch>& patches);

/// Divides the patches among `ranks` ranks, which compute nothing else, so that they all take about
/// as long: the rank of each patch. As few of them as possible get those with faces of dynamic
/// rupture, the first ones. Each rank gets patches close to each other, and all those next to the
/// same other rank if possible.
std::vector<std::size_t>
    dividePatches(const std::vector<Patch>& patches, std::size_t ranks, const StepCosts& costs);

} // namespace seissol::initializer::placement

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_CELLPATCHES_H_
