// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "CellPatches.h"

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <utility>
#include <vector>

namespace seissol::initializer::placement {

namespace {

/// the index of the cell `id` in `cells`, which are sorted by their ids; or their number
template <typename CellT>
std::size_t indexOf(const std::vector<CellT>& cells, std::uint64_t id) {
  const auto found = std::ranges::lower_bound(cells, id, {}, &CellT::id);
  return id != SmallCell::NoCell && found != cells.end() && found->id == id
             ? static_cast<std::size_t>(std::distance(cells.begin(), found))
             : cells.size();
}

/// adds the cells of the smallest cluster of `other` to `patch`
void merge(Patch& patch, const Patch& other) {
  const auto before = static_cast<double>(patch.cells.size());
  const auto added = static_cast<double>(other.cells.size());
  for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
    patch.center[axis] =
        (patch.center[axis] * before + other.center[axis] * added) / (before + added);
  }
  patch.cells.insert(patch.cells.end(), other.cells.begin(), other.cells.end());
  patch.weight += other.weight;
  patch.configs.insert(other.configs.begin(), other.configs.end());
  patch.rupture = patch.rupture || other.rupture;
}

/// What some of the patches take a rank.
struct Work {
  double weight{0};
  std::set<int> neighbors;

  void add(const Patch& patch) {
    weight += patch.weight;
    for (const auto& [rank, faces] : patch.neighbors) {
      neighbors.insert(rank);
    }
  }
  void add(const Work& other) {
    weight += other.weight;
    neighbors.insert(other.neighbors.begin(), other.neighbors.end());
  }
  [[nodiscard]] double cost(const StepCosts& costs) const {
    return weight + costs.neighbor * static_cast<double>(neighbors.size());
  }
};

/// For each patch, the rank that most of its faces are next to (or -1), and the center of all
/// patches with the same one.
struct Surroundings {
  std::vector<int> ranks;
  std::vector<std::array<double, Cell::Dim>> centers;

  explicit Surroundings(const std::vector<Patch>& patches) : ranks(patches.size(), -1) {
    std::map<int, Patch> sums;
    for (std::size_t patch = 0; patch < patches.size(); ++patch) {
      const auto& neighbors = patches[patch].neighbors;
      if (!neighbors.empty()) {
        ranks[patch] = std::ranges::max_element(neighbors, {}, [](const auto& neighbor) {
                         return neighbor.second;
                       })->first;
        Patch single;
        single.cells = {patch};
        single.center = patches[patch].center;
        merge(sums[ranks[patch]], single);
      }
    }
    for (std::size_t patch = 0; patch < patches.size(); ++patch) {
      centers.push_back(ranks[patch] < 0 ? patches[patch].center : sums[ranks[patch]].center);
    }
  }
};

/// Divides patches among ranks by bisection: the ranks, and the patches along an axis.
class Bisection {
  public:
  /// `before` is what each rank has already, `room` what it can take besides
  Bisection(const std::vector<Patch>& patches,
            const Surroundings& surroundings,
            const StepCosts& costs,
            const std::vector<Work>& before,
            const std::vector<double>& room,
            std::vector<std::size_t>& targets)
      : patches_(patches), surroundings_(surroundings), costs_(costs), before_(before), room_(room),
        targets_(targets) {}

  /// the patches `which` among the ranks from `first` to `last` (exclusive)
  void divide(std::vector<std::size_t> which, std::size_t first, std::size_t last) {
    if (last - first == 1) {
      for (const auto patch : which) {
        targets_[patch] = first;
      }
      return;
    }
    const auto middle = first + ((last - first) / 2);

    // across the axis that leaves the least to the half that takes longer
    using Value = std::pair<double, double>;
    constexpr auto Infinity = std::numeric_limits<double>::infinity();
    Value best{Infinity, Infinity};
    std::vector<std::size_t> bestOrder = which;
    std::ptrdiff_t split = 0;
    for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
      std::ranges::stable_sort(which, {}, [&](auto patch) {
        return std::tuple(surroundings_.centers[patch][axis],
                          surroundings_.ranks[patch],
                          patches_[patch].center[axis]);
      });
      const auto lower = shares(which.begin(), which.end(), first, middle);
      const auto upper = shares(which.rbegin(), which.rend(), middle, last);
      for (std::size_t i = 0; i <= which.size(); ++i) {
        const auto low = lower[i];
        const auto high = upper[which.size() - i];
        const Value value{std::max(low, high), low + high};
        if (value < best) {
          best = value;
          bestOrder = which;
          split = static_cast<std::ptrdiff_t>(i);
        }
      }
    }
    divide({bestOrder.begin(), bestOrder.begin() + split}, first, middle);
    divide({bestOrder.begin() + split, bestOrder.end()}, middle, last);
  }

  private:
  /// what the first patches from `patch` on (none, one, and so on up to all of them) take the ranks
  /// from `first` to `last`, as a share of their room
  template <typename IteratorT>
  [[nodiscard]] std::vector<double>
      shares(IteratorT patch, const IteratorT& end, std::size_t first, std::size_t last) const {
    Work work;
    double room = 0;
    for (auto rank = first; rank < last; ++rank) {
      work.add(before_[rank]);
      room += room_[rank];
    }
    const auto start = work.cost(costs_);
    std::vector<double> result{0};
    for (; patch != end; ++patch) {
      work.add(patches_[*patch]);
      result.push_back(room > 0 ? (work.cost(costs_) - start) / room
                                : std::numeric_limits<double>::infinity());
    }
    return result;
  }

  const std::vector<Patch>& patches_;
  const Surroundings& surroundings_;
  const StepCosts& costs_;
  const std::vector<Work>& before_;
  const std::vector<double>& room_;
  std::vector<std::size_t>& targets_;
};

} // namespace

std::vector<Patch> connectedPatches(const std::vector<SmallCell>& cells) {
  std::vector<bool> found(cells.size(), false);
  std::vector<Patch> patches;
  for (std::size_t first = 0; first < cells.size(); ++first) {
    if (found[first]) {
      continue;
    }
    auto& patch = patches.emplace_back();
    std::vector<std::size_t> next{first};
    found[first] = true;
    while (!next.empty()) {
      const auto index = next.back();
      next.pop_back();
      const auto& cell = cells[index];
      Patch single;
      single.cells = {index};
      single.weight = cell.weight;
      single.configs = {cell.config};
      single.rupture = cell.rupture;
      single.center = cell.center;
      merge(patch, single);
      for (const auto id : cell.neighbors) {
        const auto neighbor = indexOf(cells, id);
        if (neighbor != cells.size() && !found[neighbor]) {
          found[neighbor] = true;
          next.push_back(neighbor);
        }
      }
    }
    std::ranges::sort(patch.cells);
  }
  return patches;
}

std::vector<std::uint64_t> ringOf(const std::vector<SmallCell>& cells) {
  std::vector<std::uint64_t> ring;
  for (const auto& cell : cells) {
    for (const auto id : cell.neighbors) {
      if (id != SmallCell::NoCell && indexOf(cells, id) == cells.size()) {
        ring.push_back(id);
      }
    }
  }
  std::ranges::sort(ring);
  const auto rest = std::ranges::unique(ring);
  ring.erase(rest.begin(), rest.end());
  return ring;
}

std::vector<Patch> withRing(const std::vector<Patch>& patches,
                            const std::vector<SmallCell>& cells,
                            const std::vector<RingCell>& ring,
                            double limit) {
  // the patches next to each cell of the ring, with the number of faces between them
  std::vector<std::map<std::size_t, std::size_t>> touching(ring.size());
  std::vector<double> weights;
  weights.reserve(patches.size());
  for (std::size_t patch = 0; patch < patches.size(); ++patch) {
    weights.push_back(patches[patch].weight);
    for (const auto cell : patches[patch].cells) {
      for (const auto id : cells[cell].neighbors) {
        const auto index = indexOf(ring, id);
        if (index != ring.size()) {
          ++touching[index][patch];
        }
      }
    }
  }

  // patches that have become one refer to the first of them
  std::vector<std::size_t> parents(patches.size());
  std::iota(parents.begin(), parents.end(), 0);
  const auto rootOf = [&](std::size_t patch) {
    while (parents[patch] != patch) {
      parents[patch] = parents[parents[patch]];
      patch = parents[patch];
    }
    return patch;
  };
  std::vector<std::size_t> owners(ring.size());
  for (std::size_t cell = 0; cell < ring.size(); ++cell) {
    std::map<std::size_t, std::size_t> roots;
    for (const auto& [patch, faces] : touching[cell]) {
      roots[rootOf(patch)] += faces;
    }
    auto owner =
        std::ranges::max_element(roots, {}, [](const auto& root) { return root.second; })->first;
    weights[owner] += ring[cell].weight;
    for (const auto& [root, faces] : roots) {
      if (root != owner && weights[root] + weights[owner] <= limit) {
        const auto [first, second] = std::minmax(root, owner);
        parents[second] = first;
        weights[first] += weights[second];
        owner = first;
      }
    }
    owners[cell] = owner;
  }

  std::map<std::size_t, Patch> merged;
  for (std::size_t patch = 0; patch < patches.size(); ++patch) {
    merge(merged[rootOf(patch)], patches[patch]);
  }
  for (std::size_t cell = 0; cell < ring.size(); ++cell) {
    auto& patch = merged[rootOf(owners[cell])];
    patch.ring.push_back(cell);
    patch.weight += ring[cell].weight;
  }
  std::vector<Patch> result;
  result.reserve(merged.size());
  for (auto& [root, patch] : merged) {
    result.push_back(std::move(patch));
  }
  return result;
}

double sharedCost(const std::vector<Patch>& patches, std::size_t ranks, const StepCosts& costs) {
  Work work;
  std::set<ConfigId> configs;
  bool rupture = false;
  for (const auto& patch : patches) {
    work.add(patch);
    configs.insert(patch.configs.begin(), patch.configs.end());
    rupture = rupture || patch.rupture;
  }
  return (work.cost(costs) / static_cast<double>(ranks)) +
         (costs.layer * static_cast<double>(configs.size() + (rupture ? 1 : 0)));
}

std::vector<std::size_t>
    dividePatches(const std::vector<Patch>& patches, std::size_t ranks, const StepCosts& costs) {
  // the patches with faces of dynamic rupture, and the others
  std::vector<std::size_t> atFault;
  std::vector<std::size_t> others;
  Work faultWork;
  Work otherWork;
  std::set<ConfigId> faultConfigs;
  std::set<ConfigId> otherConfigs;
  for (std::size_t patch = 0; patch < patches.size(); ++patch) {
    const auto& configs = patches[patch].configs;
    (patches[patch].rupture ? atFault : others).push_back(patch);
    (patches[patch].rupture ? faultWork : otherWork).add(patches[patch]);
    (patches[patch].rupture ? faultConfigs : otherConfigs).insert(configs.begin(), configs.end());
  }
  const auto steps = costs.layer * static_cast<double>(otherConfigs.size());
  const auto faultSteps =
      costs.layer * static_cast<double>(std::max(faultConfigs.size(), otherConfigs.size()) + 1);
  const auto shared = otherWork.cost(costs);

  // Each rank with faces of dynamic rupture pays for the steps with them. So another one gets some
  // only if that takes a few percent off the rank that takes the longest.
  constexpr double WorthARank = 0.95;
  std::size_t faultRanks = 0;
  // what the ranks without such faces get up to, or all of them
  auto level = steps + (shared / static_cast<double>(ranks));
  if (!atFault.empty()) {
    auto least = std::numeric_limits<double>::infinity();
    for (std::size_t count = 1; count <= ranks; ++count) {
      const auto own = faultSteps + (faultWork.cost(costs) / static_cast<double>(count));
      const auto without = static_cast<double>(ranks - count);
      const auto even = (own * static_cast<double>(count) + steps * without + shared) /
                        static_cast<double>(ranks);
      if (std::max(own, even) < least * WorthARank) {
        least = std::max(own, even);
        faultRanks = count;
        level = own > even && count < ranks ? steps + (shared / without) : even;
      }
    }
  }

  const Surroundings surroundings(patches);
  std::vector<std::size_t> targets(patches.size(), 0);
  std::vector<Work> work(ranks);
  std::vector<double> room(ranks, 1);
  if (faultRanks > 0) {
    Bisection(patches, surroundings, costs, work, room, targets).divide(atFault, 0, faultRanks);
    for (const auto patch : atFault) {
      work[targets[patch]].add(patches[patch]);
    }
  }
  for (std::size_t rank = 0; rank < ranks; ++rank) {
    room[rank] =
        std::max(0.0, level - work[rank].cost(costs) - (rank < faultRanks ? faultSteps : steps));
  }
  Bisection(patches, surroundings, costs, work, room, targets).divide(others, 0, ranks);
  return targets;
}

} // namespace seissol::initializer::placement
