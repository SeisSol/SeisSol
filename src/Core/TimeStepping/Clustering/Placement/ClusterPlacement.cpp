// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ClusterPlacement.h"

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/ClusteringCost.h"
#include "Core/TimeStepping/Clustering/Placement/CellPatches.h"
#include "Core/TimeStepping/Clustering/Placement/RankLeveling.h"

#include <PUML/PartitionGraph.h>
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <map>
#include <mpi.h>
#include <numeric>
#include <set>
#include <tuple>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// a cell that goes along with no patch
constexpr int NoPatch = -1;

/// what a reserved rank pays for each rank next to its patches, in steps of a layer of the cells
/// around them
constexpr double NeighborCost = 0.35;

/// the elements of all ranks, one rank after the other
template <typename T>
std::vector<T> gatherAll(const std::vector<T>& local, MPI_Comm comm) {
  static_assert(std::is_trivially_copyable_v<T>);
  const auto bytes = static_cast<int>(local.size() * sizeof(T));
  const auto counts = Mpi::mpi.allgather(bytes, comm);
  std::vector<int> offsets(counts.size() + 1, 0);
  std::partial_sum(counts.begin(), counts.end(), offsets.begin() + 1);
  std::vector<T> all(offsets.back() / sizeof(T));
  MPI_Allgatherv(
      local.data(), bytes, MPI_BYTE, all.data(), counts.data(), offsets.data(), MPI_BYTE, comm);
  return all;
}

/// the cells of this rank next to those of another one, with that rank
std::vector<std::pair<std::size_t, int>> findContacts(PUML::TETPartitionGraph& graph,
                                                      const std::vector<int>& partition) {
  std::vector<std::pair<std::size_t, int>> contacts;
  graph.forEachLocalEdges<int>(
      partition, [&](int /*fid*/, int cell, const int& there, const int& here, int /*eid*/) {
        if (here != there) {
          contacts.emplace_back(cell, there);
        }
      });
  std::ranges::sort(contacts);
  const auto rest = std::ranges::unique(contacts);
  contacts.erase(rest.begin(), rest.end());
  return contacts;
}

} // namespace

ClusterPlacement::ClusterPlacement(const PlacementSettings& settings,
                                   const ClusteringResult& clustering)
    : settings_(settings), clustering_(&clustering) {}

double ClusterPlacement::stepWeight(std::size_t cluster) const {
  const auto steps = ratepow(clustering_->ratios, cluster, clustering_->ratios.size());
  return settings_.stepCost * static_cast<double>(steps * clustering_->elementCost);
}

std::size_t ClusterPlacement::kindOf(std::size_t cell) const {
  return (clustering_->clusterIds[cell] * builtConfigCount()) + clustering_->configs[cell];
}

void ClusterPlacement::prepare(PUML::TETPartitionGraph& graph,
                               std::vector<std::uint64_t>& vertexWeights,
                               [[maybe_unused]] std::size_t weightsPerVertex,
                               std::vector<double>& shares) {
  assert(weightsPerVertex == 1);
  const auto ranks = shares.size();
  shares_ = shares;
  reserved_.assign(ranks, false);
  partRanks_.resize(ranks);
  std::iota(partRanks_.begin(), partRanks_.end(), 0);
  weights_.assign(vertexWeights.begin(), vertexWeights.end());
  cellPatches_.assign(weights_.size(), NoPatch);
  if (settings_.reservedRanks == std::size_t{0} || ranks < 2 || clustering_->clusterCount() < 2) {
    return;
  }

  const auto totalWeight = Mpi::mpi.allreduce(
      std::accumulate(weights_.begin(), weights_.end(), 0.0), MPI_SUM, graph.comm());
  findPatches(graph, totalWeight);
  const auto count = countReserved(totalWeight);
  if (count == 0) {
    logInfo() << "The smallest time cluster has" << cells_.size()
              << "cells, too many for a few ranks. They stay where the partitioner puts them.";
    patches_.clear();
    std::ranges::fill(cellPatches_, NoPatch);
    return;
  }

  // spread evenly over all ranks, and so over the nodes
  for (std::size_t i = 0; i < count; ++i) {
    reserved_[((2 * i + 1) * ranks) / (2 * count)] = true;
  }
  // the partitioner divides all other cells among the other ranks
  partRanks_.clear();
  shares.clear();
  for (std::size_t rank = 0; rank < ranks; ++rank) {
    if (!reserved_[rank]) {
      partRanks_.push_back(static_cast<int>(rank));
      shares.push_back(shares_[rank]);
    }
  }
  const auto sum = std::accumulate(shares.begin(), shares.end(), 0.0);
  for (auto& share : shares) {
    share /= sum;
  }
  for (std::size_t cell = 0; cell < cellPatches_.size(); ++cell) {
    if (cellPatches_[cell] != NoPatch) {
      vertexWeights[cell] = 0;
    }
  }
}

void ClusterPlacement::findPatches(const PUML::TETPartitionGraph& graph, double totalWeight) {
  MPI_Comm comm = graph.comm();
  const auto firstCell = static_cast<std::uint64_t>(graph.vertexDistribution()[Mpi::rankOf(comm)]);
  const auto cellCount = cellPatches_.size();
  const auto isLocal = [&](std::uint64_t id) {
    return id >= firstCell && id < firstCell + cellCount;
  };

  std::vector<double> centers;
  graph.geometricCoordinates(centers);
  std::vector<placement::SmallCell> localCells;
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    if (clustering_->clusterIds[cell] == 0) {
      auto& small = localCells.emplace_back();
      small.id = firstCell + cell;
      std::copy(graph.adj().begin() + graph.adjDisp()[cell],
                graph.adj().begin() + graph.adjDisp()[cell + 1],
                small.neighbors.begin());
      small.weight = weights_[cell];
      small.config = clustering_->configs[cell];
      small.rupture = clustering_->ruptureFaces[cell] > 0;
      std::copy_n(centers.begin() + static_cast<std::ptrdiff_t>(Cell::Dim * cell),
                  Cell::Dim,
                  small.center.begin());
    }
  }
  cells_ = gatherAll(localCells, comm);

  std::vector<placement::RingCell> localRing;
  for (const auto id : placement::ringOf(cells_)) {
    if (isLocal(id)) {
      localRing.push_back({.id = id, .weight = weights_[id - firstCell]});
    }
  }
  ring_ = gatherAll(localRing, comm);

  // patches that share cells around them become one, as long as they are small enough for the
  // reserved ranks to get about the same
  constexpr double LargestPatch = 0.1;
  patches_ = placement::withRing(placement::connectedPatches(cells_),
                                 cells_,
                                 ring_,
                                 LargestPatch * totalWeight / static_cast<double>(shares_.size()));

  for (std::size_t patch = 0; patch < patches_.size(); ++patch) {
    const auto mark = [&](std::uint64_t id) {
      if (isLocal(id)) {
        cellPatches_[id - firstCell] = static_cast<int>(patch);
      }
    };
    for (const auto cell : patches_[patch].cells) {
      mark(cells_[cell].id);
    }
    for (const auto cell : patches_[patch].ring) {
      mark(ring_[cell].id);
    }
  }
}

std::size_t ClusterPlacement::countReserved(double totalWeight) const {
  const auto ranks = shares_.size();
  if (settings_.reservedRanks.has_value()) {
    return std::min(settings_.reservedRanks.value(), ranks / 2);
  }
  double small = 0;
  for (const auto& patch : patches_) {
    small += patch.weight;
  }
  // none, if even a quarter of the ranks had more cells to compute than the other ones
  const auto most = std::max<std::size_t>(1, ranks / 4);
  if (small / static_cast<double>(most) >
      (totalWeight - small) / static_cast<double>(ranks - most)) {
    return 0;
  }
  // In the end, all ranks wait for the one that takes the longest, be it one of these or one of the
  // others: as few as possible, but so many that more of them would hardly make a difference. How
  // many ranks are next to each of them, only the partitioner decides. In runs of an earthquake,
  // each of the others was next to one or two of them.
  constexpr double Hardly = 1.05;
  constexpr double NextTo = 1.5;
  const auto steps = stepWeight(0) * static_cast<double>(placement::layersOf(patches_));
  std::vector<double> longest;
  longest.reserve(most);
  for (std::size_t count = 1; count <= most; ++count) {
    const auto rest = static_cast<double>(ranks - count);
    const auto shared = small + (NextTo * rest * NeighborCost * stepWeight(1));
    longest.push_back(
        std::max(steps + (shared / static_cast<double>(count)), (totalWeight - small) / rest));
  }
  const auto least = *std::ranges::min_element(longest);
  const auto enough =
      std::ranges::find_if(longest, [&](double cost) { return cost <= Hardly * least; });
  return static_cast<std::size_t>(std::distance(longest.begin(), enough)) + 1;
}

void ClusterPlacement::findNeighbors(PUML::TETPartitionGraph& graph,
                                     const std::vector<int>& partition) {
  struct Neighbor {
    int patch;
    int rank;
    std::uint64_t faces;
  };
  std::map<std::pair<int, int>, std::uint64_t> localFaces;
  graph.forEachLocalEdges<int>(
      cellPatches_, [&](int /*fid*/, int cell, const int& there, const int& here, int /*eid*/) {
        if (here == NoPatch && there != NoPatch) {
          ++localFaces[{there, partition[cell]}];
        }
      });
  std::vector<Neighbor> neighbors;
  neighbors.reserve(localFaces.size());
  for (const auto& [pair, faces] : localFaces) {
    neighbors.push_back({.patch = pair.first, .rank = pair.second, .faces = faces});
  }
  for (const auto& neighbor : gatherAll(neighbors, graph.comm())) {
    patches_[neighbor.patch].neighbors[neighbor.rank] += neighbor.faces;
  }
}

void ClusterPlacement::placePatches(PUML::TETPartitionGraph& graph, std::vector<int>& partition) {
  std::vector<int> hosts;
  for (std::size_t rank = 0; rank < reserved_.size(); ++rank) {
    if (reserved_[rank]) {
      hosts.push_back(static_cast<int>(rank));
    }
  }
  findNeighbors(graph, partition);
  const auto targets = placement::dividePatches(
      patches_, hosts.size(), {.layer = stepWeight(0), .neighbor = NeighborCost * stepWeight(1)});
  for (std::size_t cell = 0; cell < partition.size(); ++cell) {
    if (cellPatches_[cell] != NoPatch) {
      partition[cell] = hosts[targets[cellPatches_[cell]]];
    }
  }

  std::vector<std::set<int>> neighbors(hosts.size());
  for (std::size_t patch = 0; patch < patches_.size(); ++patch) {
    for (const auto& [rank, faces] : patches_[patch].neighbors) {
      neighbors[targets[patch]].insert(rank);
    }
  }
  std::vector<std::size_t> neighborCounts;
  neighborCounts.reserve(hosts.size());
  for (const auto& ranks : neighbors) {
    neighborCounts.push_back(ranks.size());
  }
  logInfo() << "The smallest time cluster has" << cells_.size() << "cells. They go to the ranks"
            << hosts << ", which compute nothing else but the" << ring_.size()
            << "cells around them, and are next to that many of the other ranks:" << neighborCounts;
}

ClusterPlacement::RankCosts ClusterPlacement::rankCosts(const PUML::TETPartitionGraph& graph,
                                                        const std::vector<int>& partition,
                                                        const Contacts& contacts) const {
  const auto ranks = shares_.size();
  const auto clusters = clustering_->clusterCount();
  const auto configs = builtConfigCount();

  std::vector<std::uint8_t> inCopyLayer(partition.size(), 0);
  for (const auto& [cell, there] : contacts) {
    inCopyLayer[cell] = 1;
  }
  RankCosts result{.costs = std::vector<double>(ranks, 0),
                   .hasKind = std::vector<bool>(ranks * clusters * configs, false)};
  // the cells of each rank and kind, in the interior and in the copy layer; and for each rank and
  // cluster those with faces of dynamic rupture
  std::vector<std::uint64_t> cells(ranks * clusters * configs * 2, 0);
  std::vector<std::uint64_t> atFault(ranks * clusters, 0);
  for (std::size_t cell = 0; cell < partition.size(); ++cell) {
    const auto rank = static_cast<std::size_t>(partition[cell]);
    result.costs[rank] += weights_[cell];
    ++cells[(2 * ((rank * clusters * configs) + kindOf(cell))) + inCopyLayer[cell]];
    if (clustering_->ruptureFaces[cell] > 0) {
      ++atFault[(rank * clusters) + clustering_->clusterIds[cell]];
    }
  }
  const auto& mpi = Mpi::mpi;
  mpi.allreduceContainer(result.costs, MPI_SUM, graph.comm());
  mpi.allreduceContainer(cells, MPI_SUM, graph.comm());
  mpi.allreduceContainer(atFault, MPI_SUM, graph.comm());

  for (std::size_t rank = 0; rank < ranks; ++rank) {
    for (std::size_t cluster = 0; cluster < clusters; ++cluster) {
      const auto step = stepWeight(cluster);
      for (std::size_t config = 0; config < configs; ++config) {
        const auto kind = (((rank * clusters) + cluster) * configs) + config;
        const auto interior = cells[2 * kind];
        const auto copy = cells[(2 * kind) + 1];
        result.hasKind[kind] = interior + copy > 0;
        const bool two = interior > 0 && copy > 0 && interior + copy >= settings_.combinedCells;
        result.costs[rank] += result.hasKind[kind] ? step * (two ? 2 : 1) : 0;
      }
      result.costs[rank] += atFault[(rank * clusters) + cluster] > 0 ? step : 0;
    }
  }
  return result;
}

double ClusterPlacement::imbalance(const std::vector<double>& costs, bool others) const {
  double most = 0;
  double allCosts = 0;
  double allShares = 0;
  for (std::size_t rank = 0; rank < costs.size(); ++rank) {
    if (!others || !reserved_[rank]) {
      most = std::max(most, costs[rank] / shares_[rank]);
      allCosts += costs[rank];
      allShares += shares_[rank];
    }
  }
  return most * allShares / allCosts;
}

void ClusterPlacement::level(PUML::TETPartitionGraph& graph, std::vector<int>& partition) const {
  constexpr double LevelEnough = 1.01;
  const auto kinds = clustering_->clusterCount() * builtConfigCount();
  // from one rank to another, by the kind of the cells
  using LayerId = std::tuple<int, int, std::size_t>;

  auto best = partition;
  std::vector<double> rounds;
  for (std::size_t round = 0;; ++round) {
    const auto contacts = findContacts(graph, partition);
    const auto [costs, hasKind] = rankCosts(graph, partition, contacts);
    rounds.push_back(imbalance(costs, true));
    if (rounds.back() <= *std::ranges::min_element(rounds)) {
      best = partition;
    }
    if (round == settings_.levelingRounds || rounds.back() <= LevelEnough) {
      break;
    }

    // Cells only go where there are others of their time cluster and configuration already. Any
    // other rank would get the steps along with them.
    Contacts movable;
    std::map<LayerId, double> localLayers;
    for (const auto& [cell, there] : contacts) {
      if (cellPatches_[cell] == NoPatch && !reserved_[there] &&
          hasKind[(there * kinds) + kindOf(cell)]) {
        movable.emplace_back(cell, there);
        localLayers[{partition[cell], there, kindOf(cell)}] += weights_[cell];
      }
    }
    std::vector<placement::Layer> parts;
    parts.reserve(localLayers.size());
    for (const auto& [id, weight] : localLayers) {
      const auto& [from, to, kind] = id;
      parts.push_back({.from = from, .to = to, .kind = kind, .weight = weight});
    }
    std::map<LayerId, double> allLayers;
    for (const auto& part : gatherAll(parts, graph.comm())) {
      allLayers[{part.from, part.to, part.kind}] += part.weight;
    }
    std::vector<placement::Layer> layers;
    layers.reserve(allLayers.size());
    for (const auto& [id, weight] : allLayers) {
      const auto& [from, to, kind] = id;
      layers.push_back({.from = from, .to = to, .kind = kind, .weight = weight});
    }

    const auto moving = placement::levelingLayers(costs, shares_, layers);
    if (moving.empty()) {
      break;
    }
    std::map<LayerId, std::size_t> order;
    for (const auto index : moving) {
      const auto& layer = layers[index];
      order.emplace(LayerId{layer.from, layer.to, layer.kind}, order.size());
    }
    // a cell next to several ranks goes to the one that comes first
    std::map<std::size_t, std::pair<std::size_t, int>> targets;
    for (const auto& [cell, there] : movable) {
      const auto place = order.find({partition[cell], there, kindOf(cell)});
      if (place != order.end()) {
        const auto target = std::pair(place->second, there);
        const auto [entry, isNew] = targets.try_emplace(cell, target);
        entry->second = std::min(entry->second, target);
      }
    }
    for (const auto& [cell, target] : targets) {
      partition[cell] = target.second;
    }
  }
  partition = std::move(best);
  logInfo() << "Layers of cells moved between the ranks to level what these compute. The most a "
               "rank has, relative to the mean, in each round:"
            << rounds;
}

void ClusterPlacement::refine(PUML::TETPartitionGraph& graph, std::vector<int>& partition) {
  for (auto& part : partition) {
    part = partRanks_[part];
  }
  if (shares_.size() < 2) {
    return;
  }
  if (!patches_.empty()) {
    placePatches(graph, partition);
  }
  if (settings_.levelingRounds > 0) {
    level(graph, partition);
  }
  const auto costs = rankCosts(graph, partition, findContacts(graph, partition)).costs;
  logInfo() << "With the steps of the time clusters, the rank with the most to compute has"
            << imbalance(costs, false) << "times the mean.";
}

} // namespace seissol::initializer
