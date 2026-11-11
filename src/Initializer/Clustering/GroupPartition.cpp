// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "GroupPartition.h"

#include "Initializer/Clustering/Clustering.h"
#include "Initializer/Clustering/ClusteringCost.h"
#include "Parallel/MPI.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <string>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

double PartitionGroups::cost() const {
  return costOfGroup.empty() ? 0.0 : *std::max_element(costOfGroup.begin(), costOfGroup.end());
}

namespace {

//! a rank of a group costs fixed + work / ranks, and its borders to other groups, whose traffic
//! goes over the network interfaces of the nodes that the group spreads over
struct GroupLoad {
  double fixed{0};
  double work{0};
  double border{0};
  std::size_t nodes{1};

  [[nodiscard]] double cost(std::size_t ranks) const {
    return fixed + work / static_cast<double>(ranks) +
           border / static_cast<double>(std::min(ranks, nodes));
  }
  //! what a rank costs at least, however many ranks the group gets
  [[nodiscard]] double floor() const { return fixed + border / static_cast<double>(nodes); }
};

GroupLoad clusterLoad(const ClusterLoad& cluster, const FixedCostModel& model) {
  // an empty cluster has no layers to loop over
  if (!(cluster.cells > 0)) {
    return {};
  }
  const double perStep =
      model.layersPerCluster * model.layer + (cluster.rupture ? model.ruptureLayer : 0.0);
  return {cluster.steps * perStep, model.update * cluster.cells * cluster.steps};
}

std::vector<GroupLoad> groupLoads(const std::vector<ClusterLoad>& clusters,
                                  const std::vector<std::size_t>& groupOfCluster,
                                  std::size_t nodes,
                                  const FixedCostModel& model) {
  const auto count = groupOfCluster.empty() ? 0 : groupOfCluster.back() + 1;
  std::vector<GroupLoad> loads(count);
  for (auto& load : loads) {
    load.nodes = std::max<std::size_t>(nodes, 1);
  }
  for (std::size_t cluster = 0; cluster < clusters.size(); ++cluster) {
    const auto load = clusterLoad(clusters[cluster], model);
    loads[groupOfCluster[cluster]].fixed += load.fixed;
    loads[groupOfCluster[cluster]].work += load.work;
    // the border to the next group, in every step of its cluster, for both groups
    if (cluster + 1 < clusters.size() && groupOfCluster[cluster + 1] != groupOfCluster[cluster]) {
      const auto border =
          model.border * clusters[cluster].borderFaces * clusters[cluster + 1].steps;
      loads[groupOfCluster[cluster]].border += border;
      loads[groupOfCluster[cluster + 1]].border += border;
    }
  }
  return loads;
}

std::vector<double> groupCosts(const std::vector<GroupLoad>& loads,
                               const std::vector<std::size_t>& ranksOfGroup) {
  std::vector<double> costs(loads.size());
  for (std::size_t group = 0; group < loads.size(); ++group) {
    costs[group] = loads[group].cost(ranksOfGroup[group]);
  }
  return costs;
}

} // namespace

double groupCost(const std::vector<ClusterLoad>& clusters,
                 std::size_t first,
                 std::size_t last,
                 std::size_t ranks,
                 const FixedCostModel& model) {
  GroupLoad load;
  for (std::size_t cluster = first; cluster <= last; ++cluster) {
    const auto part = clusterLoad(clusters[cluster], model);
    load.fixed += part.fixed;
    load.work += part.work;
  }
  return load.cost(ranks);
}

std::optional<PartitionGroups> distributeRanks(const std::vector<ClusterLoad>& clusters,
                                               const std::vector<std::size_t>& groupOfCluster,
                                               std::size_t ranks,
                                               std::size_t nodes,
                                               const FixedCostModel& model,
                                               double slack) {
  const auto loads = groupLoads(clusters, groupOfCluster, nodes, model);
  if (loads.empty() || loads.size() > ranks) {
    return std::nullopt;
  }
  std::size_t main = 0;
  for (std::size_t group = 1; group < loads.size(); ++group) {
    if (loads[group].work > loads[main].work) {
      main = group;
    }
  }
  // if the costliest rank costs `bound`, the group with the most work may cost as much; the others
  // keep time to spare for the waits of their neighbors, as far as their fixed costs allow
  const auto target = [&](std::size_t group, double bound) {
    const double share = model.otherShare * bound;
    return (group == main || !(loads[group].floor() < share)) ? bound : share;
  };
  // the fewest ranks for which a group costs at most `cost`: up to one per node, the border shares
  // the ranks as the work does; beyond, it stays where it is
  const auto ranksAt = [&](const GroupLoad& load, double cost) -> std::size_t {
    const auto clamped = [&](double needed) {
      return static_cast<std::size_t>(std::clamp(needed, 1.0, static_cast<double>(ranks + 1)));
    };
    if (!(cost > load.fixed)) {
      return ranks + 1;
    }
    const auto spread = std::ceil((load.work + load.border) / (cost - load.fixed));
    if (spread <= static_cast<double>(load.nodes)) {
      return clamped(spread);
    }
    const auto rest = cost - load.floor();
    if (!(rest > 0)) {
      return ranks + 1;
    }
    return clamped(std::max(static_cast<double>(load.nodes), std::ceil(load.work / rest)));
  };
  const auto ranksFor = [&](double bound) {
    std::vector<std::size_t> counts(loads.size());
    for (std::size_t group = 0; group < loads.size(); ++group) {
      counts[group] = ranksAt(loads[group], target(group, bound));
    }
    return counts;
  };
  const auto sum = [](const std::vector<std::size_t>& counts) {
    return std::accumulate(counts.begin(), counts.end(), std::size_t{0});
  };
  // with a rank each, the groups fit
  double low = 0;
  double high = 0;
  for (const auto& load : loads) {
    low = std::max(low, load.floor());
    high = std::max(high, load.cost(1) / model.otherShare);
  }
  constexpr int Bisections{100};
  for (int i = 0; i < Bisections; ++i) {
    const double middle = (low + high) / 2;
    if (sum(ranksFor(middle)) <= ranks) {
      high = middle;
    } else {
      low = middle;
    }
  }
  // close to the fixed costs of a group, a rank more gains little: each group gets the ranks for
  // the bound and the slack, the others go where they relieve the ranks the most (for their target)
  PartitionGroups groups;
  groups.groupOfCluster = groupOfCluster;
  groups.bound = high;
  groups.main = main;
  groups.ranksOfGroup = ranksFor(high * (1 + slack));
  if (sum(groups.ranksOfGroup) > ranks) {
    groups.ranksOfGroup = ranksFor(high);
  }
  for (auto given = sum(groups.ranksOfGroup); given < ranks; ++given) {
    std::size_t relieved = 0;
    double relief = -1;
    for (std::size_t group = 0; group < loads.size(); ++group) {
      const auto count = groups.ranksOfGroup[group];
      const auto groupRelief =
          (loads[group].cost(count) - loads[group].cost(count + 1)) * high / target(group, high);
      if (groupRelief > relief) {
        relief = groupRelief;
        relieved = group;
      }
    }
    ++groups.ranksOfGroup[relieved];
  }
  if (sum(groups.ranksOfGroup) != ranks) {
    return std::nullopt;
  }
  groups.costOfGroup = groupCosts(loads, groups.ranksOfGroup);
  return groups;
}

PartitionGroups chooseGroups(const std::vector<ClusterLoad>& clusters,
                             std::size_t ranks,
                             std::size_t nodes,
                             const FixedCostModel& model,
                             double tolerance) {
  const auto count = clusters.size();
  // every way to split: one bit per pair of neighboring clusters, set if they go to different
  // groups
  constexpr std::size_t MaxSplitClusters{16};
  const std::size_t splits = (count > 1 && count <= MaxSplitClusters) ? count - 1 : 0;
  std::vector<PartitionGroups> candidates;
  for (std::uint64_t mask = 0; mask < (std::uint64_t{1} << splits); ++mask) {
    std::vector<std::size_t> groupOfCluster(count);
    std::size_t group = 0;
    for (std::size_t cluster = 0; cluster < count; ++cluster) {
      groupOfCluster[cluster] = group;
      if (cluster < splits && ((mask >> cluster) & 1U) != 0) {
        ++group;
      }
    }
    if (auto groups =
            distributeRanks(clusters, groupOfCluster, ranks, nodes, model, tolerance - 1)) {
      candidates.push_back(std::move(*groups));
    }
  }
  double best = std::numeric_limits<double>::max();
  for (const auto& candidate : candidates) {
    best = std::min(best, candidate.bound);
  }
  const PartitionGroups* chosen = nullptr;
  for (const auto& candidate : candidates) {
    if (candidate.bound > tolerance * best) {
      continue;
    }
    if (chosen == nullptr || candidate.groupCount() < chosen->groupCount() ||
        (candidate.groupCount() == chosen->groupCount() && candidate.bound < chosen->bound)) {
      chosen = &candidate;
    }
  }
  return *chosen;
}

std::vector<std::vector<int>>
    placeGroups(const PartitionGroups& groups, const std::vector<int>& nodeOfRank, bool spread) {
  std::vector<std::vector<int>> placed(groups.groupCount());
  const auto ranks = static_cast<int>(nodeOfRank.size());
  if (!spread) {
    int next = 0;
    for (std::size_t group = 0; group < groups.groupCount(); ++group) {
      for (std::size_t i = 0; i < groups.ranksOfGroup[group]; ++i) {
        placed[group].push_back(next++);
      }
    }
    return placed;
  }
  // the ranks of each node, the nodes in the order of their first rank
  std::vector<std::vector<int>> nodes;
  std::vector<int> nodeIds;
  for (int rank = 0; rank < ranks; ++rank) {
    const auto found = std::find(nodeIds.begin(), nodeIds.end(), nodeOfRank[rank]);
    if (found == nodeIds.end()) {
      nodeIds.push_back(nodeOfRank[rank]);
      nodes.push_back({rank});
    } else {
      nodes[static_cast<std::size_t>(found - nodeIds.begin())].push_back(rank);
    }
  }
  std::vector<bool> taken(nodeOfRank.size(), false);
  std::vector<std::size_t> nextOfNode(nodes.size(), 0);
  std::size_t node = 0;
  for (std::size_t group = 0; group < groups.groupCount(); ++group) {
    if (group == groups.main) {
      continue;
    }
    for (std::size_t i = 0; i < groups.ranksOfGroup[group]; ++i) {
      // the next node with a rank left
      while (nextOfNode[node] >= nodes[node].size()) {
        node = (node + 1) % nodes.size();
      }
      const auto rank = nodes[node][nextOfNode[node]++];
      placed[group].push_back(rank);
      taken[static_cast<std::size_t>(rank)] = true;
      node = (node + 1) % nodes.size();
    }
  }
  for (int rank = 0; rank < ranks; ++rank) {
    if (!taken[static_cast<std::size_t>(rank)]) {
      placed[groups.main].push_back(rank);
    }
  }
  return placed;
}

std::optional<PartitionGroups>
    parseGroups(const std::string& spec, std::size_t clusterCount, std::size_t ranks) {
  PartitionGroups groups;
  groups.groupOfCluster.assign(clusterCount, 0);
  std::size_t nextCluster = 0;
  std::size_t given = 0;
  std::optional<std::size_t> rest;
  std::size_t start = 0;
  try {
    while (start <= spec.size()) {
      auto end = spec.find(',', start);
      if (end == std::string::npos) {
        end = spec.size();
      }
      const auto item = spec.substr(start, end - start);
      start = end + 1;
      const auto colon = item.find(':');
      if (colon == std::string::npos) {
        return std::nullopt;
      }
      const auto range = item.substr(0, colon);
      const auto dash = range.find('-');
      const auto first = std::stoul(range.substr(0, dash));
      const auto last = dash == std::string::npos ? first : std::stoul(range.substr(dash + 1));
      if (first != nextCluster || last < first || last >= clusterCount) {
        return std::nullopt;
      }
      const auto group = groups.ranksOfGroup.size();
      for (auto cluster = first; cluster <= last; ++cluster) {
        groups.groupOfCluster[cluster] = group;
      }
      nextCluster = last + 1;
      const auto count = item.substr(colon + 1);
      if (count == "*") {
        if (rest.has_value()) {
          return std::nullopt;
        }
        rest = group;
        groups.ranksOfGroup.push_back(0);
      } else {
        groups.ranksOfGroup.push_back(std::stoul(count));
        if (groups.ranksOfGroup.back() == 0) {
          return std::nullopt;
        }
        given += groups.ranksOfGroup.back();
      }
    }
  } catch (...) {
    return std::nullopt;
  }
  if (nextCluster != clusterCount) {
    return std::nullopt;
  }
  if (rest.has_value()) {
    if (given >= ranks) {
      return std::nullopt;
    }
    groups.ranksOfGroup[*rest] = ranks - given;
    given = ranks;
  }
  if (given != ranks) {
    return std::nullopt;
  }
  groups.main = static_cast<std::size_t>(
      std::max_element(groups.ranksOfGroup.begin(), groups.ranksOfGroup.end()) -
      groups.ranksOfGroup.begin());
  return groups;
}

std::optional<PartitionGroups> partitionGroups(const ClusteringResult& clustering, MPI_Comm comm) {
  utils::Env env("SEISSOL_");
  const auto setting = env.get<std::string>("GROUP_PARTITION", "");
  if (setting.empty() || setting == "0" || setting == "off") {
    return std::nullopt;
  }
  int rankCount = 1;
  MPI_Comm_size(comm, &rankCount);
  const auto ranks = static_cast<std::size_t>(rankCount);
  const auto allClusters = clustering.clusterCount();

  FixedCostModel model;
  model.update = env.get("GROUP_PARTITION_UPDATE", model.update);
  model.layer = env.get("GROUP_PARTITION_LAYER", model.layer);
  model.ruptureLayer = env.get("GROUP_PARTITION_RUPTURE_LAYER", model.ruptureLayer);
  model.layersPerCluster = env.get("GROUP_PARTITION_LAYERS", model.layersPerCluster);
  model.otherShare = env.get("GROUP_PARTITION_OTHER_SHARE", model.otherShare);
  model.border = env.get("GROUP_PARTITION_BORDER", model.border);
  constexpr double DefaultTolerance{1.03};
  const auto tolerance = env.get("GROUP_PARTITION_TOLERANCE", DefaultTolerance);

  // the clusters over all ranks, their cells weighted relative to the cheapest cell
  std::uint64_t cheapest = std::numeric_limits<std::uint64_t>::max();
  for (const auto cost : clustering.cellCosts) {
    cheapest = std::min(cheapest, cost);
  }
  MPI_Allreduce(MPI_IN_PLACE, &cheapest, 1, MPI_UINT64_T, MPI_MIN, comm);
  std::vector<double> sums(2 * allClusters, 0.0);
  for (std::size_t cell = 0; cell < clustering.clusterIds.size(); ++cell) {
    const auto cluster = clustering.clusterIds[cell];
    sums[cluster] +=
        static_cast<double>(clustering.cellCosts[cell]) / static_cast<double>(cheapest);
    if (cell < clustering.ruptureFaces.size()) {
      sums[allClusters + cluster] += clustering.ruptureFaces[cell];
    }
  }
  MPI_Allreduce(
      MPI_IN_PLACE, sums.data(), static_cast<int>(sums.size()), MPI_DOUBLE, MPI_SUM, comm);
  // the ladder may go on beyond the clusters that have cells (when the number of clusters is
  // limited); those go with the last group
  std::size_t clusterCount = allClusters;
  while (clusterCount > 1 && !(sums[clusterCount - 1] > 0)) {
    --clusterCount;
  }
  std::vector<ClusterLoad> clusters(clusterCount);
  for (std::size_t cluster = 0; cluster < clusterCount; ++cluster) {
    clusters[cluster].steps =
        static_cast<double>(ratepow(clustering.ratios, cluster, clusterCount - 1));
    clusters[cluster].cells = sums[cluster];
    clusters[cluster].rupture = sums[allClusters + cluster] > 0;
    if (cluster < clustering.borderFaces.size()) {
      clusters[cluster].borderFaces = clustering.borderFaces[cluster];
    }
  }

  // the node of each rank: the lowest rank on it
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  int firstOnNode = rank;
  MPI_Allreduce(&rank, &firstOnNode, 1, MPI_INT, MPI_MIN, seissol::Mpi::mpi.sharedMemComm());
  std::vector<int> nodeOfRank(ranks);
  MPI_Allgather(&firstOnNode, 1, MPI_INT, nodeOfRank.data(), 1, MPI_INT, comm);
  const bool spread = env.get("GROUP_PARTITION_SPREAD", true);
  // the borders of a group spread over its nodes; in blocks, a group lies on few of them
  auto sortedNodes = nodeOfRank;
  std::sort(sortedNodes.begin(), sortedNodes.end());
  const auto nodes =
      spread ? static_cast<std::size_t>(std::unique(sortedNodes.begin(), sortedNodes.end()) -
                                        sortedNodes.begin())
             : std::size_t{1};

  PartitionGroups groups;
  if (setting == "model" || setting == "1") {
    groups = chooseGroups(clusters, ranks, nodes, model, tolerance);
  } else {
    const auto parsed = parseGroups(setting, clusterCount, ranks);
    if (!parsed.has_value()) {
      logError() << "SEISSOL_GROUP_PARTITION =" << setting
                 << "does not give groups of consecutive clusters, from 0 to" << clusterCount - 1
                 << ", with the ranks of each (at least one, * for those left) summing to" << ranks
                 << "; such as 0-1:2,2:*.";
    }
    groups = *parsed;
    groups.costOfGroup =
        groupCosts(groupLoads(clusters, groups.groupOfCluster, nodes, model), groups.ranksOfGroup);
  }

  // what the model gives per simulated second
  const double slowestTimestep =
      clustering.timesteps.globalMinTimeStep * clustering.wiggleFactor *
      static_cast<double>(ratepow(clustering.ratios, 0, clusterCount - 1));
  const double perSecond = slowestTimestep > 0 ? 1.0 / slowestTimestep : 1.0;
  logInfo() << "Partition the time clusters in" << groups.groupCount()
            << "groups on ranks of their own (SEISSOL_GROUP_PARTITION =" << setting.c_str()
            << "). A rank costs per simulated second, in the model:";
  std::size_t first = 0;
  for (std::size_t group = 0; group < groups.groupCount(); ++group) {
    std::size_t last = first;
    while (last + 1 < clusterCount && groups.groupOfCluster[last + 1] == group) {
      ++last;
    }
    double fixed = 0;
    for (auto cluster = first; cluster <= last; ++cluster) {
      fixed += clusterLoad(clusters[cluster], model).fixed;
    }
    logInfo() << "Group" << group << ": the clusters" << first << "to" << last << "on"
              << groups.ranksOfGroup[group] << "ranks, at" << groups.costOfGroup[group] * perSecond
              << "s each, of which" << fixed * perSecond << "s fixed;"
              << (last + 1 < clusterCount ? clusters[last].borderFaces : 0.0)
              << "faces to the next group.";
    first = last + 1;
  }
  logInfo() << "All clusters on all ranks would cost"
            << groupCost(clusters, 0, clusterCount - 1, ranks, model) * perSecond
            << "s per simulated second (model: update" << model.update << "s, layer" << model.layer
            << "s, rupture layer" << model.ruptureLayer << "s," << model.layersPerCluster
            << "layers per cluster, the groups but the largest at most" << model.otherShare
            << "of the costliest rank, border" << model.border << "s per face and step).";
  if (groups.groupCount() < 2) {
    logInfo() << "With one group, the partition is the one without groups.";
    return std::nullopt;
  }
  groups.groupOfCluster.resize(allClusters, groups.groupCount() - 1);

  groups.placement = placeGroups(groups, nodeOfRank, spread);
  if (spread) {
    logInfo() << "The groups but group" << groups.main
              << "take their ranks round-robin over the nodes (SEISSOL_GROUP_PARTITION_SPREAD).";
  }
  return groups;
}

} // namespace seissol::initializer
