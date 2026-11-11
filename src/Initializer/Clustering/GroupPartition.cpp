// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "GroupPartition.h"

#include "Initializer/Clustering/Clustering.h"
#include "Initializer/Clustering/ClusteringCost.h"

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

//! a rank of a group costs fixed + work / ranks
struct GroupLoad {
  double fixed{0};
  double work{0};

  [[nodiscard]] double cost(std::size_t ranks) const {
    return fixed + work / static_cast<double>(ranks);
  }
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
                                  const FixedCostModel& model) {
  const auto count = groupOfCluster.empty() ? 0 : groupOfCluster.back() + 1;
  std::vector<GroupLoad> loads(count);
  for (std::size_t cluster = 0; cluster < clusters.size(); ++cluster) {
    const auto load = clusterLoad(clusters[cluster], model);
    loads[groupOfCluster[cluster]].fixed += load.fixed;
    loads[groupOfCluster[cluster]].work += load.work;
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
                                               const FixedCostModel& model,
                                               double slack) {
  const auto loads = groupLoads(clusters, groupOfCluster, model);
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
    return (group == main || !(loads[group].fixed < share)) ? bound : share;
  };
  // at a cost t, a group needs work / (t - fixed) ranks, at least one
  const auto ranksAt = [&](const GroupLoad& load, double cost) -> std::size_t {
    if (!(cost > load.fixed)) {
      return ranks + 1;
    }
    const auto needed = std::ceil(load.work / (cost - load.fixed));
    return static_cast<std::size_t>(std::clamp(needed, 1.0, static_cast<double>(ranks + 1)));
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
    low = std::max(low, load.fixed);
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
    if (auto groups = distributeRanks(clusters, groupOfCluster, ranks, model, tolerance - 1)) {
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
  }

  PartitionGroups groups;
  if (setting == "model" || setting == "1") {
    groups = chooseGroups(clusters, ranks, model, tolerance);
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
        groupCosts(groupLoads(clusters, groups.groupOfCluster, model), groups.ranksOfGroup);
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
              << "s each, of which" << fixed * perSecond << "s fixed.";
    first = last + 1;
  }
  logInfo() << "All clusters on all ranks would cost"
            << groupCost(clusters, 0, clusterCount - 1, ranks, model) * perSecond
            << "s per simulated second (model: update" << model.update << "s, layer" << model.layer
            << "s, rupture layer" << model.ruptureLayer << "s," << model.layersPerCluster
            << "layers per cluster, the groups but the largest at most" << model.otherShare
            << "of the costliest rank).";
  if (groups.groupCount() < 2) {
    logInfo() << "With one group, the partition is the one without groups.";
    return std::nullopt;
  }
  groups.groupOfCluster.resize(allClusters, groups.groupCount() - 1);
  return groups;
}

} // namespace seissol::initializer
