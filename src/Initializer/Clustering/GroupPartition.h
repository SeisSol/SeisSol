// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_INITIALIZER_CLUSTERING_GROUPPARTITION_H_
#define SEISSOL_SRC_INITIALIZER_CLUSTERING_GROUPPARTITION_H_

#include <cstddef>
#include <mpi.h>
#include <optional>
#include <string>
#include <vector>

namespace seissol::initializer {

struct ClusteringResult;

/**
 * @brief What a rank costs, per step of the slowest time cluster.
 *
 * Each layer of a time cluster that the rank computes (its copy and its interior layer) costs
 * `layer` per step of the cluster, whatever its size, and `ruptureLayer` more if the cluster has
 * faces of dynamic rupture; each cell costs `update` per step and unit of its cost (the cost of a
 * cell relative to that of the cheapest cell).
 *
 * The ranks of a group wait for those of the groups next to it in every step of the slower cluster
 * at their border, and keep up with them only with time to spare: the groups but the one with the
 * most work cost at most `otherShare` of the costliest rank, as far as their fixed costs allow.
 * (With tpv13ex on 32 stacks, the ranks of the groups c0 | c1 | c2 | c3-c6, which the model without
 * such a share balances, were idle for 38 % of the run; those of c0 | c1 | c2-c6, with c0 and c1 at
 * 62 % of the costliest rank, for 5 %.)
 *
 * The defaults come from a fit to the ranks of tpv13ex on Max 1550 stacks (order 6, single
 * precision), where the fixed costs limit what the small clusters scale to.
 */
struct FixedCostModel {
  double update{0.4e-6};
  double layer{0.9e-3};
  double ruptureLayer{0.75e-3};
  double layersPerCluster{2};
  double otherShare{0.65};
};

/// A time cluster, over all ranks: its steps per step of the slowest cluster, its cells weighted by
/// their costs (relative to the cheapest cell), and whether it has faces of dynamic rupture.
struct ClusterLoad {
  double steps{1};
  double cells{0};
  bool rupture{false};
};

/// Groups of consecutive time clusters, each on ranks of its own.
struct PartitionGroups {
  std::vector<std::size_t> groupOfCluster;
  std::vector<std::size_t> ranksOfGroup;
  //! what a rank of each group costs in the model, per step of the slowest cluster
  std::vector<double> costOfGroup;
  //! the cost of the costliest rank that the ranks were distributed for (see distributeRanks())
  double bound{0};

  [[nodiscard]] std::size_t groupCount() const { return ranksOfGroup.size(); }
  [[nodiscard]] double cost() const;
};

/// What a rank costs in the model if the clusters `first` ... `last` share `ranks` ranks, each of
/// which computes all of them.
double groupCost(const std::vector<ClusterLoad>& clusters,
                 std::size_t first,
                 std::size_t last,
                 std::size_t ranks,
                 const FixedCostModel& model);

/// Gives the groups of `groupOfCluster` (consecutive, counted from zero) all `ranks` ranks, at
/// least one each: the least bound on the cost of the costliest rank in the model for which the
/// group with the most work costs at most the bound, and the others at most
/// FixedCostModel::otherShare of it (or the bound, where their fixed costs do not allow that); each
/// group as many ranks as it needs for the bound plus `slack` (a fraction of it), and the ranks
/// left to the groups whose ranks they relieve the most. Nothing if there are more groups than
/// ranks.
std::optional<PartitionGroups> distributeRanks(const std::vector<ClusterLoad>& clusters,
                                               const std::vector<std::size_t>& groupOfCluster,
                                               std::size_t ranks,
                                               const FixedCostModel& model,
                                               double slack);

/// Of all ways to split the clusters into groups of consecutive ones (with the ranks from
/// distributeRanks(), with the slack `tolerance` - 1), the one with the least bound; of those
/// within `tolerance` times that, the one with the fewest groups.
PartitionGroups chooseGroups(const std::vector<ClusterLoad>& clusters,
                             std::size_t ranks,
                             const FixedCostModel& model,
                             double tolerance);

/// Groups as in SEISSOL_GROUP_PARTITION, such as "0-1:16,2:24,3-6:*": consecutive ranges of
/// clusters with the ranks of each, * for those left. Nothing if `spec` does not describe groups of
/// all `clusterCount` clusters on all `ranks` ranks.
std::optional<PartitionGroups>
    parseGroups(const std::string& spec, std::size_t clusterCount, std::size_t ranks);

/**
 * @brief Whether, and how, to partition the time clusters in groups on ranks of their own.
 *
 * With SEISSOL_GROUP_PARTITION=model, the groups are those of chooseGroups(), with the model
 * from SEISSOL_GROUP_PARTITION_UPDATE, _LAYER, _RUPTURE_LAYER, _LAYERS and _OTHER_SHARE (see
 * FixedCostModel) and the tolerance SEISSOL_GROUP_PARTITION_TOLERANCE (1.03); with a list as in
 * parseGroups(), those.
 * Nothing if the variable is not set, or if there is only one group. Collective.
 */
std::optional<PartitionGroups> partitionGroups(const ClusteringResult& clustering, MPI_Comm comm);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_INITIALIZER_CLUSTERING_GROUPPARTITION_H_
