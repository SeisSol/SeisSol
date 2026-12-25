// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_CLUSTERPLACEMENT_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_CLUSTERPLACEMENT_H_

#include "Core/Geometry/PartitionRefinement.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/Placement/CellPatches.h"

#include <PUML/PartitionGraph.h>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::initializer {

struct PlacementSettings {
  /// The number of ranks reserved for the smallest time cluster; without a value, it follows from
  /// what the cluster costs.
  std::optional<std::size_t> reservedRanks{0};
  /// How often, at the most, layers of cells move between the ranks to level what these compute.
  std::size_t levelingRounds{0};
  /// What a step of a time cluster costs a rank besides the cells, for each configuration and layer
  /// (copy, interior) and for the faces of dynamic rupture, in the midst of the other layers: as
  /// the number of cells of the configuration of the run that take as long.
  double stepCost{0};
  /// The copy and the interior layer are one if they have fewer cells than that together (see
  /// SEISSOL_ICCOMBINE).
  std::size_t combinedCells{0};

  [[nodiscard]] bool changesPartition() const {
    return reservedRanks != std::size_t{0} || levelingRounds > 0;
  }
};

/**
 * Makes the partition take into account that a step of a time cluster costs a device a fixed time,
 * however few cells the rank has there. The partitioner only knows what the cells cost.
 *
 * The smallest time cluster takes the most steps. The partitioner spreads its cells over all ranks
 * around them; each of these pays for all steps, with small kernels beside the large ones of its
 * other clusters, and exchanges data with the others in every step. Here, some ranks are reserved
 * for these cells and the ones around them, and compute nothing else. No cell of the smallest
 * cluster is next to one of another rank then, so that its steps wait for no other rank. The
 * partitioner divides all other cells among the other ranks.
 *
 * Afterwards, layers of cells move between these other ranks, until all of them have the same to
 * compute, the steps included.
 */
class ClusterPlacement : public geometry::PartitionRefinement {
  public:
  /// `clustering` has to outlive the object. The weights of the cells have to be those of
  /// ExponentialWeights.
  ClusterPlacement(const PlacementSettings& settings, const ClusteringResult& clustering);

  void prepare(PUML::TETPartitionGraph& graph,
               std::vector<std::uint64_t>& vertexWeights,
               std::size_t weightsPerVertex,
               std::vector<double>& shares) override;
  void refine(PUML::TETPartitionGraph& graph, std::vector<int>& partition) override;

  private:
  /// the cells of this rank next to those of another one, with that rank
  using Contacts = std::vector<std::pair<std::size_t, int>>;

  /// What the ranks compute.
  struct RankCosts {
    std::vector<double> costs;
    /// for each rank and each kind of cells (see kindOf()): whether it has any
    std::vector<bool> hasKind;
  };

  /// the weight of the cells of the configuration of the run that take as long as a step of
  /// `cluster`, for a layer
  [[nodiscard]] double stepWeight(std::size_t cluster) const;
  /// the time cluster and the configuration of a cell as one number
  [[nodiscard]] std::size_t kindOf(std::size_t cell) const;

  /// finds the patches of the smallest cluster, with the cells around them; `totalWeight` is that
  /// of all cells
  void findPatches(const PUML::TETPartitionGraph& graph, double totalWeight);
  /// how many ranks to reserve for them; none if they are too much for a few ranks
  [[nodiscard]] std::size_t countReserved(double totalWeight) const;
  /// finds the ranks next to the patches
  void findNeighbors(PUML::TETPartitionGraph& graph, const std::vector<int>& partition);
  /// puts the patches onto the reserved ranks
  void placePatches(PUML::TETPartitionGraph& graph, std::vector<int>& partition);

  [[nodiscard]] RankCosts rankCosts(const PUML::TETPartitionGraph& graph,
                                    const std::vector<int>& partition,
                                    const Contacts& contacts) const;
  /// the most a rank has to compute for its share, relative to the mean; without the reserved
  /// ranks, if `others`
  [[nodiscard]] double imbalance(const std::vector<double>& costs, bool others) const;
  /// moves layers of cells between the ranks that are not reserved
  void level(PUML::TETPartitionGraph& graph, std::vector<int>& partition) const;

  PlacementSettings settings_;
  const ClusteringResult* clustering_;

  /// the weights of the cells of this rank, and what each rank is to get of all weights
  std::vector<double> weights_;
  std::vector<double> shares_;
  std::vector<bool> reserved_;
  /// the rank of each part of the partitioner
  std::vector<int> partRanks_;

  /// the cells of the smallest cluster and those around them, of all ranks
  std::vector<placement::SmallCell> cells_;
  std::vector<placement::RingCell> ring_;
  std::vector<placement::Patch> patches_;
  /// the patch of each cell of this rank, or -1
  std::vector<int> cellPatches_;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_PLACEMENT_CLUSTERPLACEMENT_H_
