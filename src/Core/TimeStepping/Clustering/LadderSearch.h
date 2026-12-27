// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_LADDERSEARCH_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_LADDERSEARCH_H_

#include "Core/TimeStepping/Clustering/ClusterCostModel.h"
#include "Core/TimeStepping/Clustering/ClusteringEvaluator.h"
#include "Core/TimeStepping/LtsParameters.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::initializer {

/// What bounds a LadderSearch: the wiggle factors from `minWiggleFactor` up to 1 in steps of
/// `wiggleFactorStepsize`, the largest cluster id, and for the grid search whether it merges the
/// clusters from the top (`autoMerge`), at most at `allowedPerformanceLossRatio` times the cost of
/// the baseline.
struct SearchConstraints {
  double minWiggleFactor{1.0};
  double wiggleFactorStepsize{0.01};
  std::size_t maxClusterId{0};
  bool autoMerge{false};
  double allowedPerformanceLossRatio{1.0};
  parameters::AutoMergeCostBaseline autoMergeBaseline{
      parameters::AutoMergeCostBaseline::MaxWiggleFactor};
  /// Only the lattice search reads these: the legacy search does not choose the ladder, so
  /// it has no way to trade cluster count against fill.
  ClusterCostModel costModel{};
  std::uint64_t maxRatio{0};
};

/// What a LadderSearch decided, the same on all ranks; `cost` as ClusteringEvaluator::globalCost()
/// gives it.
struct SearchResult {
  double wiggleFactor{1.0};
  std::size_t maxClusterId{0};
  double cost{0.0};
  /// The ladder the search settled on, **complete**: one ratio per cluster boundary, with no
  /// repetition of the last entry and no terminator.
  ///
  /// The abbreviated form that `ClusteredLTS` accepts exists only between the parameter file
  /// and the search. Every search hands back a complete ladder, so that nothing downstream has
  /// to guess which of the two conventions a vector follows.
  std::vector<std::uint64_t> ratios;
};

/// Chooses the wiggle factor and the ladder of the clusters. The implementations differ in how they
/// explore, in whether the ladder is theirs to choose (LatticeDpSearch) or given by the parameters
/// (GridLadderSearch), and in what they count as the cost of a clustering.
class LadderSearch {
  public:
  LadderSearch() = default;
  virtual ~LadderSearch() = default;
  LadderSearch(const LadderSearch&) = delete;
  LadderSearch& operator=(const LadderSearch&) = delete;
  LadderSearch(LadderSearch&&) = delete;
  LadderSearch& operator=(LadderSearch&&) = delete;

  /// Collective. The clustering that it leaves in `evaluator` need not be the one it chose.
  virtual SearchResult run(ClusteringEvaluator& evaluator,
                           const SearchConstraints& constraints) = 0;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_LADDERSEARCH_H_
