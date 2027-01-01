// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/TimeStepping/Clustering/ClusterCostModel.h"
#include "Core/TimeStepping/Clustering/LadderOptimizer.h"
#include "Core/TimeStepping/Clustering/TimestepHistogram.h"
#include "TestHelper.h"

#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <vector>

namespace seissol::unit_test {

using seissol::initializer::ClusterCostModel;
using seissol::initializer::LadderConstraints;
using seissol::initializer::ladderCost;
using seissol::initializer::optimalLadder;
using seissol::initializer::TimestepHistogram;

using Ratios = std::vector<std::uint64_t>;

TEST_CASE("ClusterCostModel: the default is the legacy objective" *
          doctest::test_suite("initializer")) {
  const ClusterCostModel model{};
  CHECK(model.isUpdateCount());
  // exactly weight/updateFactor, so a search configured this way optimizes what SeisSol has
  // always optimized
  CHECK(model.clusterTerm(1234.0, 8) == 1234.0 / 8.0);
  CHECK(model.clusterTerm(0.0, 4) == 0.0);

  SUBCASE("a launch cost is paid even by an empty cluster") {
    const ClusterCostModel withLaunch{.updateCost = 1.0, .launchCost = 50.0, .fillThreshold = 0.0};
    CHECK_FALSE(withLaunch.isUpdateCount());
    CHECK(withLaunch.clusterTerm(0.0, 2) == 25.0);
  }

  SUBCASE("a fill threshold lifts underfilled clusters") {
    const ClusterCostModel withFill{.updateCost = 1.0, .launchCost = 0.0, .fillThreshold = 400.0};
    CHECK(withFill.clusterTerm(100.0, 1) == 400.0);
    CHECK(withFill.clusterTerm(900.0, 1) == 900.0);
  }

  SUBCASE("every rank pays for its launches and fills its own device") {
    const ClusterCostModel oneRank{.updateCost = 1.5, .launchCost = 300.0, .fillThreshold = 500.0};
    const auto model = oneRank.forRanks(4, 100.0);
    CHECK(model.updateCost == 1.5);
    CHECK(model.launchCost == 120000.0);
    CHECK(model.fillThreshold == 200000.0);
    CHECK(ClusterCostModel{}.forRanks(4, 100.0).isUpdateCount());

    // 600 cells on each rank cost more than a launch does and fill a device, 400 do not
    CHECK_FALSE(model.outweighs(600.0 * 4 * 100.0));
    CHECK(model.outweighs(400.0 * 4 * 100.0));
    // a value for the whole mesh, in units of the vertex weights, taken as one for each rank
    const ClusterCostModel wholeMesh{.updateCost = 1.0, .launchCost = 2.3e7, .fillThreshold = 0.0};
    CHECK(wholeMesh.forRanks(64, 100.0).outweighs(8.9e9));
    CHECK_FALSE(wholeMesh.outweighs(8.9e9));
    CHECK_FALSE(ClusterCostModel{}.outweighs(0.0));
  }
}

TEST_CASE("TimestepHistogram: binning" * doctest::test_suite("initializer")) {
  const auto timesteps = std::vector<double>{1.0, 1.5, 2.0, 3.9, 4.0, 100.0};
  const auto costs = std::vector<std::uint64_t>{1, 2, 4, 8, 16, 32};

  const auto histogram = TimestepHistogram::fromCells(timesteps, costs, 1.0, 4);
  CHECK(histogram.maxIndex() == 4);
  CHECK(histogram.totalWeight() == AbsApprox(63.0));

  CHECK(histogram.weightBelow(0) == AbsApprox(0.0));
  CHECK(histogram.weightBelow(1) == AbsApprox(0.0));
  CHECK(histogram.weightIn(1, 2) == AbsApprox(3.0));  // 1.0 and 1.5
  CHECK(histogram.weightIn(2, 3) == AbsApprox(4.0));  // 2.0
  CHECK(histogram.weightIn(3, 4) == AbsApprox(8.0));  // 3.9
  CHECK(histogram.weightIn(4, 5) == AbsApprox(48.0)); // 4.0 and the clamped 100.0

  SUBCASE("indices above the range are folded into the top bin, not wrapped") {
    const auto narrow = TimestepHistogram::fromCells(timesteps, costs, 1.0, 2);
    CHECK(narrow.maxIndex() == 2);
    CHECK(narrow.totalWeight() == AbsApprox(63.0));
    CHECK(narrow.weightIn(2, 3) == AbsApprox(60.0));
  }

  SUBCASE("querying past the end saturates") {
    CHECK(histogram.weightBelow(9999) == AbsApprox(histogram.totalWeight()));
  }

  SUBCASE("reducing over a single rank changes nothing") {
    auto reduced = histogram;
    reduced.reduce(MPI_COMM_SELF);
    CHECK(reduced.cumulative() == histogram.cumulative());
  }
}

TEST_CASE("optimalLadder: degenerate inputs" * doctest::test_suite("initializer")) {
  const auto timesteps = std::vector<double>{1.0, 1.0, 1.0};
  const auto costs = std::vector<std::uint64_t>{5, 5, 5};
  const auto histogram = TimestepHistogram::fromCells(timesteps, costs, 1.0, 8);

  SUBCASE("everything in one bin gives a single cluster") {
    const auto result =
        optimalLadder(histogram,
                      ClusterCostModel{},
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 8, .maxRatio = 0});
    CHECK(result.ratios.empty());
    CHECK(result.cost == AbsApprox(15.0));
  }

  SUBCASE("a single admissible cluster leaves no choice") {
    const auto result =
        optimalLadder(histogram,
                      ClusterCostModel{},
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 1, .maxRatio = 0});
    CHECK(result.ratios.empty());
  }

  SUBCASE("maxIndex of one collapses the lattice") {
    const auto narrow = TimestepHistogram::fromCells(timesteps, costs, 1.0, 1);
    const auto result =
        optimalLadder(narrow,
                      ClusterCostModel{},
                      1.0,
                      LadderConstraints{.maxIndex = 1, .maxClusterCount = 8, .maxRatio = 0});
    CHECK(result.ratios.empty());
  }
}

TEST_CASE("optimalLadder: splitting a bimodal distribution" * doctest::test_suite("initializer")) {
  // half the work at the finest timestep, half at eight times that
  const auto timesteps = std::vector<double>{1.0, 1.0, 8.0, 8.0};
  const auto costs = std::vector<std::uint64_t>{100, 100, 100, 100};
  const auto histogram = TimestepHistogram::fromCells(timesteps, costs, 1.0, 8);

  SUBCASE("update counting takes the direct jump") {
    const auto result =
        optimalLadder(histogram,
                      ClusterCostModel{},
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 8, .maxRatio = 0});
    // 200/1 + 200/8; going via an intermediate empty rung costs the same, so the tie-break
    // towards fewer clusters has to pick the two-cluster ladder
    CHECK(result.ratios == Ratios{8});
    CHECK(result.cost == AbsApprox(225.0));
    CHECK(ladderCost(histogram, ClusterCostModel{}, 1.0, result.ratios) == AbsApprox(result.cost));
  }

  SUBCASE("a ratio cap forces the ladder through intermediate rungs") {
    const auto result =
        optimalLadder(histogram,
                      ClusterCostModel{},
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 8, .maxRatio = 2});
    CHECK(result.ratios == Ratios{2, 2, 2});
    // the intermediate clusters are empty, so update counting charges nothing for them
    CHECK(result.cost == AbsApprox(225.0));
  }

  SUBCASE("a launch cost makes empty intermediate rungs unaffordable") {
    const ClusterCostModel model{.updateCost = 1.0, .launchCost = 60.0, .fillThreshold = 0.0};
    const auto capped =
        optimalLadder(histogram,
                      model,
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 8, .maxRatio = 2});
    const auto free =
        optimalLadder(histogram,
                      model,
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 8, .maxRatio = 0});
    CHECK(free.ratios == Ratios{8});
    CHECK(free.cost < capped.cost);
  }

  SUBCASE("the same mesh on more ranks takes a coarser ladder") {
    // the work of a cluster is shared by the ranks, its launches are not
    const ClusterCostModel oneRank{.updateCost = 1.0, .launchCost = 1.0, .fillThreshold = 0.0};
    const LadderConstraints constraints{.maxIndex = 8, .maxClusterCount = 8, .maxRatio = 0};
    const auto on = [&](std::size_t ranks) {
      return optimalLadder(histogram, oneRank.forRanks(ranks, 1.0), 1.0, constraints);
    };
    CHECK(on(1).ratios == Ratios{8});
    CHECK(on(1000).ratios == on(1).ratios); // one cluster of all cells: 400, two: 225 + 9/8 ranks
    CHECK(on(2000).ratios.empty());
  }

  SUBCASE("the cluster budget is respected") {
    const auto result =
        optimalLadder(histogram,
                      ClusterCostModel{},
                      1.0,
                      LadderConstraints{.maxIndex = 8, .maxClusterCount = 2, .maxRatio = 2});
    CHECK(result.ratios.size() + 1 <= 2);
  }
}

TEST_CASE("optimalLadder: every ratio is a proper divisor step" *
          doctest::test_suite("initializer")) {
  const auto timesteps = std::vector<double>{1.0, 2.0, 3.0, 5.0, 7.0, 11.0, 13.0, 17.0, 23.0};
  const auto costs = std::vector<std::uint64_t>{9, 8, 7, 6, 5, 4, 3, 2, 1};
  const auto histogram = TimestepHistogram::fromCells(timesteps, costs, 1.0, 24);

  for (const auto& model : std::vector<ClusterCostModel>{
           ClusterCostModel{},
           ClusterCostModel{.updateCost = 1.0, .launchCost = 3.0, .fillThreshold = 0.0},
           ClusterCostModel{.updateCost = 2.0, .launchCost = 1.0, .fillThreshold = 6.0}}) {
    const auto result =
        optimalLadder(histogram,
                      model,
                      1.0,
                      LadderConstraints{.maxIndex = 24, .maxClusterCount = 8, .maxRatio = 0});
    std::uint64_t updateFactor = 1;
    for (const auto ratio : result.ratios) {
      CHECK(ratio >= 2);
      updateFactor *= ratio;
    }
    CHECK(updateFactor <= 24);
    CHECK(ladderCost(histogram, model, 1.0, result.ratios) == AbsApprox(result.cost));
  }
}

} // namespace seissol::unit_test
