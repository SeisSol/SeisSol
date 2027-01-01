// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Initializer/Clustering/GroupPartition.h"
#include "TestHelper.h"

#include <cstddef>
#include <vector>

namespace seissol::unit_test {

// fixed costs of a cluster per step: 2 layers of 0.5; a cell costs 1 per step
inline seissol::initializer::FixedCostModel groupTestModel(double layer, double otherShare = 0.65) {
  return {.update = 1.0,
          .layer = layer,
          .ruptureLayer = 0.0,
          .layersPerCluster = 2.0,
          .otherShare = otherShare,
          .border = 0.0};
}

// a small cluster at two steps (fixed costs 2, work 2) and a large one at one step (fixed 1,
// work 100), with the layers of groupTestModel(0.5)
inline const std::vector<seissol::initializer::ClusterLoad> GroupTestClusters{
    {.steps = 2, .cells = 1, .rupture = false}, {.steps = 1, .cells = 100, .rupture = false}};

TEST_CASE("GroupPartition: parsing the groups" * doctest::test_suite("initializer")) {
  using seissol::initializer::parseGroups;

  const auto groups = parseGroups("0-1:2,2:*", 3, 6);
  REQUIRE(groups.has_value());
  CHECK(groups.value().groupOfCluster == std::vector<std::size_t>{0, 0, 1});
  CHECK(groups.value().ranksOfGroup == std::vector<std::size_t>{2, 4});

  const auto counted = parseGroups("0:1,1-2:5", 3, 6);
  REQUIRE(counted.has_value());
  CHECK(counted.value().ranksOfGroup == std::vector<std::size_t>{1, 5});

  // a gap, an overlap, a cluster too many, ranks that do not sum up, no ranks, two rests
  CHECK_FALSE(parseGroups("0:1,2:*", 3, 6).has_value());
  CHECK_FALSE(parseGroups("0-1:1,1-2:*", 3, 6).has_value());
  CHECK_FALSE(parseGroups("0-3:6", 3, 6).has_value());
  CHECK_FALSE(parseGroups("0:1,1-2:4", 3, 6).has_value());
  CHECK_FALSE(parseGroups("0:0,1-2:*", 3, 6).has_value());
  CHECK_FALSE(parseGroups("0:*,1-2:*", 3, 6).has_value());
  CHECK_FALSE(parseGroups("0:6,1-2:*", 3, 6).has_value());
  CHECK_FALSE(parseGroups("model", 3, 6).has_value());
}

TEST_CASE("GroupPartition: distributing the ranks" * doctest::test_suite("initializer")) {
  using seissol::initializer::distributeRanks;

  const auto groups = distributeRanks(GroupTestClusters, {0, 1}, 10, 1, groupTestModel(0.5), 0.0);
  REQUIRE(groups.has_value());
  // the small cluster gets one rank, as more would not lower the costliest rank
  CHECK(groups.value().ranksOfGroup == std::vector<std::size_t>{1, 9});
  CHECK(groups.value().cost() == AbsApprox(1.0 + 100.0 / 9.0));

  // all ranks to the one group
  const auto single = distributeRanks(GroupTestClusters, {0, 0}, 10, 1, groupTestModel(0.5), 0.0);
  REQUIRE(single.has_value());
  CHECK(single.value().ranksOfGroup == std::vector<std::size_t>{10});
  CHECK(single.value().cost() == AbsApprox(3.0 + 102.0 / 10.0));

  // more groups than ranks
  CHECK_FALSE(
      distributeRanks(GroupTestClusters, {0, 1}, 1, 1, groupTestModel(0.5), 0.0).has_value());

  // an empty cluster costs nothing
  auto withEmpty = GroupTestClusters;
  withEmpty.push_back({.steps = 0.5, .cells = 0, .rupture = false});
  CHECK(
      seissol::initializer::groupCost(withEmpty, 0, 2, 10, groupTestModel(0.5)) ==
      AbsApprox(seissol::initializer::groupCost(GroupTestClusters, 0, 1, 10, groupTestModel(0.5))));
}

TEST_CASE("GroupPartition: choosing the groups" * doctest::test_suite("initializer")) {
  using seissol::initializer::chooseGroups;
  using seissol::initializer::groupCost;

  // with fixed costs, the small cluster goes to a rank of its own
  const auto split = chooseGroups(GroupTestClusters, 10, 1, groupTestModel(0.5), 1.03);
  CHECK(split.groupOfCluster == std::vector<std::size_t>{0, 1});
  CHECK(split.ranksOfGroup == std::vector<std::size_t>{1, 9});
  CHECK(split.cost() < groupCost(GroupTestClusters, 0, 1, 10, groupTestModel(0.5)));

  // without, a rank of its own only costs the large cluster ranks
  const auto together = chooseGroups(GroupTestClusters, 10, 1, groupTestModel(0.0), 1.03);
  CHECK(together.groupOfCluster == std::vector<std::size_t>{0, 0});
  CHECK(together.ranksOfGroup == std::vector<std::size_t>{10});

  // two clusters with as much work: balanced on ranks of their own, each would cost 22 instead of
  // 23; but then each waits for the other, and with time to spare for that, they cost more
  const std::vector<seissol::initializer::ClusterLoad> large{
      {.steps = 2, .cells = 50, .rupture = false}, {.steps = 1, .cells = 100, .rupture = false}};
  const auto balanced = chooseGroups(large, 10, 1, groupTestModel(0.5, 1.0), 1.03);
  CHECK(balanced.groupOfCluster == std::vector<std::size_t>{0, 1});
  CHECK(balanced.ranksOfGroup == std::vector<std::size_t>{5, 5});
  CHECK(balanced.cost() == AbsApprox(22.0));
  const auto spared = chooseGroups(large, 10, 1, groupTestModel(0.5), 1.03);
  CHECK(spared.groupOfCluster == std::vector<std::size_t>{0, 0});

  // a wide border between the clusters costs both groups more than the fixed costs they save
  auto bordered = GroupTestClusters;
  bordered[0].borderFaces = 50;
  auto withBorder = groupTestModel(0.5);
  withBorder.border = 1.0;
  CHECK(chooseGroups(bordered, 10, 1, withBorder, 1.03).groupOfCluster ==
        std::vector<std::size_t>{0, 0});
  // without costs for it, the small cluster still goes to a rank of its own
  CHECK(chooseGroups(bordered, 10, 1, groupTestModel(0.5), 1.03).groupOfCluster ==
        std::vector<std::size_t>{0, 1});
}

TEST_CASE("GroupPartition: placing the groups on the ranks" * doctest::test_suite("initializer")) {
  using seissol::initializer::placeGroups;

  seissol::initializer::PartitionGroups groups;
  groups.groupOfCluster = {0, 1, 2};
  groups.ranksOfGroup = {1, 2, 5};
  groups.main = 2;
  // two nodes of four ranks each
  const std::vector<int> nodeOfRank{0, 0, 0, 0, 4, 4, 4, 4};

  const auto blocks = placeGroups(groups, nodeOfRank, false);
  CHECK(blocks[0] == std::vector<int>{0});
  CHECK(blocks[1] == std::vector<int>{1, 2});
  CHECK(blocks[2] == std::vector<int>{3, 4, 5, 6, 7});

  // the small groups round-robin over the nodes, the main group on the ranks left
  const auto spread = placeGroups(groups, nodeOfRank, true);
  CHECK(spread[0] == std::vector<int>{0});
  CHECK(spread[1] == std::vector<int>{4, 1});
  CHECK(spread[2] == std::vector<int>{2, 3, 5, 6, 7});
}

} // namespace seissol::unit_test
