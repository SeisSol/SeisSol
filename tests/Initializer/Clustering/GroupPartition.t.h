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

namespace {
// fixed costs of a cluster per step: 2 layers of 0.5; a cell costs 1 per step
seissol::initializer::FixedCostModel testModel(double layer, double otherShare = 0.65) {
  return {.update = 1.0,
          .layer = layer,
          .ruptureLayer = 0.0,
          .layersPerCluster = 2.0,
          .otherShare = otherShare};
}

// a small cluster at two steps (fixed costs 2, work 2) and a large one at one step (fixed 1,
// work 100), with the layers of testModel(0.5)
const std::vector<seissol::initializer::ClusterLoad> TestClusters{
    {.steps = 2, .cells = 1, .rupture = false}, {.steps = 1, .cells = 100, .rupture = false}};
} // namespace

TEST_CASE("GroupPartition: parsing the groups" * doctest::test_suite("initializer")) {
  using seissol::initializer::parseGroups;

  const auto groups = parseGroups("0-1:2,2:*", 3, 6);
  REQUIRE(groups.has_value());
  CHECK(groups->groupOfCluster == std::vector<std::size_t>{0, 0, 1});
  CHECK(groups->ranksOfGroup == std::vector<std::size_t>{2, 4});

  const auto counted = parseGroups("0:1,1-2:5", 3, 6);
  REQUIRE(counted.has_value());
  CHECK(counted->ranksOfGroup == std::vector<std::size_t>{1, 5});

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

  const auto groups = distributeRanks(TestClusters, {0, 1}, 10, testModel(0.5), 0.0);
  REQUIRE(groups.has_value());
  // the small cluster gets one rank, as more would not lower the costliest rank
  CHECK(groups->ranksOfGroup == std::vector<std::size_t>{1, 9});
  CHECK(groups->cost() == AbsApprox(1.0 + 100.0 / 9.0));

  // all ranks to the one group
  const auto single = distributeRanks(TestClusters, {0, 0}, 10, testModel(0.5), 0.0);
  REQUIRE(single.has_value());
  CHECK(single->ranksOfGroup == std::vector<std::size_t>{10});
  CHECK(single->cost() == AbsApprox(3.0 + 102.0 / 10.0));

  // more groups than ranks
  CHECK_FALSE(distributeRanks(TestClusters, {0, 1}, 1, testModel(0.5), 0.0).has_value());

  // an empty cluster costs nothing
  auto withEmpty = TestClusters;
  withEmpty.push_back({.steps = 0.5, .cells = 0, .rupture = false});
  CHECK(seissol::initializer::groupCost(withEmpty, 0, 2, 10, testModel(0.5)) ==
        AbsApprox(seissol::initializer::groupCost(TestClusters, 0, 1, 10, testModel(0.5))));
}

TEST_CASE("GroupPartition: choosing the groups" * doctest::test_suite("initializer")) {
  using seissol::initializer::chooseGroups;
  using seissol::initializer::groupCost;

  // with fixed costs, the small cluster goes to a rank of its own
  const auto split = chooseGroups(TestClusters, 10, testModel(0.5), 1.03);
  CHECK(split.groupOfCluster == std::vector<std::size_t>{0, 1});
  CHECK(split.ranksOfGroup == std::vector<std::size_t>{1, 9});
  CHECK(split.cost() < groupCost(TestClusters, 0, 1, 10, testModel(0.5)));

  // without, a rank of its own only costs the large cluster ranks
  const auto together = chooseGroups(TestClusters, 10, testModel(0.0), 1.03);
  CHECK(together.groupOfCluster == std::vector<std::size_t>{0, 0});
  CHECK(together.ranksOfGroup == std::vector<std::size_t>{10});

  // two clusters with as much work: balanced on ranks of their own, each would cost 22 instead of
  // 23; but then each waits for the other, and with time to spare for that, they cost more
  const std::vector<seissol::initializer::ClusterLoad> large{
      {.steps = 2, .cells = 50, .rupture = false}, {.steps = 1, .cells = 100, .rupture = false}};
  const auto balanced = chooseGroups(large, 10, testModel(0.5, 1.0), 1.03);
  CHECK(balanced.groupOfCluster == std::vector<std::size_t>{0, 1});
  CHECK(balanced.ranksOfGroup == std::vector<std::size_t>{5, 5});
  CHECK(balanced.cost() == AbsApprox(22.0));
  const auto spared = chooseGroups(large, 10, testModel(0.5), 1.03);
  CHECK(spared.groupOfCluster == std::vector<std::size_t>{0, 0});
}

} // namespace seissol::unit_test
