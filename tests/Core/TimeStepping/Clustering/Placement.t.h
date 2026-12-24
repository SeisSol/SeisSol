// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigRegistry.h"
#include "Core/TimeStepping/Clustering/Placement/CellPatches.h"
#include "Core/TimeStepping/Clustering/Placement/RankLeveling.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <set>
#include <vector>

namespace seissol::unit_test {

namespace placementtest {
using namespace seissol::initializer::placement;

/// a cell with some of its neighbors
inline SmallCell smallCell(std::uint64_t id,
                           const std::vector<std::uint64_t>& neighbors,
                           double weight = 1,
                           ConfigId config = 0,
                           bool rupture = false) {
  SmallCell cell{.id = id, .weight = weight, .config = config, .rupture = rupture};
  std::ranges::copy(neighbors, cell.neighbors.begin());
  return cell;
}

/// `count` patches in a row, a unit apart, of the same weight
inline std::vector<Patch> patchRow(std::size_t count, double weight) {
  std::vector<Patch> patches(count);
  for (std::size_t i = 0; i < count; ++i) {
    patches[i].cells = {i};
    patches[i].weight = weight;
    patches[i].configs = {0};
    patches[i].center = {static_cast<double>(i), 0, 0};
  }
  return patches;
}

using Ranks = std::vector<std::size_t>;
} // namespace placementtest

TEST_CASE("Patches of the smallest time cluster" * doctest::test_suite("initializer")) {
  using namespace placementtest;
  // 3, 4 and 9 touch each other, and cells of other clusters; 6 touches only such cells
  auto cells = std::vector<SmallCell>{smallCell(3, {1, 4}, 10),
                                      smallCell(4, {3, 7, 9}, 20, 1),
                                      smallCell(6, {5, 7, 8}, 40),
                                      smallCell(9, {4}, 80, 0, true)};
  cells[0].center = {1, 0, 0};
  cells[3].center = {5, 3, 0};
  const auto patches = connectedPatches(cells);
  REQUIRE(patches.size() == 2);
  CHECK(patches[0].cells == std::vector<std::size_t>{0, 1, 3});
  CHECK(patches[0].weight == 110);
  CHECK(patches[0].configs == std::set<ConfigId>{0, 1});
  CHECK(patches[0].rupture);
  CHECK(patches[0].center[0] == doctest::Approx(2));
  CHECK(patches[0].center[1] == doctest::Approx(1));
  CHECK(patches[1].cells == std::vector<std::size_t>{2});
  CHECK(patches[1].weight == 40);
  CHECK_FALSE(patches[1].rupture);

  // half of the weight each, and two configurations and faces of dynamic rupture on every rank
  CHECK(sharedCost(patches, 2, {.layer = 1000}) == doctest::Approx(3075));
}

TEST_CASE("The cells around the patches of the smallest time cluster" *
          doctest::test_suite("initializer")) {
  using namespace placementtest;
  // the patches 2, 4 and 6 with a cell between each two of them, and 20 with 21 behind two faces
  const std::vector<SmallCell> cells{smallCell(2, {1, 3}, 100),
                                     smallCell(4, {3, 5}, 200),
                                     smallCell(6, {5, 7, 9}, 300),
                                     smallCell(20, {21, 21}, 400)};
  CHECK(ringOf(cells) == std::vector<std::uint64_t>{1, 3, 5, 7, 9, 21});
  const std::vector<RingCell> ring{{.id = 1, .weight = 1},
                                   {.id = 3, .weight = 2},
                                   {.id = 5, .weight = 4},
                                   {.id = 7, .weight = 8},
                                   {.id = 9, .weight = 16},
                                   {.id = 21, .weight = 32}};
  const auto patches = connectedPatches(cells);
  REQUIRE(patches.size() == 4);

  SUBCASE("patches with a common neighbor become one") {
    const auto result = withRing(patches, cells, ring, 1000);
    REQUIRE(result.size() == 2);
    CHECK(result[0].cells == std::vector<std::size_t>{0, 1, 2});
    CHECK(result[0].ring == std::vector<std::size_t>{0, 1, 2, 3, 4});
    CHECK(result[0].weight == 631);
    CHECK(result[1].cells == std::vector<std::size_t>{3});
    CHECK(result[1].ring == std::vector<std::size_t>{5});
    CHECK(result[1].weight == 432);
  }
  SUBCASE("unless they are too heavy together") {
    const auto result = withRing(patches, cells, ring, 400);
    REQUIRE(result.size() == 3);
    CHECK(result[0].cells == std::vector<std::size_t>{0, 1});
    CHECK(result[1].cells == std::vector<std::size_t>{2});
    // the cell between the two goes along with one of them
    CHECK(result[0].ring.size() + result[1].ring.size() == 5);
    CHECK(result[0].weight + result[1].weight == 631);
  }
}

TEST_CASE("Ranks share the patches of the smallest time cluster" *
          doctest::test_suite("initializer")) {
  using namespace placementtest;

  SUBCASE("evenly, next to each other") {
    const auto patches = patchRow(8, 100);
    CHECK(dividePatches(patches, 1, {.layer = 1000}) == Ranks(8, 0));
    CHECK(dividePatches(patches, 2, {.layer = 1000}) == Ranks{0, 0, 0, 0, 1, 1, 1, 1});
    CHECK(dividePatches(patches, 4, {.layer = 1000}) == Ranks{0, 0, 1, 1, 2, 2, 3, 3});
  }
  SUBCASE("a rank with faces of dynamic rupture gets less of the others") {
    auto patches = patchRow(11, 100);
    patches[3].rupture = patches[4].rupture = true;
    // 2200 for the first rank without any other patch, and 1900 for the second one with all of them
    CHECK(dividePatches(patches, 2, {.layer = 1000}) == Ranks{1, 1, 1, 0, 0, 1, 1, 1, 1, 1, 1});
    // 700 for both
    CHECK(dividePatches(patches, 2, {.layer = 100}) == Ranks{0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1});
  }
  SUBCASE("several ranks get many of these faces") {
    auto patches = patchRow(8, 1000);
    for (std::size_t i = 0; i < 6; ++i) {
      patches[i].rupture = true;
    }
    // 6200 for one rank with all of them, 2200 for each of three, and 2100 for the last one
    CHECK(dividePatches(patches, 4, {.layer = 100}) == Ranks{0, 0, 1, 1, 2, 2, 3, 3});
    // as each of them pays for the steps, two take next to nothing off the first one here
    CHECK(dividePatches(patches, 3, {.layer = 100000}) == Ranks{0, 0, 0, 0, 0, 0, 1, 2});
  }
  SUBCASE("the ranks next to the patches cost something, too") {
    auto patches = patchRow(8, 100);
    // a rank next to each of the first three patches, and one next to all others
    for (int i = 0; i < 8; ++i) {
      patches[i].neighbors = {{std::min(i, 3), 2}};
    }
    CHECK(dividePatches(patches, 2, {.layer = 1000}) == Ranks{0, 0, 0, 0, 1, 1, 1, 1});
    // 900 and 700
    CHECK(dividePatches(patches, 2, {.layer = 1000, .neighbor = 200}) ==
          Ranks{0, 0, 0, 1, 1, 1, 1, 1});
  }
  SUBCASE("all patches next to the same rank go to one of them if possible") {
    auto patches = patchRow(8, 100);
    // two ranks in turns, and a few faces towards a third one
    for (int i = 0; i < 8; ++i) {
      patches[i].neighbors = {{5 + (i % 2), 3}, {9, 1}};
    }
    CHECK(dividePatches(patches, 2, {.layer = 1000, .neighbor = 100}) ==
          Ranks{0, 1, 0, 1, 0, 1, 0, 1});
  }
}

TEST_CASE("Layers of cells level the costs of the ranks" * doctest::test_suite("initializer")) {
  using namespace placementtest;
  std::vector<Layer> layers;
  // `count` layers in both directions between two ranks
  const auto connect = [&](int lower, int upper, std::size_t count) {
    for (std::size_t kind = 0; kind < count; ++kind) {
      layers.push_back({.from = lower, .to = upper, .kind = kind, .weight = 10});
      layers.push_back({.from = upper, .to = lower, .kind = kind, .weight = 10});
    }
  };
  using Costs = std::vector<double>;
  const auto level = [&](Costs costs, const Costs& shares) {
    for (const auto index : levelingLayers(costs, shares, layers)) {
      costs[layers[index].from] -= layers[index].weight;
      costs[layers[index].to] += layers[index].weight;
    }
    return costs;
  };
  const Costs four(4, 0.25);

  SUBCASE("across ranks that have their share already") {
    connect(0, 1, 6);
    connect(1, 2, 6);
    connect(2, 3, 6);
    CHECK(level({150, 100, 100, 50}, four) == Costs{100, 100, 100, 100});
  }
  SUBCASE("most of it where the most layers are") {
    connect(0, 2, 1);
    connect(2, 3, 1);
    connect(0, 1, 3);
    connect(1, 3, 3);
    CHECK(level({140, 100, 100, 60}, four) == Costs{100, 100, 100, 100});
    // three layers by rank 1, and then one by rank 2
    const auto moving = levelingLayers({140, 100, 100, 60}, four, layers);
    REQUIRE(moving.size() == 8);
    const auto isBy = [&](std::size_t index, int rank) {
      return layers[index].from == rank || layers[index].to == rank;
    };
    CHECK(isBy(moving.front(), 1));
    CHECK(isBy(moving.back(), 2));
  }
  SUBCASE("in proportion to their shares") {
    connect(0, 1, 10);
    CHECK(level({130, 70}, {0.4, 0.6}) == Costs{80, 120});
  }
  SUBCASE("only among ranks that layers connect") {
    connect(0, 1, 6);
    connect(2, 3, 6);
    CHECK(level({150, 50, 80, 20}, four) == Costs{100, 100, 50, 50});
  }
  SUBCASE("as a whole, if that comes closer") {
    layers = {{.from = 0, .to = 1, .kind = 0, .weight = 30},
              {.from = 0, .to = 1, .kind = 1, .weight = 12},
              {.from = 0, .to = 1, .kind = 2, .weight = 4}};
    CHECK(level({110, 90}, {0.5, 0.5}) == Costs{98, 102});
    CHECK(level({120, 80}, {0.5, 0.5}) == Costs{90, 110});
    CHECK(level({90, 110}, {0.5, 0.5}) == Costs{90, 110});
  }
  SUBCASE("not without layers") {
    CHECK(level({150, 100, 100, 50}, four) == Costs{150, 100, 100, 50});
  }
}

} // namespace seissol::unit_test
