// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/Clustering.h"
#include "Core/TimeStepping/Clustering/Placement/ClusterPlacement.h"

#include <PUML/PartitionGraph.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <set>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace clusterplacementtest {

/// a box of cubes of length one, of which every rank has read a slab
inline auto boxOfCubes(std::array<std::size_t, Cell::Dim> cubes) {
  const geometry::BoxMeshSpec spec{.cubes = cubes,
                                   .origin = {0, 0, 0},
                                   .extent = {static_cast<double>(cubes[0]),
                                              static_cast<double>(cubes[1]),
                                              static_cast<double>(cubes[2])},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{5, 5}, {5, 5}, {5, 5}}},
                                   .group = {}};
  return geometry::readBoxMesh(spec, defaultFaceMap());
}

/// the sum over all cells of all ranks
inline std::uint64_t sumOf(const std::vector<std::uint64_t>& values) {
  return seissol::Mpi::mpi.allreduce(
      std::accumulate(values.begin(), values.end(), std::uint64_t{0}), MPI_SUM);
}

} // namespace clusterplacementtest

TEST_CASE("Some ranks compute nothing but the smallest time cluster" * doctest::test_suite("mpi")) {
  using namespace clusterplacementtest;
  const auto& mpi = seissol::Mpi::mpi;
  const auto ranks = static_cast<std::size_t>(mpi.size());
  if (ranks < 2) {
    return;
  }

  const auto reader = boxOfCubes({4 * ranks, 6, 6});
  auto graph = PUML::TETPartitionGraph(reader->topologyMesh());
  const auto cells = graph.localVertexCount();
  std::vector<double> centers;
  graph.geometricCoordinates(centers);
  const auto coordinate = [&](std::size_t cell, std::size_t axis) {
    return centers[(cell * Cell::Dim) + axis];
  };

  // the smallest cluster, with four steps for one of the other: two spots far from each other, or
  // half of the box
  bool large = false;
  SUBCASE("a few cells") {}
  SUBCASE("many cells") { large = true; }
  const auto isSmall = [&](std::size_t cell) {
    const auto distance = [&](double x, double y, double z) {
      return std::hypot(coordinate(cell, 0) - x, coordinate(cell, 1) - y, coordinate(cell, 2) - z);
    };
    return large
               ? coordinate(cell, 1) < 3
               : distance(2, 3, 3) < 1 || distance(4.0 * static_cast<double>(ranks) - 1, 1, 3) < 1;
  };
  initializer::ClusteringResult clustering;
  clustering.ratios = {4};
  clustering.elementCost = 100;
  clustering.configs.assign(cells, ConfigId{0});
  clustering.ruptureFaces.assign(cells, 0);
  std::vector<std::uint64_t> weights(cells);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    clustering.clusterIds.push_back(isSmall(cell) ? 0 : 1);
    weights[cell] = isSmall(cell) ? 400 : 100;
  }
  const auto totalWeight = sumOf(weights);

  initializer::ClusterPlacement placement(
      {.reservedRanks = std::nullopt, .levelingRounds = 40, .stepCost = 5}, clustering);
  std::vector<double> shares(ranks, 1.0 / static_cast<double>(ranks));
  auto partitionerWeights = weights;
  placement.prepare(graph, partitionerWeights, 1, shares);
  CHECK(std::accumulate(shares.begin(), shares.end(), 0.0) == doctest::Approx(1));

  if (large) {
    CHECK(shares.size() == ranks);
    CHECK(partitionerWeights == weights);
    return;
  }
  // one rank is reserved, and the partitioner need not care about its cells
  const auto reserved = static_cast<int>(ranks / 2);
  REQUIRE(shares.size() == ranks - 1);
  const auto otherWeight = sumOf(partitionerWeights);
  CHECK(otherWeight < totalWeight);

  // the partitioner did a bad job: the first part has much more than the others
  const auto parts = static_cast<int>(shares.size());
  std::vector<int> partition(cells);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    const auto place = coordinate(cell, 0) / (4.0 * static_cast<double>(ranks));
    partition[cell] = std::min(parts - 1, static_cast<int>(place * place * parts));
  }
  placement.refine(graph, partition);

  // all cells of the smallest cluster are there, with those around them only
  std::set<std::size_t> besideSmall;
  std::set<std::size_t> besideOthers;
  graph.forEachLocalEdges<int>(
      [&](int /*fid*/, int cell) {
        return (2 * partition[cell]) + static_cast<int>(clustering.clusterIds[cell]);
      },
      [&](int /*fid*/, int cell, const int& there, const int& here, int /*eid*/) {
        (there % 2 == 0 ? besideSmall : besideOthers).insert(static_cast<std::size_t>(cell));
        if (here % 2 == 0) {
          CHECK(there / 2 == reserved);
        }
      });
  std::vector<double> costs(ranks, 0);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    REQUIRE(partition[cell] >= 0);
    REQUIRE(partition[cell] < static_cast<int>(ranks));
    costs[partition[cell]] += static_cast<double>(weights[cell]);
    const bool goesAlong = clustering.clusterIds[cell] == 0 || besideSmall.contains(cell);
    CHECK((partition[cell] == reserved) == goesAlong);
    CHECK((partitionerWeights[cell] == 0) == goesAlong);
  }

  // the other ranks have about the same
  mpi.allreduceContainer(costs, MPI_SUM);
  CHECK(costs[reserved] == doctest::Approx(static_cast<double>(totalWeight - otherWeight)));
  costs.erase(costs.begin() + reserved);
  const auto mean = static_cast<double>(otherWeight) / static_cast<double>(parts);
  CHECK(*std::ranges::max_element(costs) < 1.1 * mean);
  CHECK(*std::ranges::min_element(costs) > 0.9 * mean);
}

TEST_CASE("The number of ranks for the smallest time cluster" * doctest::test_suite("mpi")) {
  using namespace clusterplacementtest;
  const auto reader = boxOfCubes({12, 6, 6});
  auto graph = PUML::TETPartitionGraph(reader->topologyMesh());
  const auto cells = graph.localVertexCount();
  std::vector<double> centers;
  graph.geometricCoordinates(centers);

  // the cells of every third cube along each axis are in the smallest cluster, whose steps are much
  // more frequent than those of the cells around them
  initializer::ClusteringResult clustering;
  clustering.ratios = {64};
  clustering.elementCost = 100;
  clustering.configs.assign(cells, ConfigId{0});
  clustering.ruptureFaces.assign(cells, 0);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    const auto* center = &centers[cell * Cell::Dim];
    clustering.clusterIds.push_back(
        std::all_of(center,
                    center + Cell::Dim,
                    [](double x) { return static_cast<std::size_t>(x) % 3 == 1; })
            ? 0
            : 1);
  }

  // The partition is one for 40 ranks here. What the partitioner need not care about any more are
  // the cells of the smallest cluster and those around them.
  constexpr std::size_t Ranks = 40;
  std::vector<std::uint64_t> weights(cells, 100);
  const auto reserve = [&](std::optional<std::size_t> reservedRanks, double stepCost) {
    initializer::ClusterPlacement placement(
        {.reservedRanks = reservedRanks, .levelingRounds = 0, .stepCost = stepCost}, clustering);
    std::vector<double> shares(Ranks, 1.0 / static_cast<double>(Ranks));
    auto others = weights;
    placement.prepare(graph, others, 1, shares);
    return std::pair(Ranks - shares.size(), sumOf(others));
  };
  std::vector<std::uint64_t> isSmall;
  isSmall.reserve(clustering.clusterIds.size());
  for (const auto cluster : clustering.clusterIds) {
    isSmall.push_back(cluster == 0 ? 1 : 0);
  }
  const auto smallCells = static_cast<double>(sumOf(isSmall));
  const auto otherWeight = static_cast<double>(reserve(1, 0).second);
  const auto ringWeight = static_cast<double>(sumOf(weights)) - (100 * smallCells) - otherWeight;
  REQUIRE(smallCells > 0);
  REQUIRE(ringWeight > 0);
  // all cells of the smallest cluster, with those around them, get `share` of the whole weight
  const auto weigh = [&](double share) {
    const auto weight = ((share / (1 - share) * otherWeight) - ringWeight) / smallCells;
    REQUIRE(weight > 0);
    for (std::size_t cell = 0; cell < cells; ++cell) {
      weights[cell] = isSmall[cell] == 1 ? static_cast<std::uint64_t>(weight) : 100;
    }
  };

  SUBCASE("follows from the share of the cells") {
    weigh(0.2);
    CHECK(reserve(std::nullopt, 0).first == 8);
  }
  SUBCASE("is smaller, if each of them has to pay for the same steps") {
    weigh(0.2);
    CHECK(reserve(std::nullopt, 1e6).first == 4);
  }
  SUBCASE("is zero, if there are too many cells") {
    weigh(0.4);
    CHECK(reserve(std::nullopt, 0).first == 0);
    CHECK(reserve(std::nullopt, 1e6).first == 0);
  }
  SUBCASE("can be set") {
    weigh(0.4);
    CHECK(reserve(5, 0).first == 5);
  }
}

} // namespace seissol::unit_test
