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

TEST_CASE("Some ranks compute nothing but the smallest time cluster" * doctest::test_suite("mpi")) {
  const auto& mpi = seissol::Mpi::mpi;
  const auto ranks = static_cast<std::size_t>(mpi.size());
  if (ranks < 2) {
    return;
  }

  // a box of cubes of length one, of which every rank has read a slab
  const auto faceMap = defaultFaceMap();
  const geometry::BoxMeshSpec spec{.cubes = {4 * ranks, 6, 6},
                                   .origin = {0, 0, 0},
                                   .extent = {4.0 * static_cast<double>(ranks), 6, 6},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{5, 5}, {5, 5}, {5, 5}}},
                                   .group = {}};
  const auto reader = geometry::readBoxMesh(spec, faceMap);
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
  const auto sumOf = [&](const std::vector<std::uint64_t>& values) {
    return mpi.allreduce(std::accumulate(values.begin(), values.end(), std::uint64_t{0}), MPI_SUM);
  };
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

} // namespace seissol::unit_test
