// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_BOXMESH_T_H_
#define SEISSOL_TESTS_GEOMETRY_BOXMESH_T_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mpi.h>
#include <vector>

namespace seissol::unit_test {

namespace boxmeshtest {

/// Leaves the cells of a mesh on the ranks that have read them, with all of them in one time
/// cluster, and those of the mesh group 2 weight-adjusted.
inline void partitionAsItLies(geometry::PUMLReader& reader) {
  const auto cells = reader.geometryMesh().numOriginalCells();
  const std::vector<std::uint64_t> weights(cells, 1);
  const std::vector<std::size_t> clusterIds(cells, 0);
  const std::vector<double> timesteps(cells, 1.0);
  const auto groups = reader.geometryMesh().data(reader.geometryArrays().group);
  std::vector<std::uint8_t> weightAdjusted(cells);
  for (std::size_t cell = 0; cell < cells; ++cell) {
    weightAdjusted[cell] = groups[cell] == 2 ? 1 : 0;
  }
  reader.partition(geometry::PUMLReader::Partitioning{.vertexWeights = weights.data(),
                                                      .weightsPerVertex = 1,
                                                      .imbalance = 0.05,
                                                      .clusterIds = clusterIds.data(),
                                                      .timesteps = timesteps.data(),
                                                      .weightAdjusted = weightAdjusted.data()},
                   "None",
                   1.0);
  reader.exchangeGhostlayerMetadata();
  reader.linearizeGhostlayer();
}

/// The box of `spec`, partitioned as it lies (every rank a slab along x, see partitionAsItLies()).
inline std::unique_ptr<geometry::PUMLReader>
    partitionedBox(const geometry::BoxMeshSpec& spec,
                   const FaceMap& faceMap,
                   const initializer::parameters::MeshTransform& transform = {},
                   const initializer::parameters::ExtrusionParameters& extrusion = {}) {
  auto reader = geometry::readBoxMesh(spec, faceMap, transform, extrusion);
  partitionAsItLies(*reader);
  return reader;
}

} // namespace boxmeshtest

TEST_CASE("A box mesh consists of the tetrahedra of its cubes" * doctest::test_suite("geometry")) {
  const auto faceMap = defaultFaceMap();
  for (const bool periodic : {false, true}) {
    CAPTURE(periodic);
    const geometry::BoxMeshSpec spec{
        .cubes = {3, 4, 5},
        .origin = {-1.0, 0.0, 2.0},
        .extent = {3.0, 2.0, 1.0},
        .periodic = {periodic, periodic, periodic},
        .boundaryTags = {{{5, 5}, {5, 5}, {5, 5}}},
        .group = [](const CoordinateT& center) { return center[1] < 1.0 ? 1 : 2; }};
    const auto reader = boxmeshtest::partitionedBox(spec, faceMap);
    const auto rank = Mpi::mpi.rank();
    const auto& elements = reader->getElements();
    const auto& vertices = reader->getVertices();

    // the cells fill the box, and each of them has a neighbor, a boundary or another rank behind
    // each face, the faces of the neighbors oriented alike
    std::array<double, 4> sums{};
    auto& [cellSum, volumeSum, boundarySum, groupTwoSum] = sums;
    for (const auto& element : elements) {
      Eigen::Matrix3d edges;
      for (std::size_t k = 1; k < Cell::NumVertices; ++k) {
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          edges(d, k - 1) =
              vertices[element.vertices[k]].coords[d] - vertices[element.vertices[0]].coords[d];
        }
      }
      cellSum += 1;
      volumeSum += std::abs(edges.determinant()) / 6;
      groupTwoSum += element.group == 2 ? 1 : 0;
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        CHECK(element.sideOrientations[face] == 0);
        if (element.neighbors[face].hasValue()) {
          const auto& neighbor = elements[element.neighbors[face].value()];
          const auto side =
              static_cast<std::size_t>(static_cast<unsigned char>(element.neighborSides[face]));
          REQUIRE(neighbor.neighbors[side].hasValue());
          CHECK(neighbor.neighbors[side].value() == element.localId);
          CHECK(neighbor.neighborSides[side] == static_cast<std::int8_t>(face));
          CHECK(element.boundaries[face] == FaceType::Regular);
        } else if (element.neighborRanks[face] != rank) {
          CHECK(element.boundaries[face] == FaceType::Regular);
        } else {
          CHECK(element.boundaries[face] == FaceType::Outflow);
          boundarySum += 1;
        }
      }
    }
    Mpi::mpi.allreduceContainer(sums, MPI_SUM);

    CHECK(cellSum == doctest::Approx(6 * 3 * 4 * 5));
    CHECK(volumeSum == doctest::Approx(3.0 * 2.0 * 1.0));
    // two triangles per square on the sides of the box
    CHECK(boundarySum == doctest::Approx(periodic ? 0 : 2 * 2 * (3 * 4 + 4 * 5 + 3 * 5)));
    CHECK(groupTwoSum == doctest::Approx(cellSum / 2));
    reader->verifyMeshOrientation();
  }
}

TEST_CASE("The cells of a box mesh and their ghosts know which of them are weight-adjusted" *
          doctest::test_suite("geometry")) {
  const auto faceMap = defaultFaceMap();
  const geometry::BoxMeshSpec spec{
      .cubes = {4, 3, 3},
      .origin = {0, 0, 0},
      .extent = {4, 3, 3},
      .periodic = {true, true, true},
      .boundaryTags = {},
      .group = [](const CoordinateT& center) { return center[1] < 1.0 ? 1 : 2; }};
  const auto reader = boxmeshtest::partitionedBox(spec, faceMap);

  std::size_t adjusted = 0;
  for (const auto& element : reader->getElements()) {
    CHECK(element.weightAdjusted == (element.group == 2));
    adjusted += element.weightAdjusted ? 1 : 0;
  }
  CHECK(Mpi::mpi.allreduce(adjusted, MPI_SUM) == 6 * 4 * 2 * 3);

  std::size_t ghosts = 0;
  for (const auto& [_, cells] : reader->getGhostlayerMetadata()) {
    for (const auto& ghost : cells) {
      CHECK(ghost.weightAdjusted == (ghost.group == 2 ? 1 : 0));
      ++ghosts;
    }
  }
  CHECK((ghosts > 0) == (Mpi::mpi.size() > 1));
}

TEST_CASE("A box mesh has the boundary tags of the ends of its axes" *
          doctest::test_suite("geometry")) {
  const auto faceMap = defaultFaceMap();
  // periodic along x with the fewest cubes, a free surface at the lower end of y and the upper
  // end of z, absorbing at the other two
  const geometry::BoxMeshSpec spec{.cubes = {2, 3, 2},
                                   .origin = {0, 0, 0},
                                   .extent = {2, 3, 2},
                                   .periodic = {true, false, false},
                                   .boundaryTags = {{{6, 6}, {1, 5}, {5, 1}}},
                                   .group = {}};
  const auto reader = boxmeshtest::partitionedBox(spec, faceMap);
  const auto rank = Mpi::mpi.rank();

  std::array<double, 3> sums{};
  auto& [freeSurface, absorbing, other] = sums;
  for (const auto& element : reader->getElements()) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (element.neighbors[face].hasValue() || element.neighborRanks[face] != rank) {
        continue;
      }
      const auto type = element.boundaries[face];
      freeSurface += type == FaceType::FreeSurface ? 1 : 0;
      absorbing += type == FaceType::Outflow ? 1 : 0;
      other += type != FaceType::FreeSurface && type != FaceType::Outflow ? 1 : 0;
    }
  }
  Mpi::mpi.allreduceContainer(sums, MPI_SUM);
  // two triangles per square: 2 x 2 squares at the ends of y, 2 x 3 at those of z
  CHECK(freeSurface == doctest::Approx(2 * (2 * 2 + 2 * 3)));
  CHECK(absorbing == doctest::Approx(2 * (2 * 2 + 2 * 3)));
  CHECK(other == doctest::Approx(0));
  reader->verifyMeshOrientation();
}

TEST_CASE("A box mesh is displaced and scaled before anything looks at it" *
          doctest::test_suite("geometry")) {
  const auto faceMap = defaultFaceMap();
  const geometry::BoxMeshSpec spec{.cubes = {2, 3, 2},
                                   .origin = {0, 0, 0},
                                   .extent = {2, 3, 2},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{5, 5}, {5, 5}, {5, 5}}},
                                   .group = {}};
  // to [1, 3] x [-3, 0] x [0, 2] first; then y and z change places, which mirrors the box
  initializer::parameters::MeshTransform transform;
  transform.displacement << 1, -3, 0;
  transform.scaling << 2, 0, 0, 0, 0, 10, 0, 3, 0;
  const CoordinateT lower{2, 0, -9};
  const CoordinateT upper{6, 20, 0};

  const auto checkBounds = [&](const auto& vertices, const auto& coordinatesOf) {
    CoordinateT min{1e10, 1e10, 1e10};
    CoordinateT max{-1e10, -1e10, -1e10};
    for (const auto& vertex : vertices) {
      const auto* xyz = coordinatesOf(vertex);
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        min[d] = std::min(min[d], xyz[d]);
        max[d] = std::max(max[d], xyz[d]);
      }
    }
    Mpi::mpi.allreduceContainer(min, MPI_MIN);
    Mpi::mpi.allreduceContainer(max, MPI_MAX);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      CHECK(min[d] == doctest::Approx(lower[d]));
      CHECK(max[d] == doctest::Approx(upper[d]));
    }
  };

  // what the time steps of the cells are computed from
  const auto unpartitioned = geometry::readBoxMesh(spec, faceMap, transform);
  checkBounds(unpartitioned->geometryMesh().vertices(),
              [](const auto& vertex) { return vertex.coordinate(); });

  const auto reader = boxmeshtest::partitionedBox(spec, faceMap, transform);
  checkBounds(reader->getVertices(), [](const auto& vertex) { return vertex.coords.data(); });
  reader->verifyMeshOrientation();
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_BOXMESH_T_H_
