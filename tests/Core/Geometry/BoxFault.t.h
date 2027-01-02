// SPDX-FileCopyrightText: 2027 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_BOXFAULT_T_H_
#define SEISSOL_TESTS_GEOMETRY_BOXFAULT_T_H_

#include "BoxMesh.t.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxGrid.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <mpi.h>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("The grid planes of a box grow from the marks to its ends" *
          doctest::test_suite("geometry")) {
  const auto planes = geometry::gridPlanes(
      {.lower = -35, .upper = 30, .marks = {-15, 15}, .size = 1.5, .growth = 1.4});
  CHECK(planes.front() == -35);
  CHECK(planes.back() == 30);
  const auto first = geometry::planeAt(planes, -15);
  const auto last = geometry::planeAt(planes, 15);
  REQUIRE(first.has_value());
  REQUIRE(last.has_value());
  CHECK(last.value() - first.value() == 20);
  CHECK_FALSE(geometry::planeAt(planes, -14.9).has_value());

  const auto sizeOf = [&](std::size_t cube) { return planes[cube + 1] - planes[cube]; };
  for (std::size_t cube = first.value() - 1; cube <= last.value(); ++cube) {
    CHECK(sizeOf(cube) == doctest::Approx(1.5));
  }
  const double growth = sizeOf(0) / sizeOf(1);
  for (std::size_t cube = 0; cube + 1 < first.value(); ++cube) {
    CHECK(sizeOf(cube) / sizeOf(cube + 1) == doctest::Approx(growth));
  }
  CHECK(growth > 1);
  CHECK(growth <= 1.4);
}

TEST_CASE("The cubes of a box are evenly spaced without room to grow" *
          doctest::test_suite("geometry")) {
  // a box that ends at its fault above (up to the rounding), and closely behind it below
  const auto planes = geometry::gridPlanes(
      {.lower = -3.5, .upper = 1e-9, .marks = {-2, 0}, .size = 1, .growth = 1.4});
  const std::vector<double> expected{-3.5, -2.75, -2, -1, 0};
  REQUIRE(planes.size() == expected.size());
  for (std::size_t i = 0; i < planes.size(); ++i) {
    CHECK(planes[i] == doctest::Approx(expected[i]));
  }
  // no marks: everywhere
  CHECK(geometry::gridPlanes({.lower = 0, .upper = 10, .marks = {}, .size = 1.1, .growth = 2})
            .size() == 10);
}

TEST_CASE("A box mesh keeps the order and the cut of its cubes" * doctest::test_suite("geometry")) {
  const auto faceMap = defaultFaceMap();
  const std::array<std::size_t, Cell::Dim> cubes{3, 2, 4};
  constexpr std::array<std::array<std::size_t, Cell::Dim>, 6> Orders{
      {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}}};
  for (const bool mirrored : {false, true}) {
    CAPTURE(mirrored);
    const geometry::BoxMeshSpec spec{.cubes = cubes,
                                     .origin = {0, 0, 0},
                                     .extent = {3, 2, 4},
                                     .periodic = {false, false, false},
                                     .boundaryTags = {{{5, 5}, {5, 5}, {5, 5}}},
                                     .group = {},
                                     .mirrored = mirrored};
    const auto reader = boxmeshtest::partitionedBox(spec, faceMap);
    const auto& vertices = reader->getVertices();
    for (const auto& element : reader->getElements()) {
      Eigen::Vector3d center = Eigen::Vector3d::Zero();
      for (const auto vertex : element.vertices) {
        center += Eigen::Vector3d(vertices[vertex].coords.data()) / Cell::NumVertices;
      }
      // the cubes along z the fastest, then y; the cell runs along the axes of its order
      const auto cube = element.globalId / Orders.size();
      const std::array<std::size_t, Cell::Dim> origin{
          cube / (cubes[1] * cubes[2]), (cube / cubes[2]) % cubes[1], cube % cubes[2]};
      for (std::size_t k = 0; k < Cell::Dim; ++k) {
        const auto d = Orders[element.globalId % Orders.size()][k];
        const double inside = 0.75 - 0.25 * static_cast<double>(k);
        CHECK(center[static_cast<Eigen::Index>(d)] ==
              doctest::Approx(static_cast<double>(origin[d]) +
                              (mirrored && origin[d] % 2 == 1 ? 1 - inside : inside)));
      }
    }
    reader->verifyMeshOrientation();
  }
}

TEST_CASE("A box mesh has a fault with cells on both sides" * doctest::test_suite("geometry")) {
  const auto faceMap = defaultFaceMap();
  constexpr double Plane = 0.5;
  for (const bool mirrored : {false, true}) {
    CAPTURE(mirrored);
    const geometry::BoxMeshSpec spec{
        .cubes = {5, 4, 4},
        .origin = {},
        .extent = {},
        .periodic = {false, false, false},
        .boundaryTags = {{{5, 5}, {5, 5}, {5, 1}}},
        .group = {},
        .planes = {{{-4, -2, -1, 0, 1, 3}, {-2.5, -0.5, Plane, 1.5, 3.5}, {-5, -3, -2, -1, 0}}},
        .mirrored = mirrored,
        .faults = {{.planes = {{{1, 4}, {2, 2}, {2, 4}}}, .tag = 70}}};
    const auto reader = boxmeshtest::partitionedBox(spec, faceMap);
    const auto& elements = reader->getElements();
    const auto& vertices = reader->getVertices();
    const auto coordinates = [&](const Element& element, std::size_t k) {
      return Eigen::Vector3d(vertices[element.vertices[k]].coords.data());
    };

    std::array<double, 2> sums{};
    auto& [faces, area] = sums;
    bool symmetric = true;
    for (const auto& element : elements) {
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if (element.boundaries[face] != FaceType::DynamicRupture) {
          continue;
        }
        CHECK(element.faultTags[face] == 70);
        std::array<Eigen::Vector3d, 3> corners;
        for (std::size_t k = 0; k < corners.size(); ++k) {
          corners[k] = coordinates(element, MeshTools::FACE2NODES[face][k]);
          CHECK(corners[k].y() == Plane);
          CHECK(corners[k].x() >= -2);
          CHECK(corners[k].x() <= 1);
          CHECK(corners[k].z() >= -2);
        }
        faces += 1;
        area += (corners[1] - corners[0]).cross(corners[2] - corners[0]).norm() / 2;
        if (element.neighbors[face].hasValue()) {
          const auto& neighbor = elements[element.neighbors[face].value()];
          const auto side =
              static_cast<std::size_t>(static_cast<unsigned char>(element.neighborSides[face]));
          CHECK(neighbor.boundaries[side] == FaceType::DynamicRupture);
          // the vertex off the fault, and its mirror image
          auto here = coordinates(element, MeshTools::FACE2MISSINGNODE[face]);
          const auto there = coordinates(neighbor, MeshTools::FACE2MISSINGNODE[side]);
          here.y() = 2 * Plane - here.y();
          symmetric = symmetric && here.isApprox(there);
        }
      }
    }
    Mpi::mpi.allreduceContainer(sums, MPI_SUM);
    // two triangles per square, and both of its sides
    CHECK(faces == doctest::Approx(2 * 2 * 3 * 2));
    CHECK(area == doctest::Approx(2 * 3 * 2));
    if (mirrored) {
      CHECK(symmetric);
    }
    reader->verifyMeshOrientation();
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_BOXFAULT_T_H_
