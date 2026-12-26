// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_HIGHORDERPUML_T_H_
#define SEISSOL_TESTS_GEOMETRY_HIGHORDERPUML_T_H_

// The cells of a higher order of a mesh file as PUMGen writes it: the vertices in /geometry, the
// other nodes of every cell in /geometry_ho, in the order of gmsh, with /geometry_ho_offsets and
// /order. cube2-*.h5 are the cube [0,1]^3 of 2^3 hexahedra cut into six tetrahedra each, with its
// vertices moved by a smooth map (highorderpumltest::warp; written by makecube_ho.py of
// davschneller/nodal). In o2-straight, the other nodes lie on the straight-sided cells through the
// moved vertices; in o2-permuted and o3, they are where the map puts the nodes of the straight
// cells of the unmoved cube, so that the cells are curved, and every node of every cell is known
// here without the file. The vertices of every cell are rotated by one place (o2-permuted, which
// also turns the cells inside out) or two (o3) against the order the cube is built in, so that the
// reader has to put the nodes into its own vertex order.

#include <doctest.h>

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Geometry/PartitioningLib.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "TestHelper.h"
#include "VertexOrderInvariance.t.h"

#include <Eigen/Core>
#include <PUML/Hdf5Reader.h>
#include <PUML/PUML.h>
#include <PUML/Types.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <mpi.h>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace highorderpumltest {

/// what the nodes of a mesh file say about its cells, read as PUMLReader reads them before it
/// checks them
inline auto summaryOf(const std::string& file) -> seissol::geometry::HighOrderGeometrySummary {
  seissol::geometry::PumlMesh mesh;
  mesh.setComm(seissol::Mpi::mpi.comm());
  {
    PUML::Hdf5Reader<seissol::geometry::PumlTopology> reader(mesh);
    reader.open(tpath(file) + ":/connect", tpath(file) + ":/geometry");
  }
  const auto arrays = seissol::geometry::PUMLReader::readHighOrderGeometry(mesh, tpath(file));
  mesh.generateMesh();
  return seissol::geometry::summarizeHighOrderGeometry(mesh, arrays);
}

using Point = std::array<double, Cell::Dim>;

/// the map the vertices and nodes of the test meshes are moved by
inline auto warp(const Point& u) -> Point {
  const double bump = 0.06 * std::sin(M_PI * u[0]) * std::sin(M_PI * u[1]) * std::sin(M_PI * u[2]);
  return {u[0] + bump, u[1] + 0.7 * bump, u[2] - 0.5 * bump};
}

/// its inverse, by fixed-point iteration: the map moves a point by little against its own scale
inline auto unwarp(const Point& x) -> Point {
  Point u = x;
  for (int iteration = 0; iteration < 200; ++iteration) {
    const auto moved = warp(u);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      u[d] = x[d] - (moved[d] - u[d]);
    }
  }
  return u;
}

/// the parameters the meshes are read with
inline auto parameters() -> seissol::initializer::parameters::SeisSolParameters {
  seissol::initializer::parameters::SeisSolParameters seissolParameters{};
  seissolParameters.timeStepping.lts = seissol::initializer::parameters::LtsParameters(
      {2},
      1.0,
      0.01,
      false,
      100,
      false,
      1.0,
      seissol::initializer::parameters::AutoMergeCostBaseline::MaxWiggleFactor,
      seissol::initializer::parameters::LtsWeightsTypes::ExponentialWeights);
  seissolParameters.timeStepping.cfl = 1;
  seissolParameters.timeStepping.maxTimestepWidth = 5000.0;
  // the band of the mechanisms, which a build with an anelastic configuration requires
  seissolParameters.wavePropagation.freqCentral = 0.5;
  seissolParameters.wavePropagation.freqRatio = 100;
  seissolParameters.model.materialFileNames = {tpath("Testing/material.yaml")};
  seissolParameters.wavePropagation.useCellHomogenizedMaterial = true;
  seissolParameters.plasticity.enabled = false;
  return seissolParameters;
}

} // namespace highorderpumltest

TEST_CASE("PUMLReader tells the curved cells of a mesh file of PUMGen from the straight ones" *
          doctest::test_suite("geometry")) {
  using seissol::geometry::PUMLReader;
  std::cout.setstate(std::ios_base::failbit);

  const auto straight = highorderpumltest::summaryOf("Testing/cube2-o2-straight.h5");
  CHECK(straight.highOrderCells == 48);
  CHECK(straight.curvedCells == 0);
  CHECK(straight.order == 2);
  CHECK(straight.curvature < PUMLReader::StraightTolerance);

  const std::vector<std::pair<std::string, std::uint64_t>> curvedFiles = {
      {"Testing/cube2-o2-permuted.h5", 2}, {"Testing/cube2-o3.h5", 3}};
  for (const auto& curvedFile : curvedFiles) {
    const auto& file = curvedFile.first;
    CAPTURE(file);
    const auto curved = highorderpumltest::summaryOf(file);
    CHECK(curved.highOrderCells == 48);
    CHECK(curved.curvedCells > 0);
    CHECK(curved.order == curvedFile.second);
    CHECK(curved.curvature > PUMLReader::StraightTolerance);
  }

  std::cout.clear();
}

TEST_CASE("PUMLReader reads straight-sided cells of a higher order" *
          doctest::test_suite("geometry")) {
  std::cout.setstate(std::ios_base::failbit);

  // the reader takes the mesh; a build without curved cells forgets the nodes beyond the vertices
  // (see the next test case)
  auto seissolParameters = highorderpumltest::parameters();
  const auto reader = vertexorderinvariancetest::readMesh(
      "Testing/cube2-o2-straight.h5", "None", seissolParameters);
  const auto cells =
      seissol::Mpi::mpi.allreduce<std::uint64_t>(reader->getElements().size(), MPI_SUM);
  CHECK(cells == 48);

  // the nodes go along where the vertices are displaced and scaled, so that the cells stay
  // straight; and the time steps are those of the larger cells, with the material of the place
  // where they are now (which changes at y = 0.5, so that plane stays)
  seissolParameters.mesh.transform.displacement << 1, -0.4375, 3;
  seissolParameters.mesh.transform.scaling *= 8;
  const auto scaled = vertexorderinvariancetest::readMesh(
      "Testing/cube2-o2-straight.h5", "None", seissolParameters);
  REQUIRE(scaled->getElements().size() == reader->getElements().size());
  for (std::size_t cell = 0; cell < scaled->getElements().size(); ++cell) {
    CHECK(scaled->getElements()[cell].timestep ==
          doctest::Approx(8 * reader->getElements()[cell].timestep));
  }

  std::cout.clear();
}

TEST_CASE("PUMLReader reads the curved cells of a mesh file of PUMGen" *
          doctest::test_suite("geometry")) {
  using highorderpumltest::Point;
  std::cout.setstate(std::ios_base::failbit);

  // a build without curved cells takes the nodes only where the cells are straight-sided, and
  // forgets them; a curved mesh it refuses, which ends the run
  const std::vector<std::pair<std::string, std::size_t>> files =
      BuildCurvilinear
          ? std::vector<std::pair<std::string, std::size_t>>{{"Testing/cube2-o2-permuted.h5", 2},
                                                             {"Testing/cube2-o3.h5", 3},
                                                             {"Testing/cube2-o2-straight.h5", 2}}
          : std::vector<std::pair<std::string, std::size_t>>{{"Testing/cube2-o2-straight.h5", 1}};

  // "None" keeps the cells where they were read; a partitioner moves them, and their nodes with
  // them
  std::vector<std::string> partitioningLibs{"None"};
  if (seissol::Mpi::mpi.size() > 1 &&
      toPartitionerType("Parmetis") != PUML::PartitionerType::None) {
    partitioningLibs.emplace_back("Parmetis");
  }

  const auto seissolParameters = highorderpumltest::parameters();
  for (const auto& partitioningLib : partitioningLibs) {
    for (const auto& [file, order] : files) {
      // a structured binding cannot go into CAPTURE
      const auto& meshFile = file;
      const auto meshOrder = order;
      CAPTURE(partitioningLib);
      CAPTURE(meshFile);
      const auto reader =
          vertexorderinvariancetest::readMesh(meshFile, partitioningLib, seissolParameters);
      // no REQUIRE: a rank leaving the test case early would leave the others waiting
      CHECK(reader->geometryOrder() == meshOrder);
      if (reader->geometryOrder() != meshOrder || meshOrder <= 1) {
        continue;
      }

      const auto lattice = seissol::geometry::IsoparametricTransform::latticeNodes(meshOrder);
      const auto& elements = reader->getElements();
      const auto& vertices = reader->getVertices();
      const bool straight = meshFile.find("straight") != std::string::npos;
      double offset = 0;
      for (std::size_t cell = 0; cell < elements.size(); ++cell) {
        const auto nodes = reader->cellNodes(cell);
        CHECK(nodes.size() == lattice.size());
        std::array<Point, Cell::NumVertices> corners{};
        for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
          const auto& coords = vertices[elements[cell].vertices[k]].coords;
          corners[k] = straight ? Point{coords[0], coords[1], coords[2]}
                                : highorderpumltest::unwarp({coords[0], coords[1], coords[2]});
        }
        for (std::size_t i = 0; i < std::min(nodes.size(), lattice.size()); ++i) {
          // the node at the barycentric coordinates of the lattice node, on the local vertices
          const std::array<double, Cell::NumVertices> weights{1 - lattice[i](0) - lattice[i](1) -
                                                                  lattice[i](2),
                                                              lattice[i](0),
                                                              lattice[i](1),
                                                              lattice[i](2)};
          Point point{};
          for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
            for (std::size_t d = 0; d < Cell::Dim; ++d) {
              point[d] += weights[k] * corners[k][d];
            }
          }
          const auto expected = straight ? point : highorderpumltest::warp(point);
          for (std::size_t d = 0; d < Cell::Dim; ++d) {
            offset = std::max(offset, std::abs(nodes[i][d] - expected[d]));
          }
        }
      }
      CHECK(offset == AbsApprox(0.0).epsilon(1e-12));

      // displacing and scaling the mesh takes the nodes along, not the vertices alone
      if (partitioningLib == "None") {
        auto movedParameters = seissolParameters;
        auto& transform = movedParameters.mesh.transform;
        transform.displacement << 1.0, -2.0, 0.5;
        transform.scaling << 2.0, 0.1, 0.0, 0.0, 1.5, 0.0, 0.2, 0.0, 0.5;
        const auto moved =
            vertexorderinvariancetest::readMesh(meshFile, partitioningLib, movedParameters);
        CHECK(moved->geometryOrder() == meshOrder);
        CHECK(moved->getElements().size() == elements.size());
        double movedOffset = 0;
        for (std::size_t cell = 0; cell < elements.size(); ++cell) {
          const auto before = reader->cellNodes(cell);
          const auto after = moved->cellNodes(cell);
          CHECK(after.size() == before.size());
          for (std::size_t i = 0; i < std::min(before.size(), after.size()); ++i) {
            const Eigen::Vector3d expected = transform(Eigen::Vector3d(before[i].data()));
            movedOffset =
                std::max(movedOffset, (Eigen::Vector3d(after[i].data()) - expected).norm());
          }
        }
        CHECK(movedOffset == AbsApprox(0.0).epsilon(1e-12));
      }
    }
  }
  std::cout.clear();
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_HIGHORDERPUML_T_H_
