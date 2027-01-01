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
// vertices moved by a smooth map (written by makecube_ho.py of davschneller/nodal). In
// o2-straight, the other nodes lie on the straight-sided cells through the moved vertices; in
// o2-permuted and o3, they are where the map puts the nodes of the straight cells of the unmoved
// cube, so that the cells are curved.

#include <doctest.h>

#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "TestHelper.h"
#include "VertexOrderInvariance.t.h"

#include <PUML/Hdf5Reader.h>
#include <PUML/PUML.h>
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

TEST_CASE("PUMLReader reads straight-sided cells of a higher order as cells of the first order" *
          doctest::test_suite("geometry")) {
  std::cout.setstate(std::ios_base::failbit);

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
  seissolParameters.model.materialFileNames = {tpath("Testing/material.yaml")};
  seissolParameters.wavePropagation.useCellHomogenizedMaterial = true;
  seissolParameters.plasticity.enabled = false;

  // the reader takes the mesh, and forgets the nodes beyond the vertices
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

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_HIGHORDERPUML_T_H_
