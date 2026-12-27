// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_EXTRUSION_T_H_
#define SEISSOL_TESTS_GEOMETRY_EXTRUSION_T_H_

#include "BoxMesh.t.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/Extrusion.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/GmshNodes.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Dense>
#include <PUML/Downward.h>
#include <PUML/Types.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mpi.h>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace extrusiontest {

using initializer::parameters::ExtrusionParameters;
using initializer::parameters::MeshTransform;

inline Eigen::Vector3d vectorOf(const CoordinateT& xyz) { return {xyz[0], xyz[1], xyz[2]}; }

/// What the cells of a mesh add up to over all ranks.
struct Sums {
  double cells{};
  double extruded{};
  double volume{};
  double freeSurface{};
  double outflow{};
  /// the faces that have another boundary, although no cell is behind them
  double others{};
};

/// Adds up the cells of `mesh`, and looks whether they agree with their neighbors.
inline Sums sumsOf(const geometry::MeshReader& mesh) {
  const auto& elements = mesh.getElements();
  const auto& vertices = mesh.getVertices();
  std::array<double, 6> sums{};
  for (const auto& element : elements) {
    std::array<Eigen::Vector3d, Cell::NumVertices> x;
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      x[k] = vectorOf(vertices[element.vertices[k]].coords);
    }
    sums[0] += 1;
    sums[1] += element.extruded.hasValue() ? 1 : 0;
    const auto volume = (x[1] - x[0]).cross(x[2] - x[0]).dot(x[3] - x[0]) / 6;
    CHECK(volume > 0);
    sums[2] += volume;

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (element.neighbors[face].hasValue()) {
        const auto& neighbor = elements[element.neighbors[face].value()];
        const auto side = static_cast<std::uint8_t>(element.neighborSides[face]);
        REQUIRE(neighbor.neighbors[side].hasValue());
        CHECK(neighbor.neighbors[side].value() == element.localId);
        CHECK(element.boundaries[face] == FaceType::Regular);
      } else if (element.neighborRanks[face] != Mpi::mpi.rank()) {
        CHECK(element.boundaries[face] == FaceType::Regular);
      } else {
        const auto& corners = MeshTools::FACE2NODES[face];
        const auto area =
            (x[corners[1]] - x[corners[0]]).cross(x[corners[2]] - x[corners[0]]).norm() / 2;
        const auto type = element.boundaries[face];
        sums[3] += type == FaceType::FreeSurface ? area : 0;
        sums[4] += type == FaceType::Outflow ? area : 0;
        sums[5] += type != FaceType::FreeSurface && type != FaceType::Outflow ? 1 : 0;
      }
    }
  }
  Mpi::mpi.allreduceContainer(sums, MPI_SUM);
  return {.cells = sums[0],
          .extruded = sums[1],
          .volume = sums[2],
          .freeSurface = sums[3],
          .outflow = sums[4],
          .others = sums[5]};
}

} // namespace extrusiontest

TEST_CASE("The absorbing boundary gets a layer of cells" * doctest::test_suite("geometry")) {
  using namespace extrusiontest;
  const auto faceMap = defaultFaceMap();
  // a free surface at the upper end of z, absorbing everywhere else
  const geometry::BoxMeshSpec spec{
      .cubes = {2, 3, 2},
      .origin = {0, 0, 0},
      .extent = {2, 3, 2},
      .periodic = {false, false, false},
      .boundaryTags = {{{5, 5}, {5, 5}, {5, 1}}},
      .group = [](const CoordinateT& center) { return center[1] < 1.0 ? 1 : 2; }};
  // the box as it is, and turned and shifted
  const Eigen::Matrix3d turn =
      Eigen::AngleAxisd(0.7, Eigen::Vector3d(1, 2, -0.5).normalized()).toRotationMatrix();
  for (const bool turned : {false, true}) {
    CAPTURE(turned);
    MeshTransform transform;
    if (turned) {
      transform.displacement << 10, -20, 30;
      transform.scaling = turn;
    }
    const auto inBox = [&](const CoordinateT& xyz) -> Eigen::Vector3d {
      return transform.scaling.inverse() * vectorOf(xyz) - transform.displacement;
    };

    const double thickness = 1.5;
    const ExtrusionParameters extrusion{.thickness = thickness, .cells = 2, .growth = 2};
    const auto reader = boxmeshtest::partitionedBox(spec, faceMap, transform, extrusion);
    reader->verifyMeshOrientation();

    // the box is larger by the layer everywhere but above the free surface, and it is still full
    const auto sums = sumsOf(*reader);
    const double cells = 6 * 2 * 3 * 2;
    const double faces = 2 * (2 * 3 * 2 + 2 * 2 * 2 + 2 * 3);
    CHECK(sums.cells == doctest::Approx(cells + 3 * 2 * faces));
    CHECK(sums.extruded == doctest::Approx(3 * 2 * faces));
    CHECK(sums.volume == doctest::Approx(5 * 6 * 3.5));
    CHECK(sums.freeSurface == doctest::Approx(5 * 6));
    CHECK(sums.outflow == doctest::Approx(5 * 6 + 2 * 5 * 3.5 + 2 * 6 * 3.5));
    CHECK(sums.others == doctest::Approx(0));

    const Eigen::Vector3d upper(2, 3, 2);
    double identifiers = 0;
    std::array<double, 2> depthCounts{};
    for (const auto& element : reader->getElements()) {
      identifiers += static_cast<double>(element.globalId);
      const auto model = reader->modelVertices(element);
      if (!element.extruded.hasValue()) {
        CHECK(element.globalId < 72);
        CHECK(model[0] == reader->getVertices()[element.vertices[0]].coords);
        continue;
      }
      // filed after the cells of the box, and in the group of the cell below it
      CHECK(element.globalId >= 72);
      const auto& extruded = reader->getExtrudedCells()[element.extruded.value()];
      double originY = 0;
      for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
        const auto origin = inBox(extruded.origins[k]);
        const auto position = inBox(reader->getVertices()[element.vertices[k]].coords);
        CHECK(model[k] == extruded.origins[k]);
        originY += origin(1) / Cell::NumVertices;

        // the origin is in the box, below the vertex, and the vertex as far from the box as it is
        // deep in the layer
        CHECK(origin.minCoeff() > -1e-12);
        CHECK((upper - origin).minCoeff() > -1e-12);
        const Eigen::Vector3d nearest = position.cwiseMax(Eigen::Vector3d::Zero()).cwiseMin(upper);
        CHECK((origin - nearest).norm() < 1e-5);
        CHECK((position - nearest).lpNorm<Eigen::Infinity>() ==
              doctest::Approx(extruded.depths[k] * thickness));
        // the second step is twice as high as the first one
        const auto depth = extruded.depths[k];
        const bool known = std::abs(depth) < 1e-14 || std::abs(depth - 1.0 / 3) < 1e-14 ||
                           std::abs(depth - 1) < 1e-14;
        CHECK(known);
        depthCounts[0] += std::abs(depth) < 1e-14 ? 1 : 0;
        depthCounts[1] += std::abs(depth - 1) < 1e-14 ? 1 : 0;
      }
      CHECK(element.group == (originY < 1.0 ? 1 : 2));
    }
    // of the six cells above a face, those of the first step have six vertices on it (see
    // geometry::extrude()), those of the second one as many at the end of the layer
    Mpi::mpi.allreduceContainer(depthCounts, MPI_SUM);
    CHECK(depthCounts[0] == doctest::Approx(6 * faces));
    CHECK(depthCounts[1] == doctest::Approx(6 * faces));
    // every id once
    CHECK(Mpi::mpi.allreduce(identifiers, MPI_SUM) ==
          doctest::Approx(sums.cells * (sums.cells - 1) / 2));

    // the queries of the material get the places on the old boundary
    const auto ctv = initializer::CellToVertexArray::fromMeshReader(*reader);
    for (std::size_t i = 0; i < ctv.size; ++i) {
      const auto model = reader->modelVertices(reader->getElements()[i]);
      const auto queried = ctv.modelCoordinates(i);
      for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
        CHECK((queried[k] - vectorOf(model[k])).norm() == 0);
      }
    }
  }
}

TEST_CASE("The layer fills the edges of a skewed box" * doctest::test_suite("geometry")) {
  using namespace extrusiontest;
  const auto faceMap = defaultFaceMap();
  const geometry::BoxMeshSpec spec{.cubes = {2, 2, 2},
                                   .origin = {0, 0, 0},
                                   .extent = {2, 2, 2},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{5, 5}, {5, 5}, {5, 5}}},
                                   .group = {}};
  MeshTransform transform;
  transform.scaling << 1, 0.3, 0.2, 0, 1.5, -0.4, 0.1, 0, 2;
  const ExtrusionParameters extrusion{.thickness = 0.5, .cells = 1, .growth = 1};
  const auto reader = boxmeshtest::partitionedBox(spec, faceMap, transform, extrusion);
  reader->verifyMeshOrientation();
  const auto sums = sumsOf(*reader);

  // every side of the box moves out along its normal by the thickness
  const Eigen::Matrix3d inverse = transform.scaling.inverse();
  double volume = transform.scaling.determinant();
  for (Eigen::Index d = 0; d < inverse.rows(); ++d) {
    volume *= 2 + 2 * extrusion.thickness * inverse.row(d).norm();
  }
  CHECK(sums.volume == doctest::Approx(volume));
  CHECK(sums.cells == doctest::Approx(6 * 8 + 3 * 2 * 6 * 4));
  CHECK(sums.freeSurface == doctest::Approx(0));
  CHECK(sums.others == doctest::Approx(0));
}

TEST_CASE("The layer of a periodic mesh is periodic" * doctest::test_suite("geometry")) {
  using namespace extrusiontest;
  const auto faceMap = defaultFaceMap();
  const geometry::BoxMeshSpec spec{.cubes = {4, 3, 3},
                                   .origin = {0, 0, 0},
                                   .extent = {4, 3, 3},
                                   .periodic = {true, true, false},
                                   .boundaryTags = {{{6, 6}, {6, 6}, {5, 1}}},
                                   .group = {}};
  // the edges of the faces are (1 + 1 + sqrt(2)) / 3 long on average, so that three steps fit
  const ExtrusionParameters extrusion{.thickness = 3, .cells = 0, .growth = 1};
  const auto reader = boxmeshtest::partitionedBox(spec, faceMap, {}, extrusion);
  reader->verifyMeshOrientation();
  const auto sums = sumsOf(*reader);
  const double faces = 2 * 4 * 3;
  CHECK(sums.cells == doctest::Approx(6 * 4 * 3 * 3 + 3 * 3 * faces));
  CHECK(sums.volume == doctest::Approx(4 * 3 * 6));
  // no face at the sides is a boundary
  CHECK(sums.freeSurface == doctest::Approx(4 * 3));
  CHECK(sums.outflow == doctest::Approx(4 * 3));
  CHECK(sums.others == doctest::Approx(0));
}

namespace extrusiontest {

/// The box of `spec` with cells of the order `order`, whose nodes are where `map` puts them, and
/// the layer of `extrusion`.
inline std::unique_ptr<geometry::PUMLReader>
    curvedBox(const geometry::BoxMeshSpec& spec,
              const FaceMap& faceMap,
              std::size_t order,
              const std::function<Eigen::Vector3d(const Eigen::Vector3d&)>& map,
              const ExtrusionParameters& extrusion) {
  const auto straight = geometry::readBoxMesh(spec, faceMap);
  const auto& cells = straight->geometryMesh().cells();
  const auto& vertices = straight->geometryMesh().vertices();
  auto mesh = straight->geometryMesh().clone();
  auto arrays = straight->geometryArrays().rebasedTo(mesh);

  const auto lattice = geometry::gmshTetrahedronLattice(order);
  arrays.highOrder.order =
      mesh.allocateData<std::uint8_t>(geometry::pumldata::Order, PUML::DataType::Cell, {});
  arrays.highOrder.nodes = mesh.allocateRaggedData<double>(
      geometry::pumldata::HighOrderNodes,
      std::vector<PUML::Size>(cells.size(), Cell::Dim * (lattice.size() - Cell::NumVertices)));
  const auto orders = mesh.data(arrays.highOrder.order);
  const auto nodes = mesh.raggedData(arrays.highOrder.nodes);
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    orders[cell] = static_cast<std::uint8_t>(order);
    std::array<PUML::LocalId, Cell::NumVertices> ids{};
    PUML::Downward::vertices(straight->geometryMesh(), cells[cell], ids.data());
    std::array<CoordinateT, Cell::NumVertices> corners{};
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      std::copy_n(vertices[ids[k]].coordinate(), Cell::Dim, corners[k].begin());
    }
    const geometry::AffineTransform transform(corners);
    for (std::size_t i = Cell::NumVertices; i < lattice.size(); ++i) {
      const Eigen::Vector3d reference = Eigen::Vector3d(static_cast<double>(lattice[i][0]),
                                                        static_cast<double>(lattice[i][1]),
                                                        static_cast<double>(lattice[i][2])) /
                                        static_cast<double>(order);
      const Eigen::Vector3d position = map(transform.refToSpace(reference));
      std::copy_n(
          position.data(), Cell::Dim, nodes.begin(cell) + (i - Cell::NumVertices) * Cell::Dim);
    }
  }
  const auto positions = mesh.data(mesh.geometry());
  for (std::size_t i = 0; i < positions.entities(); ++i) {
    const Eigen::Vector3d position = map(Eigen::Vector3d(positions.entity(i)));
    std::copy_n(position.data(), Cell::Dim, positions.entity(i));
  }

  auto reader = std::make_unique<geometry::PUMLReader>(
      std::move(mesh), arrays, faceMap, std::nullopt, MeshTransform{}, extrusion);
  boxmeshtest::partitionAsItLies(*reader);
  return reader;
}

} // namespace extrusiontest

TEST_CASE("The layer in front of a curved boundary is curved" * doctest::test_suite("geometry")) {
  using namespace extrusiontest;
  if constexpr (!BuildCurvilinear) {
    return;
  }
  const auto faceMap = defaultFaceMap();
  // the free surface is at the upper end of y, and the lower end of x is plane
  const geometry::BoxMeshSpec spec{.cubes = {3, 2, 2},
                                   .origin = {0, 0, 0},
                                   .extent = {3, 2, 2},
                                   .periodic = {false, false, false},
                                   .boundaryTags = {{{5, 5}, {5, 1}, {5, 5}}},
                                   .group = {}};
  const auto bend = [](const Eigen::Vector3d& x) -> Eigen::Vector3d {
    const double amount = 0.08 * x(0);
    return x + amount * Eigen::Vector3d(std::sin(1.3 * x(1)) + 0.5 * std::cos(1.1 * x(2)),
                                        std::sin(0.9 * x(0) + x(2)),
                                        std::cos(1.2 * x(0)) - 0.4 * std::sin(1.7 * x(1)));
  };
  const ExtrusionParameters extrusion{.thickness = 0.8, .cells = 2, .growth = 1.5};
  for (const std::size_t order : {2, 3}) {
    CAPTURE(order);
    const auto reader = curvedBox(spec, faceMap, order, bend, extrusion);
    reader->verifyMeshOrientation();
    CHECK(reader->geometryOrder() == order);

    const auto sums = sumsOf(*reader);
    const double faces = 2 * (2 * 2 * 2 + 2 * 3 * 2 + 3 * 2);
    CHECK(sums.cells == doctest::Approx(6 * 12 + 3 * 2 * faces));
    CHECK(sums.extruded == doctest::Approx(3 * 2 * faces));
    CHECK(sums.others == doctest::Approx(0));

    // The cells on the two sides of a face agree where it is, also where one of them is on another
    // rank: then the cells fill what the boundary encloses. And they agree where the model is asked
    // there (up to how far inside of the mesh a cell of the layer asks it). It gets asked where it
    // is in the cells of the box, so that this takes every point of the layer down to where the
    // box ended.
    const auto cells = initializer::CellToVertexArray::fromMeshReader(*reader);
    const auto rule = quadrature::simplexRule<Cell::Dim>(2 * order);
    const auto faceRule = quadrature::simplexRule<Face::Dim>(2 * order);
    std::array<double, 2> volumes{};
    std::array<double, 2> curved{};
    double offset = 0;
    double modelOffset = 0;
    const auto& elements = reader->getElements();
    for (std::size_t cell = 0; cell < elements.size(); ++cell) {
      const auto& element = elements[cell];
      const auto transform = geometry::cellTransformOf(cell, *reader);
      const auto model = cells.modelTransformOf(cell);
      for (std::size_t q = 0; q < rule.first.size(); ++q) {
        const Eigen::Vector3d point(rule.first[q].data());
        volumes[0] += rule.second[q] * transform->refToSpaceJacobian(point).determinant();
      }
      if (geometry::isCurved(*transform, cells.elementCoordinates(cell))) {
        curved[element.extruded.hasValue() ? 1 : 0] += 1;
      }
      if (!element.extruded.hasValue()) {
        const Eigen::Vector3d center(0.25, 0.25, 0.25);
        CHECK((model->refToSpace(center) - transform->refToSpace(center)).norm() == 0);
      }

      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        const auto face = geometry::faceTransformOf(cell, side, *reader);
        if (element.boundaries[side] != FaceType::Regular) {
          for (std::size_t q = 0; q < faceRule.first.size(); ++q) {
            const Eigen::Vector2d point(faceRule.first[q].data());
            volumes[1] +=
                faceRule.second[q] * face->normal(point).dot(face->refToSpace(point)) / Cell::Dim;
          }
        }
        if (!element.neighbors[side].hasValue()) {
          continue;
        }
        const auto neighbor = element.neighbors[side].value();
        const auto behind = geometry::faceTransformOf(
            neighbor,
            static_cast<std::uint8_t>(element.neighborSides[side]),
            *reader,
            static_cast<geometry::FaceOrientation>(element.sideOrientations[side]));
        const auto modelBehind = cells.modelTransformOf(neighbor);
        for (const auto& given : faceRule.first) {
          const Eigen::Vector2d point(given.data());
          offset = std::max(offset, (face->refToSpace(point) - behind->refToSpace(point)).norm());
          modelOffset = std::max(modelOffset,
                                 (model->refToSpace(face->refToCell(point)) -
                                  modelBehind->refToSpace(behind->refToCell(point)))
                                     .norm());
        }
      }
    }
    CHECK(offset < 1e-13);
    CHECK(modelOffset < 1e-5);
    Mpi::mpi.allreduceContainer(volumes, MPI_SUM);
    CHECK(volumes[0] == doctest::Approx(volumes[1]).epsilon(1e-11));
    // the cells above the plane end of the box are straight-sided: three on each of its eight
    // faces, twice
    Mpi::mpi.allreduceContainer(curved, MPI_SUM);
    CHECK(curved[0] > 0);
    CHECK(curved[1] == doctest::Approx(3 * 2 * (faces - 8)));
  }
}

TEST_CASE("The steps of the layer in front of the absorbing boundary" *
          doctest::test_suite("geometry")) {
  const auto checkSteps = [](const extrusiontest::ExtrusionParameters& parameters,
                             double width,
                             const std::vector<double>& expected) {
    const auto steps = geometry::extrusionSteps(parameters, width);
    REQUIRE(steps.size() == expected.size());
    for (std::size_t i = 0; i < steps.size(); ++i) {
      CHECK(steps[i] == doctest::Approx(expected[i]));
    }
    CHECK(steps.back() == 1);
  };
  checkSteps({.thickness = 10, .cells = 4, .growth = 1}, 100, {0.25, 0.5, 0.75, 1});
  checkSteps({.thickness = 10, .cells = 3, .growth = 2}, 100, {1.0 / 7, 3.0 / 7, 1});
  // as many as are about as high as the faces are wide; one at least
  checkSteps({.thickness = 10, .cells = 0, .growth = 1}, 3, {1.0 / 3, 2.0 / 3, 1});
  checkSteps({.thickness = 10, .cells = 0, .growth = 1}, 4, {1.0 / 3, 2.0 / 3, 1});
  checkSteps({.thickness = 10, .cells = 0, .growth = 1}, 50, {1});
  // the first one, if they grow
  checkSteps({.thickness = 7, .cells = 0, .growth = 2}, 1, {1.0 / 7, 3.0 / 7, 1});
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_EXTRUSION_T_H_
