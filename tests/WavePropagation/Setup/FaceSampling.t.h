// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_FACESAMPLING_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_FACESAMPLING_T_H_

// The material a face needs is asked for at the points of the face, each pulled into the cell
// it is asked for, so that the two cells sharing a face see their own sides of it.

#include <doctest.h>

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Geometry/PointGenerators.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/IO/Easi/ReaderBuilder.h"
#include "Core/Memory/Tree/Backmap.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/ConfigBoundary.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <string_view>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace facesampling {

/// The column `name` of a query.
inline const data::DataEntry& column(const data::DataTable& table, std::string_view name) {
  for (const auto& entry : table.dataEntries()) {
    if (entry.name == name) {
      return entry;
    }
  }
  FAIL("the query has no column " << name);
  return table.dataEntries().front();
}

/// The configurations whose material has plastic strain to ask the material for.
template <typename Cfg>
struct SupportsPlasticity : std::bool_constant<model::MaterialOf<Cfg>::SupportsPlasticity> {};

/// A material at every point of the query `generator`, whose density tells the place: it differs
/// between any two points of a face.
template <typename MaterialT>
std::vector<MaterialT> materialsOfPlace(const initializer::FacePointGenerator& generator) {
  const auto query = generator.generate();
  const auto& x = column(query, "x");
  const auto& y = column(query, "y");
  const auto& z = column(query, "z");
  std::vector<MaterialT> materials(query.numPoints());
  for (std::size_t i = 0; i < materials.size(); ++i) {
    materials[i].rho = 100.0 + x.template getValue<double>(i) +
                       std::sqrt(7.0) * y.template getValue<double>(i) +
                       std::sqrt(50.0) * z.template getValue<double>(i);
  }
  return materials;
}

} // namespace facesampling

TEST_CASE_TEMPLATE("Material at the points of a face" * doctest::test_suite("initializer"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using namespace seissol::initializer;
  using Vertices = std::array<std::array<double, Cell::Dim>, Cell::NumVertices>;

  // Two cells sharing their face 0 (the vertices 0, 1, 2) in the plane y = 1/2, across which the
  // material of the test file jumps: below, a density of 2500, above, 1000, and on the plane
  // itself the one of below.
  const std::vector<Vertices> vertices{
      Vertices{{{0.0, 0.5, 0.0}, {1.0, 0.5, 0.0}, {0.0, 0.5, 1.0}, {0.2, 0.0, 0.3}}},
      Vertices{{{0.0, 0.5, 0.0}, {0.0, 0.5, 1.0}, {1.0, 0.5, 0.0}, {0.2, 1.0, 0.3}}},
  };
  const std::vector<int> groups{1, 1};
  const auto cells = CellToVertexArray::fromVectors(vertices, groups);

  const auto points = fluxPoints<Cfg>();
  const FacePointGenerator generator(cells, points);
  REQUIRE(generator.outputPerCell() == Cell::NumFaces * points.size());
  const auto query = generator.generate();
  REQUIRE(query.numPoints() == vertices.size() * generator.outputPerCell());
  const std::array<const data::DataEntry*, Cell::Dim> coordinates{
      &facesampling::column(query, "x"),
      &facesampling::column(query, "y"),
      &facesampling::column(query, "z")};
  const auto& group = facesampling::column(query, "group");

  // the vertex each face is opposite to
  constexpr std::array<std::size_t, Cell::NumFaces> Opposite{3, 2, 1, 0};

  // Where the matrices of a face put its points, which is where the flux reads the field: the
  // point (chi, tau) of the reference triangle is (tau, chi, 0) on face 0, (chi, 0, tau) on face 1,
  // (0, tau, chi) on face 2 and (1 - chi - tau, chi, tau) on face 3. The material has to be asked
  // for at the same points in the same order.
  const auto onFace =
      [](std::size_t side,
         const std::array<double, Face::Dim>& point) -> std::array<double, Cell::Dim> {
    switch (side) {
    case 0:
      return {point[1], point[0], 0.0};
    case 1:
      return {point[0], 0.0, point[1]};
    case 2:
      return {0.0, point[1], point[0]};
    default:
      return {1.0 - point[0] - point[1], point[0], point[1]};
    }
  };

  for (std::size_t cell = 0; cell < vertices.size(); ++cell) {
    Eigen::Matrix3d edges;
    for (std::size_t j = 0; j < Cell::Dim; ++j) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        edges(d, j) = vertices[cell][j + 1][d] - vertices[cell][0][d];
      }
    }
    const Eigen::Vector3d origin(vertices[cell][0].data());
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      for (std::size_t i = 0; i < points.size(); ++i) {
        const auto index = cell * generator.outputPerCell() + side * points.size() + i;
        const Eigen::Vector3d point(coordinates[0]->getValue<double>(index),
                                    coordinates[1]->getValue<double>(index),
                                    coordinates[2]->getValue<double>(index));
        const Eigen::Vector3d reference = edges.inverse() * (point - origin);
        const std::array<double, Cell::NumVertices> barycentric{
            1.0 - reference.sum(), reference(0), reference(1), reference(2)};
        // inside the cell, and on its face but for the pull
        for (const auto coordinate : barycentric) {
          CHECK(coordinate > 0.0);
        }
        CHECK(barycentric[Opposite[side]] == doctest::Approx(InwardPull / Cell::NumVertices));
        const auto expected = onFace(side, points[i]);
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          CHECK(reference(d) == doctest::Approx((1 - InwardPull) * expected[d] +
                                                InwardPull * Cell::ReferenceBarycenter[d])
                                    .epsilon(1e-10)
                                    .scale(1.0));
        }
        CHECK(group.getValue<std::int32_t>(index) == groups[cell]);
      }
    }
  }

  // each side of the shared face reads its own material there
  using MaterialT = model::MaterialOf<Cfg>;
  std::vector<MaterialT> materials;
  MaterialParameterDB<MaterialT> parameterDB;
  parameterDB.setMaterialVector(&materials);
  parameterDB.evaluate(
      *data::modelLoader(data::EasiContext{})(tpath("Testing/material.yaml"), {"x", "y", "z"}),
      generator);
  REQUIRE(materials.size() == query.numPoints());
  for (std::size_t i = 0; i < points.size(); ++i) {
    CHECK(materials[i].rho == doctest::Approx(2500.0));
    CHECK(materials[generator.outputPerCell() + i].rho == doctest::Approx(1000.0));
  }
}

TEST_CASE("The points of a face in several configurations" * doctest::test_suite("initializer")) {
  // A cell has its material at the points of all cells of another order next to it once, by their
  // number, so these have to be the same ones for two configurations with as many, also where one
  // is in single and one in double precision: to the last bit, or the material would depend on
  // which of them a rank has.
  forEachConfig([](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([](auto otherCfg) {
      using OtherCfg = decltype(otherCfg);
      if constexpr (FluxFaceNodes<Cfg> == FluxFaceNodes<OtherCfg>) {
        CAPTURE(configName(configValue(configIdOf<Cfg>())));
        CAPTURE(configName(configValue(configIdOf<OtherCfg>())));
        const bool same = initializer::fluxPoints<Cfg>() == initializer::fluxPoints<OtherCfg>();
        CHECK(same);
      }
    });
  });
}

TEST_CASE("Material of a neighbor at the points of a face" * doctest::test_suite("initializer")) {
  using namespace seissol::initializer;
  using Vertices = std::array<std::array<double, Cell::Dim>, Cell::NumVertices>;

  const Vertices own{{{0.1, 0.0, 0.2}, {1.1, 0.1, 0.0}, {0.0, 0.9, 0.1}, {0.2, 0.3, 1.2}}};
  // the point of the neighbor opposite to the common face, somewhere behind it
  const auto behind = [&](std::size_t side) {
    std::array<double, Cell::Dim> point{};
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      for (std::size_t vertex = 0; vertex < Cell::NumVertices; ++vertex) {
        const auto& nodes = MeshTools::FACE2NODES[side];
        const bool onFace = std::ranges::find(nodes, static_cast<int>(vertex)) != std::end(nodes);
        point[d] += onFace ? own[vertex][d] * 0.7 : -own[vertex][d] * 1.1;
      }
    }
    return point;
  };

  // every way in which the faces of two cells can meet: the vertex o + m of the neighbor's face is
  // the one NEIGHBORFACENODE2LOCAL[m] of the own, for the orientation o
  struct Meeting {
    std::size_t side{};
    std::array<std::uint8_t, 2> relation{};
  };
  std::vector<Meeting> meetings;
  std::vector<Vertices> neighbors;
  for (std::uint8_t side = 0; side < Cell::NumFaces; ++side) {
    for (std::uint8_t neighborSide = 0; neighborSide < Cell::NumFaces; ++neighborSide) {
      for (std::uint8_t orientation = 0; orientation < 3; ++orientation) {
        Vertices neighbor{};
        neighbor.fill(behind(side));
        for (std::size_t m = 0; m < 3; ++m) {
          neighbor[MeshTools::FACE2NODES[neighborSide][(orientation + m) % 3]] =
              own[MeshTools::FACE2NODES[side][MeshTools::NEIGHBORFACENODE2LOCAL[m]]];
        }
        neighbors.push_back(neighbor);
        meetings.push_back(Meeting{.side = side, .relation = {neighborSide, orientation}});
      }
    }
  }
  const std::vector<Vertices> ownVertices{own};
  const std::vector<int> ownGroups{1};
  const auto ownCell = CellToVertexArray::fromVectors(ownVertices, ownGroups);
  const std::vector<int> groups(neighbors.size(), 1);
  const auto neighborCells = CellToVertexArray::fromVectors(neighbors, groups);

  // the neighbors in one layer of the storage, in reverse
  FaceSamples samples;
  samples.cellOf.resize(1);
  samples.fileOf = {std::vector<std::size_t>(neighbors.size(), 0)};
  for (std::size_t cell = 0; cell < neighbors.size(); ++cell) {
    samples.cellOf[0].push_back(neighbors.size() - 1 - cell);
  }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    forEachConfig([&](auto neighborCfg) {
      using NeighborCfg = decltype(neighborCfg);
      if constexpr ((NodalMaterial<Cfg> || kernels::CoupledCorrectors<Cfg>) &&
                    NodalMaterial<NeighborCfg>) {
        CAPTURE(configName(configValue(configIdOf<Cfg>())));
        CAPTURE(configName(configValue(configIdOf<NeighborCfg>())));
        using MaterialT = model::MaterialOf<Cfg>;
        using NeighborMaterialT = model::MaterialOf<NeighborCfg>;
        const auto points = fluxPoints<Cfg>();
        const auto ownMaterials =
            facesampling::materialsOfPlace<MaterialT>(FacePointGenerator(ownCell, points));

        auto& ofNeighbors = samples.of<NeighborCfg>();
        ofNeighbors.flux = {facesampling::materialsOfPlace<NeighborMaterialT>(
            FacePointGenerator(neighborCells, fluxPoints<NeighborCfg>()))};
        if constexpr (FluxFaceNodes<Cfg> != FluxFaceNodes<NeighborCfg>) {
          // the cells that were asked for these points come in an order of their own
          auto& others = ofNeighbors.atOtherPoints[FluxFaceNodes<Cfg>];
          std::vector<std::size_t> order;
          for (std::size_t i = 0; i < neighbors.size(); ++i) {
            const auto cell = (i * 5 + 3) % neighbors.size();
            others.cellOf[cell] = i;
            order.push_back(cell);
          }
          REQUIRE(others.cellOf.size() == neighbors.size());
          others.flux = {facesampling::materialsOfPlace<NeighborMaterialT>(
              FacePointGenerator(CellToVertexArray::subset(neighborCells, order), points))};
        }

        for (std::size_t i = 0; i < meetings.size(); ++i) {
          const auto& meeting = meetings[i];
          CAPTURE(meeting.side);
          CAPTURE(static_cast<int>(meeting.relation[0]));
          CAPTURE(static_cast<int>(meeting.relation[1]));
          const auto position = StoragePosition(0, neighbors.size() - 1 - i, 0);
          const auto materials = samples.ofNeighbor<Cfg, NeighborCfg>(position, meeting.relation);
          for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
            // the same place but for the pull into the cells
            CHECK(materials[node].rho ==
                  doctest::Approx(ownMaterials[meeting.side * points.size() + node].rho)
                      .epsilon(1e-6));
          }
        }
      }
    });
  });
}

TEST_CASE_TEMPLATE_DEFINE("Material at the points of the plastic strain" *
                              doctest::test_suite("initializer"),
                          Cfg,
                          MaterialAtPlasticStrain) {
  using namespace seissol::initializer;
  const auto points = plasticityPoints<Cfg>();
  const auto pulled = plasticityMaterialPoints<Cfg>();
  REQUIRE(pulled.size() == points.size());
  CHECK(samePoints(points, points));
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& point = points[i];
    const auto& inside = pulled[i];
    // inside the cell, also where the point of the plastic strain lies on its boundary
    CHECK(1.0 - inside[0] - inside[1] - inside[2] > 0.0);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      CHECK(inside[d] > 0.0);
      CHECK(inside[d] == doctest::Approx(point[d]).epsilon(InwardPull).scale(1.0));
    }
  }
}
TEST_CASE_TEMPLATE_APPLY(MaterialAtPlasticStrain, ConfigsWhere<facesampling::SupportsPlasticity>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_FACESAMPLING_T_H_
