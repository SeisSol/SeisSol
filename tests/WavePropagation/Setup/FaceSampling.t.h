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

#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/PointGenerators.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/IO/Easi/ReaderBuilder.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace facesampling {

/// The column `name` of a query.
inline const data::DataEntry& column(const data::DataTable& table, const std::string& name) {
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
