// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_SLOWERWAVES_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_SLOWERWAVES_T_H_

// Where the waves of a cell are slowed down so that they do not ask for too small a time step
// (mintimestep), every query of its material has to give the slower one.

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/PointGenerators.h"
#include "Core/Geometry/QueryGenerator.h"
#include "Core/IO/Easi/EasiContext.h"
#include "Core/IO/Easi/ReaderBuilder.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/MaterialPoints.h"

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::unit_test {

namespace slowerwaves {

using Vertices = std::array<std::array<double, Cell::Dim>, Cell::NumVertices>;

/// Two cells on both sides of the plane y = 1/2, across which the material of the test file jumps,
/// and a third one like the first.
inline const std::vector<Vertices> CellVertices{
    Vertices{{{0.0, 0.5, 0.0}, {1.0, 0.5, 0.0}, {0.0, 0.5, 1.0}, {0.2, 0.0, 0.3}}},
    Vertices{{{0.0, 0.5, 0.0}, {0.0, 0.5, 1.0}, {1.0, 0.5, 0.0}, {0.2, 1.0, 0.3}}},
    Vertices{{{0.0, 0.5, 0.0}, {1.0, 0.5, 0.0}, {0.0, 0.5, 1.0}, {0.3, 0.1, 0.2}}},
};
inline const std::vector<int> CellGroups{1, 1, 1};

template <typename MaterialT>
std::vector<MaterialT> materialsAt(const initializer::QueryGenerator& generator) {
  std::vector<MaterialT> materials;
  initializer::MaterialParameterDB<MaterialT> parameterDB;
  parameterDB.setMaterialVector(&materials);
  parameterDB.evaluate(
      *data::modelLoader(data::EasiContext{})(tpath("Testing/material.yaml"), {"x", "y", "z"}),
      generator);
  return materials;
}

} // namespace slowerwaves

TEST_CASE_TEMPLATE("The material of a cell with slower waves" * doctest::test_suite("initializer"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using namespace seissol::initializer;
  using namespace slowerwaves;
  using MaterialT = model::MaterialOf<Cfg>;

  if constexpr (model::SlowedMaterial<MaterialT>) {
    constexpr std::array<double, 3> Slowdowns{1.0, 1.7, 2.5};
    const auto cells = CellToVertexArray::fromVectors(CellVertices, CellGroups);
    auto slowed = cells;
    slowed.slowdown = [&](std::size_t cell) { return Slowdowns[cell]; };

    const auto check = [&](const QueryGenerator& ofCells, const QueryGenerator& ofSlowed) {
      const auto given = materialsAt<MaterialT>(ofCells);
      const auto slower = materialsAt<MaterialT>(ofSlowed);
      REQUIRE(!given.empty());
      REQUIRE(given.size() % Slowdowns.size() == 0);
      REQUIRE(slower.size() == given.size());
      const auto perCell = given.size() / Slowdowns.size();
      for (std::size_t i = 0; i < given.size(); ++i) {
        const auto slowdown = Slowdowns[i / perCell];
        CHECK(slower[i].getMaxWaveSpeed() ==
              doctest::Approx(given[i].getMaxWaveSpeed() / slowdown).epsilon(1e-12));
        CHECK(slower[i].getSWaveSpeed() ==
              doctest::Approx(given[i].getSWaveSpeed() / slowdown).epsilon(1e-12));
        // a solid keeps its impedances, a fluid its density
        const bool solid = given[i].getMuBar() > 0;
        CHECK(slower[i].rho ==
              doctest::Approx(given[i].rho * (solid ? slowdown : 1.0)).epsilon(1e-12));
      }
    };
    SUBCASE("at its barycenter") {
      check(ElementBarycenterGenerator(cells), ElementBarycenterGenerator(slowed));
    }
    SUBCASE("averaged over it") {
      check(ElementAverageGenerator(cells, Cfg::ConvergenceOrder),
            ElementAverageGenerator(slowed, Cfg::ConvergenceOrder));
    }
    SUBCASE("at points inside it") {
      check(NodalPointGenerator(cells, materialPoints<Cfg>()),
            NodalPointGenerator(slowed, materialPoints<Cfg>()));
    }
    SUBCASE("at the points of its faces") {
      check(FacePointGenerator(cells, fluxPoints<Cfg>()),
            FacePointGenerator(slowed, fluxPoints<Cfg>()));
    }
  }
}

TEST_CASE("How much the waves are slowed down goes with the cells" *
          doctest::test_suite("initializer")) {
  using namespace seissol::initializer;
  using namespace slowerwaves;

  const auto plain = CellToVertexArray::fromVectors(CellVertices, CellGroups);
  auto slowed = plain;
  slowed.slowdown = [](std::size_t cell) { return 1.0 + static_cast<double>(cell); };

  // what no cell needs stays empty, so that nobody goes through the cells for it
  CHECK_FALSE(static_cast<bool>(plain.slowdown));
  CHECK_FALSE(static_cast<bool>(CellToVertexArray::subset(plain, {2, 0}).slowdown));
  CHECK_FALSE(static_cast<bool>(CellToVertexArray::join({plain, plain}).slowdown));

  const auto part = CellToVertexArray::subset(slowed, {2, 0});
  REQUIRE(static_cast<bool>(part.slowdown));
  CHECK(part.slowdown(0) == 3.0);
  CHECK(part.slowdown(1) == 1.0);

  const auto joined = CellToVertexArray::join({plain, slowed});
  REQUIRE(static_cast<bool>(joined.slowdown));
  for (std::size_t cell = 0; cell < CellVertices.size(); ++cell) {
    CHECK(joined.slowdown(cell) == 1.0);
    CHECK(joined.slowdown(CellVertices.size() + cell) == slowed.slowdown(cell));
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_SLOWERWAVES_T_H_
