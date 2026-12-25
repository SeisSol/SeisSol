// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_MATERIALATPOINT_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_MATERIALATPOINT_T_H_

// What acts at one point of a cell, as a point source, takes the material there: from the samples
// inside the cell, where the material varies in it.

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/MaterialAtPoint.h"
#include "WavePropagation/Setup/MaterialPoints.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <type_traits>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("Material at a point of the cell" * doctest::test_suite("initializer"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using MaterialT = model::MaterialOf<Cfg>;
  constexpr double Tolerance = std::is_same_v<Real<Cfg>, double> ? 1e-11 : 1e-5;

  const auto places = initializer::materialPoints<Cfg>();
  REQUIRE(places.size() == LTS::MaterialNodes<Cfg>);
  // the one material of the cell, which nothing at a point takes the density of
  MaterialT ofCell{};
  ofCell.rho = -1.0;

  const auto densityAt = [&](const auto& density, const std::array<double, Cell::Dim>& point) {
    LTS::NodalMaterialArray<Cfg> samples{};
    for (std::size_t sample = 0; sample < samples.size(); ++sample) {
      samples[sample].rho = density(places[sample]);
    }
    const Eigen::Vector3d xi(point[0], point[1], point[2]);
    return initializer::materialAtPoint<Cfg>(ofCell, samples, xi).rho;
  };
  const std::array<std::array<double, Cell::Dim>, 3> inside{
      {{0.25, 0.25, 0.25}, {0.31, 0.22, 0.27}, {0.2, 0.33, 0.24}}};

  SUBCASE("a polynomial that the cell holds") {
    // of degree two, or one where the basis does not reach that
    constexpr double Quadratic = Cfg::ConvergenceOrder > 2 ? 1.0 : 0.0;
    const auto density = [&](const std::array<double, Cell::Dim>& x) {
      return 2700.0 + 300.0 * x[0] - 200.0 * x[1] + 500.0 * x[2] +
             Quadratic * (400.0 * x[0] * x[2] - 100.0 * x[1] * x[1]);
    };
    for (const auto& point : inside) {
      REQUIRE(densityAt(density, point) == doctest::Approx(density(point)).epsilon(Tolerance));
    }
  }

  SUBCASE("a jump, next to which the polynomial leaves the range of the samples far") {
    const auto density = [](const std::array<double, Cell::Dim>& x) {
      return x[0] + x[1] < 0.5 ? 100.0 : 5000.0;
    };
    // up to the vertices, where it leaves it the most
    std::array<std::array<double, Cell::Dim>, 7> points{};
    std::copy(inside.begin(), inside.end(), points.begin());
    points[4][0] = 1.0;
    points[5][1] = 1.0;
    points[6][2] = 1.0;
    for (const auto& point : points) {
      const double atPoint = densityAt(density, point);
      REQUIRE(atPoint >= 50.0);
      REQUIRE(atPoint <= 5050.0);
    }
  }

  SUBCASE("one material in the cell, which stays as it is") {
    const auto density = [](const std::array<double, Cell::Dim>& /*x*/) { return 2700.1; };
    for (const auto& point : inside) {
      REQUIRE(densityAt(density, point) == 2700.1);
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_MATERIALATPOINT_T_H_
