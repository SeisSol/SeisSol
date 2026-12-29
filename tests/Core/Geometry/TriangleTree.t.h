// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_GEOMETRY_TRIANGLETREE_T_H_
#define SEISSOL_TESTS_GEOMETRY_TRIANGLETREE_T_H_

#include "Core/Geometry/TriangleTree.h"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <random>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("The distance of a point from a triangle" * doctest::test_suite("geometry")) {
  const geometry::Triangle triangle{
      Eigen::Vector3d(0, 0, 0), Eigen::Vector3d(4, 0, 0), Eigen::Vector3d(0, 3, 0)};
  const auto check = [&](const Eigen::Vector3d& point, double distance) {
    CAPTURE(point(0));
    CAPTURE(point(1));
    CAPTURE(point(2));
    CHECK(geometry::distanceFrom(triangle, point) == doctest::Approx(distance));
    // the order of the corners says nothing about the distance
    CHECK(geometry::distanceFrom({triangle[1], triangle[0], triangle[2]}, point) ==
          doctest::Approx(distance));
  };
  // in it, and on either side of it
  check({1, 1, 0}, 0);
  check({1, 1, 2}, 2);
  check({1, 1, -2}, 2);
  // beyond an edge, also beyond the one across
  check({2, -3, 4}, 5);
  check({5, 5.5, 0}, 5);
  // beyond a corner
  check({-3, -4, 12}, 13);
  check({8, -1, 0}, std::sqrt(17));
}

TEST_CASE("The closest triangle of many" * doctest::test_suite("geometry")) {
  // the same triangles in every run
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(60);
  std::uniform_real_distribution<double> unit(-1, 1);
  const auto random = [&](double size) {
    return Eigen::Vector3d(size * unit(generator), size * unit(generator), size * unit(generator));
  };
  std::vector<geometry::Triangle> triangles(300);
  for (auto& triangle : triangles) {
    const auto center = random(1);
    for (auto& corner : triangle) {
      corner = center + random(0.1);
    }
  }
  const geometry::TriangleTree tree(triangles);
  auto shuffled = triangles;
  std::ranges::shuffle(shuffled, generator);
  const geometry::TriangleTree other(shuffled);

  constexpr double Limit = 0.4;
  std::size_t within = 0;
  constexpr std::size_t Points = 500;
  for (std::size_t i = 0; i < Points; ++i) {
    const auto point = random(1.5);
    double expected = Limit;
    for (const auto& triangle : triangles) {
      expected = std::min(expected, geometry::distanceFrom(triangle, point));
    }
    within += expected < Limit ? 1 : 0;
    // bit by bit, whatever the order of the triangles
    CHECK(tree.distance(point, Limit) == expected);
    CHECK(other.distance(point, Limit) == expected);
  }
  CHECK(within > 0);
  CHECK(within < Points);

  CHECK(geometry::TriangleTree({}).distance({0, 0, 0}, Limit) == Limit);
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_GEOMETRY_TRIANGLETREE_T_H_
