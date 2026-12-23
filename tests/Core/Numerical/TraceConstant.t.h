// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Numerical/TraceConstant.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>

namespace seissol::unit_test {

TEST_CASE("Trace constant of a single face" * doctest::test_suite("numerical")) {
  // (N + 1) (N + 3) / 3 times the area of the face over the volume, which is 3 / height
  for (std::size_t order = 1; order <= 8; ++order) {
    const auto expected = static_cast<double>(order * (order + 2));
    CHECK(numerical::TraceConstant::exact(order, {1, 0, 0, 0}) ==
          doctest::Approx(expected).epsilon(1e-10));
    CHECK(numerical::TraceConstant::exact(order, {0, 0, 1, 0}) ==
          doctest::Approx(expected).epsilon(1e-10));
  }
}

TEST_CASE("Trace constant of the extreme shapes" * doctest::test_suite("numerical")) {
  // constants: the boundary over the volume
  const numerical::TraceConstant order1(1);
  CHECK(order1({0.1, 0.2, 0.3, 0.4}) == doctest::Approx(3));

  // linear functions
  const numerical::TraceConstant order2(2);
  CHECK(order2({0.25, 0.25, 0.25, 0.25}) == doctest::Approx(5));
  CHECK(order2({0.5, 0, 0.5, 0}) == doctest::Approx(4 + std::sqrt(6.0)));
}

TEST_CASE("Interpolated trace constant" * doctest::test_suite("numerical")) {
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(1);
  std::uniform_real_distribution<double> distribution(0, 1);
  const auto check = [](std::size_t order, const std::array<double, 4>& inverseHeights) {
    const auto& constant = numerical::TraceConstant::ofOrder(order);
    const auto exact = numerical::TraceConstant::exact(order, inverseHeights);
    const auto bound = constant(inverseHeights);
    CHECK(bound >= exact * (1 - 1e-12));
    CHECK(bound <= exact * 1.01);

    // twice as large a tetrahedron, with its faces in another order
    const std::array<double, 4> other{
        inverseHeights[2] / 2, inverseHeights[0] / 2, inverseHeights[3] / 2, inverseHeights[1] / 2};
    CHECK(constant(other) == doctest::Approx(bound / 2));
  };

  for (std::size_t order = 2; order <= 6; ++order) {
    for (int i = 0; i < 40; ++i) {
      std::array<double, 4> inverseHeights{};
      // no inverse height of a tetrahedron exceeds the sum of the others
      do {
        for (auto& inverseHeight : inverseHeights) {
          inverseHeight = distribution(generator);
        }
      } while (2 * *std::ranges::max_element(inverseHeights) >
               inverseHeights[0] + inverseHeights[1] + inverseHeights[2] + inverseHeights[3]);
      check(order, inverseHeights);
    }

    // shapes on the edges of the grid: with the inverse heights of a flat tetrahedron whose fourth
    // vertex lies above the middle of the others, and with two or three equal ones
    for (const double x : {0.0, 0.1, 1.0 / 3, 0.7, 1.0}) {
      check(order, {3, 1, 1, 1});
      check(order, {2 + x, 1 + x, 1, 0});
      check(order, {1, 1, 1, x});
      check(order, {1, 1, x, x});
      check(order, {1, 1, x, 0});
      check(order, {1 + x, 1, 1, 1});
    }
  }
}

TEST_CASE("Trace constant at the corners of its table" * doctest::test_suite("numerical")) {
  // no interpolation there
  for (std::size_t order = 1; order <= 8; ++order) {
    const auto& constant = numerical::TraceConstant::ofOrder(order);
    CHECK(&constant == &numerical::TraceConstant::ofOrder(order));
    for (const auto& inverseHeights : {std::array<double, 4>{1, 0, 0, 0},
                                       std::array<double, 4>{0, 1, 1, 0},
                                       std::array<double, 4>{1, 1, 0, 1},
                                       std::array<double, 4>{1, 1, 1, 1}}) {
      CHECK(constant(inverseHeights) ==
            doctest::Approx(numerical::TraceConstant::exact(order, inverseHeights)).epsilon(1e-12));
    }
  }
}

} // namespace seissol::unit_test
