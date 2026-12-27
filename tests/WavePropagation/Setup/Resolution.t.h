// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_RESOLUTION_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_RESOLUTION_T_H_

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Parallel/MPI.h"
#include "WavePropagation/Setup/Resolution.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("A wave loses 5 % over 50 wavelengths where an order just resolves it" *
          doctest::test_suite("wavepropagation")) {
  double last = 0;
  for (std::size_t order = 1; order <= 8; ++order) {
    CAPTURE(order);
    const double found = initializer::largestWaveNumber(order);
    CHECK(found > last);
    last = found;

    // the leading term of the dissipation in one dimension, for the length of the cell there
    const double waveNumber = found / 1.37;
    const auto degree = static_cast<int>(order) - 1;
    double quotient = 1;
    for (int i = degree + 1; i <= 2 * degree + 1; ++i) {
      quotient *= i;
    }
    const double decayPerRadian =
        0.5 * std::pow(waveNumber, 2 * degree + 1) / (quotient * quotient);
    CHECK(decayPerRadian * 50 * 2 * M_PI == doctest::Approx(0.05));
  }
}

TEST_CASE("The longest edge of a cell" * doctest::test_suite("wavepropagation")) {
  using Vertices = std::array<std::array<double, Cell::Dim>, Cell::NumVertices>;
  const std::vector<Vertices> vertices{{{{0, 0, 0}, {3, 0, 0}, {0, 4, 0}, {0, 0, 1}}},
                                       {{{1, 1, 1}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}}}};
  const std::vector<int> groups(vertices.size(), 0);
  const auto cells = initializer::CellToVertexArray::fromVectors(vertices, groups);
  CHECK(initializer::longestEdge(cells, 0) == doctest::Approx(5));
  CHECK(initializer::longestEdge(cells, 1) == doctest::Approx(std::numbers::sqrt2));
}

TEST_CASE("The frequencies that parts of the volume resolve" *
          doctest::test_suite("wavepropagation")) {
  // (every rank has the same cells here, so that all of them together have the same shares)
  const auto resolved = [](const std::vector<double>& frequencies,
                           const std::vector<double>& volumes) {
    return initializer::resolvedByVolume(frequencies, volumes);
  };
  REQUIRE(initializer::ResolvedShares == std::array<double, 4>{1.0, 0.99, 0.9, 0.5});

  SUBCASE("Cells of the same volume") {
    // 1, 2, ..., 1000 Hz
    std::vector<double> frequencies(1000);
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
      frequencies[i] = static_cast<double>(frequencies.size() - i);
    }
    const auto found = resolved(frequencies, std::vector<double>(frequencies.size(), 2.5));
    CHECK(found[0] == doctest::Approx(1));
    const std::array<double, 4> expected{1, 11, 101, 501};
    for (std::size_t i = 1; i < found.size(); ++i) {
      CAPTURE(i);
      // from below, to 1 %
      CHECK(found[i] <= expected[i] * (1 + 1e-9));
      CHECK(found[i] >= expected[i] / 1.0101);
    }
  }

  SUBCASE("The volume counts, not the number of the cells") {
    const auto found = resolved({4, 1, 1, 1, 2}, {95, 0.1, 0.1, 0.1, 4.7});
    CHECK(found[0] == doctest::Approx(1));
    CHECK(found[1] <= 2.0 + 1e-9);
    CHECK(found[1] >= 2.0 / 1.0101);
    CHECK(found[2] <= 4.0 + 1e-9);
    CHECK(found[2] >= 4.0 / 1.0101);
    CHECK(found[3] == found[2]);
  }

  SUBCASE("Cells that are all alike") {
    for (const double frequency : resolved({7, 7, 7}, {1, 2, 3})) {
      CHECK(frequency == doctest::Approx(7));
    }
  }

  SUBCASE("No cells") {
    for (const double frequency : resolved({}, {})) {
      CHECK(frequency == 0);
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_RESOLUTION_T_H_
