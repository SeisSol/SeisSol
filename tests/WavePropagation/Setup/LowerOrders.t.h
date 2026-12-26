// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_LOWERORDERS_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_LOWERORDERS_T_H_

#include <doctest.h>

#include "ConstantTerms.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/LowerOrders.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace lowerorderstest {

using Vertices = std::array<std::array<double, Cell::Dim>, Cell::NumVertices>;

/// A cell with the longest edge `edge`, whose center is `distance` away from that of any other of
/// these cells with the distance zero.
inline Vertices cellOf(double edge, double distance = 0) {
  const double side = edge / std::sqrt(2.0);
  const double begin = distance - side / 4;
  const double other = -side / 4;
  return {{{begin, other, other},
           {begin + side, other, other},
           {begin, other + side, other},
           {begin, other, other + side}}};
}

/// The parameters of a medium whose slowest waves have the speed 2 in a solid, and 4 in a fluid.
inline std::map<std::string, double> medium() {
  return {{"rho", 1.0}, {"mu", 4.0}, {"lambda", 16.0}, {"Qp", 100.0}, {"Qs", 50.0}};
}

inline std::unique_ptr<data::DataReader> constantModel(const std::string& /*path*/,
                                                       const std::vector<std::string>& /*inputs*/) {
  return std::make_unique<ConstantTerms>(medium());
}

/// The speed of the slowest waves in the medium in the configuration `config`, if that can compute
/// in it.
inline std::optional<double> slowestSpeed(ConfigId config) {
  return dispatchConfig(config, [&](auto cfg) -> std::optional<double> {
    using MaterialT = model::MaterialOf<decltype(cfg)>;
    ConstantTerms terms(medium());
    if (!initializer::missingMaterialParameters<MaterialT>(data::suppliedParameters(terms))
             .empty()) {
      return {};
    }
    const bool fluid = MaterialT::Type == model::MaterialType::Acoustic ||
                       MaterialT::Type == model::MaterialType::Viscoacoustic;
    return fluid ? 4.0 : 2.0;
  });
}

/// A run in the configuration `config` that may lower its order to every other one it is built in.
inline initializer::parameters::RunConfigs runWithLowerOrders(ConfigId config) {
  initializer::parameters::RunConfigs runConfigs;
  runConfigs.config = config;
  for (std::size_t order = 1; order < configValue(config).convergenceOrder; ++order) {
    if (findOrder(config, order).has_value()) {
      runConfigs.lowerOrders.orders.push_back(order);
    }
  }
  runConfigs.lowerOrders.frequency = 3.0;
  return runConfigs;
}

inline std::vector<int> choose(const initializer::CellToVertexArray& cells,
                               const initializer::parameters::RunConfigs& runConfigs) {
  const auto chosen =
      initializer::chooseLowerOrders(cells, runConfigs, {"medium.yaml"}, constantModel);
  return {chosen.begin(), chosen.end()};
}

} // namespace lowerorderstest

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

TEST_CASE("A cell takes the lowest order that resolves the waves" *
          doctest::test_suite("wavepropagation")) {
  using namespace lowerorderstest;
  for (ConfigId config = 0; config < builtConfigCount(); ++config) {
    CAPTURE(configName(configValue(config)));
    const auto runConfigs = runWithLowerOrders(config);
    const auto lower = runConfigs.lowerConfigs(config);
    const auto speed = slowestSpeed(config);
    if (lower.empty() || !speed.has_value()) {
      continue;
    }

    // edges just below and just above the longest one that each lower order resolves the waves in
    const double length = speed.value() / (2 * M_PI * runConfigs.lowerOrders.frequency);
    std::vector<Vertices> cells;
    std::vector<int> expected;
    for (std::size_t i = 0; i < lower.size(); ++i) {
      const auto order = configValue(lower[i]).convergenceOrder;
      const double edge = length * initializer::largestWaveNumber(order);
      cells.push_back(cellOf(edge * 0.999));
      expected.push_back(static_cast<int>(order));
      cells.push_back(cellOf(edge * 1.001));
      expected.push_back(
          i + 1 < lower.size() ? static_cast<int>(configValue(lower[i + 1]).convergenceOrder) : 0);
    }
    const std::vector<int> groups(cells.size(), 1);
    auto array = initializer::CellToVertexArray::fromVectors(cells, groups);
    CHECK(choose(array, runConfigs) == expected);

    // the edges count as averaged over the neighbors
    array.averageOverNeighbors = [&](std::vector<double>& edges) {
      REQUIRE(edges.size() == cells.size());
      CHECK(edges[0] ==
            doctest::Approx(0.999 * length *
                            initializer::largestWaveNumber(static_cast<std::size_t>(expected[0]))));
      std::ranges::fill(edges, edges[0]);
    };
    CHECK(choose(array, runConfigs) == std::vector<int>(cells.size(), expected[0]));
  }
}

TEST_CASE("The cells at a fault and close to it keep their order" *
          doctest::test_suite("wavepropagation")) {
  using namespace lowerorderstest;
  for (ConfigId config = 0; config < builtConfigCount(); ++config) {
    CAPTURE(configName(configValue(config)));
    auto runConfigs = runWithLowerOrders(config);
    const auto lower = runConfigs.lowerConfigs(config);
    const auto speed = slowestSpeed(config);
    if (lower.empty() || !speed.has_value()) {
      continue;
    }
    const auto lowest = static_cast<int>(configValue(lower.front()).convergenceOrder);
    const double wavelength = speed.value() / runConfigs.lowerOrders.frequency;

    // cells far smaller than the lowest order needs them, in a row; the first one is at the fault
    const std::vector<double> distances{0, 0.1, 1.4, 1.6, 2.4, 2.6, 30};
    std::vector<Vertices> cells;
    cells.reserve(distances.size());
    for (const auto distance : distances) {
      cells.push_back(cellOf(1e-4 * wavelength, distance * wavelength));
    }
    const std::vector<int> groups(cells.size(), 1);
    auto array = initializer::CellToVertexArray::fromVectors(cells, groups);
    array.atFault = [](std::size_t cell) { return cell == 0; };
    for (const double wavelengths : {0.0, 1.5, 2.5}) {
      CAPTURE(wavelengths);
      runConfigs.lowerOrders.faultWavelengths = wavelengths;
      const auto chosen = choose(array, runConfigs);
      REQUIRE(chosen.size() == cells.size());
      for (std::size_t cell = 0; cell < cells.size(); ++cell) {
        CAPTURE(cell);
        const bool close = cell == 0 || distances[cell] < wavelengths;
        CHECK(chosen[cell] == (close ? 0 : lowest));
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_LOWERORDERS_T_H_
