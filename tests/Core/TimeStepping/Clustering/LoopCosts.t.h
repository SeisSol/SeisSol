// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/TimeStepping/Clustering/VertexWeights/LoopCosts.h"

#include <cstddef>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace loopcosttest {

/// `value` up to a part `tolerance` of it (doctest adds an absolute one, more than any time here)
inline doctest::Approx near(double value, double tolerance = 1e-9) {
  return doctest::Approx(value).scale(0).epsilon(tolerance);
}

} // namespace loopcosttest

TEST_CASE("The fixed part of the loops comes from their times" *
          doctest::test_suite("initializer")) {
  using initializer::LoopCostFit;
  using loopcosttest::near;
  constexpr double Fixed = 30e-6;
  constexpr double PerElement = 2e-9;
  const auto fitOf = [](const std::vector<std::pair<double, double>>& loops) {
    LoopCostFit fit;
    for (const auto& [elements, time] : loops) {
      fit.add(elements, time);
    }
    return fit;
  };
  const auto time = [&](double elements) { return Fixed + PerElement * elements; };

  SUBCASE("A fixed part and one per element") {
    const auto cost =
        fitOf({{10, time(10)}, {500, time(500)}, {2e4, time(2e4)}, {1e6, time(1e6)}}).cost();
    CHECK(cost.fixed == near(Fixed));
    CHECK(cost.perElement == near(PerElement));
  }

  SUBCASE("Small and large layers count alike") {
    // (each a tenth off, in either direction)
    const auto cost = fitOf({{10, 1.1 * time(10)},
                             {20, 0.9 * time(20)},
                             {1e6, 0.9 * time(1e6)},
                             {2e6, 1.1 * time(2e6)}})
                          .cost();
    CHECK(cost.fixed == near(Fixed, 0.1));
    CHECK(cost.perElement == near(PerElement, 0.1));
  }

  SUBCASE("Loops of about the same size do not tell the parts apart") {
    const auto cost = fitOf({{1000, time(1000)}, {1100, time(1100)}}).cost();
    CHECK(cost.fixed == 0);
    CHECK(cost.perElement == near(time(1050) / 1050, 0.01));
    const auto alone = fitOf({{1000, time(1000)}}).cost();
    CHECK(alone.fixed == 0);
    CHECK(alone.perElement == near(time(1000) / 1000));
  }

  SUBCASE("Then, the fixed part may be known from other loops") {
    const auto cost = fitOf({{1000, time(1000)}, {1100, time(1100)}}).cost(Fixed);
    CHECK(cost.fixed == near(Fixed));
    CHECK(cost.perElement == near(PerElement, 1e-6));
    // a single point source, for which a loop does less than for the cells
    const auto source = fitOf({{1, 8e-6}}).cost(Fixed);
    CHECK(source.fixed == near(8e-6));
    CHECK(source.perElement < 1e-3 * 8e-6);
    // where the sizes tell the parts apart, it does not matter
    const auto told = fitOf({{10, time(10)}, {2e4, time(2e4)}}).cost(0.5 * Fixed);
    CHECK(told.fixed == near(Fixed));
    CHECK(told.perElement == near(PerElement));
  }

  SUBCASE("The fixed part is not negative") {
    // a large layer that takes longer per cell than a small one (e.g. with less of it in a cache)
    const auto growing = fitOf({{1e3, 1e-6}, {1e6, 2e-3}}).cost();
    CHECK(growing.fixed == 0);
    CHECK(growing.perElement > 1e-9);
    CHECK(growing.perElement < 2e-9);
  }

  SUBCASE("Every element takes something") {
    // loops over a few cells that take longer than one over many: a tenth of what the latter takes
    const auto falling = fitOf({{10, 32e-6}, {100, 30e-6}}).cost();
    CHECK(falling.perElement == near(0.1 * 30e-6 / 100, 0.1));
    CHECK(falling.fixed == near(29e-6, 0.01));
    // as good as no difference
    const auto even = fitOf({{10, 30e-6}, {100, 30e-6 + 1e-12}}).cost();
    CHECK(even.perElement == near(0.1 * 30e-6 / 100, 0.1));
    // and what comes out changes little where the least share starts to count
    const auto timesWith = [&](double share) {
      return fitOf({{1, 30e-6}, {1000, 30e-6 / (1 - share)}}).cost();
    };
    CHECK(timesWith(0.0999).perElement == near(timesWith(0.1001).perElement, 0.01));
    CHECK(timesWith(0.0999).fixed == near(timesWith(0.1001).fixed, 0.01));
    CHECK(timesWith(0.2).perElement == near(0.2 * 30e-6 / 0.8 / 1000, 0.01));
  }

  SUBCASE("The fits of several ranks add up") {
    const auto first = fitOf({{10, time(10)}, {2e4, 1.2 * time(2e4)}});
    const auto second = fitOf({{500, 0.9 * time(500)}, {1e6, time(1e6)}});
    const auto both =
        fitOf({{10, time(10)}, {2e4, 1.2 * time(2e4)}, {500, 0.9 * time(500)}, {1e6, time(1e6)}});
    auto sums = first.sums();
    for (std::size_t i = 0; i < sums.size(); ++i) {
      sums[i] += second.sums()[i];
    }
    const auto added = LoopCostFit(sums).cost();
    CHECK(added.fixed == near(both.cost().fixed));
    CHECK(added.perElement == near(both.cost().perElement));
  }

  SUBCASE("Without loops, nothing") {
    LoopCostFit fit;
    fit.add(100, 0);
    CHECK(fit.cost().fixed == 0);
    CHECK(fit.cost().perElement == 0);
  }
}

TEST_CASE("The time of the loops without their fixed part" * doctest::test_suite("initializer")) {
  using initializer::LoopCost;
  using initializer::LoopTime;
  using loopcosttest::near;
  const LoopCost general{.fixed = 30e-6, .perElement = 2e-9};

  SUBCASE("A large cluster speaks for itself") {
    // its cells take a quarter longer than others
    LoopTime loops;
    loops.add(100, general.fixed + 2.5e-9 * 1e6, 1e6, general);
    CHECK(loops.total() == near(100 * 2530e-6));
    CHECK(loops.ofElements() == near(100 * 2500e-6, 1e-3));
  }

  SUBCASE("A few cells cost what others do") {
    // the loops take half as much more than the fixed part in general
    LoopTime loops;
    loops.add(1000, 45e-6, 100, general);
    CHECK(loops.total() == near(45e-3));
    CHECK(loops.ofElements() == near(1000 * 100 * general.perElement, 0.01));
  }

  SUBCASE("Cells whose loops say nothing about them cost something, and alike") {
    // (the layer of a few cells took longer, as it started more kernels)
    initializer::LoopCostFit fit;
    fit.add(300, 60e-6);
    fit.add(3000, 45e-6);
    const auto cost = fit.cost();
    LoopTime few;
    few.add(1000, 60e-6, 300, cost);
    LoopTime many;
    many.add(1000, 45e-6, 3000, cost);
    CHECK(few.ofElements() > 0);
    CHECK(few.ofElements() / 300 == near(many.ofElements() / 3000, 0.05));
  }

  SUBCASE("In between, something of both") {
    LoopTime loops;
    loops.add(1, 80e-6, 15000, general);
    // by itself 50 us, in general 30 us: as much as the fixed part
    CHECK(loops.ofElements() == near(40e-6));
  }

  SUBCASE("Not more than the loops took") {
    LoopTime loops;
    loops.add(1, 10e-6, 1e4, general);
    CHECK(loops.ofElements() == loops.total());
  }

  SUBCASE("Without a fixed part, all of it") {
    LoopTime loops;
    loops.add(10, 1e-6, 10, {.fixed = 0, .perElement = 3e-7});
    CHECK(loops.ofElements() == loops.total());
    CHECK(LoopTime().ofElements() == 0);
  }

  SUBCASE("The loops of all layers and regions count together") {
    LoopTime loops;
    loops.add(100, general.fixed + 2e-9 * 1e6, 1e6, general);
    loops.add(100, 2 * general.fixed + 1e-9 * 5e5, 5e5, {.fixed = 60e-6, .perElement = 1e-9});
    CHECK(loops.total() == near(100 * (2030e-6 + 560e-6)));
    CHECK(loops.ofElements() == near(100 * 2500e-6));
  }
}

} // namespace seissol::unit_test
