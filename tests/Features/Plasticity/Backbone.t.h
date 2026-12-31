// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Features/Plasticity/Physics/Backbone.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <vector>

namespace seissol::unit_test {

// strains from far below the reference strain to the largest one that the elements follow
inline std::vector<double> strainsOfBackbone() {
  constexpr int Count = 4000;
  const double lowest = std::log(1e-8);
  const double highest = std::log(model::plasticity::Backbone::LargestStrain);
  std::vector<double> strains;
  for (int i = 0; i <= Count; ++i) {
    strains.push_back(std::exp(lowest + (highest - lowest) * i / Count));
  }
  return strains;
}

TEST_CASE("The backbone curve of a soil loses half of its stiffness at the reference strain" *
          doctest::test_suite("model")) {
  using model::plasticity::Backbone;
  for (const double exponent : {1.0, 0.919, 0.5}) {
    CAPTURE(exponent);
    CHECK(Backbone::curve(0, exponent) == 0);
    CHECK(Backbone::curve(1, exponent) == doctest::Approx(0.5));
    CHECK(Backbone::curve(1e-9, exponent) == doctest::Approx(1e-9).epsilon(1e-4));
  }
  // with the exponent 1, the stress tends to the shear modulus times the reference strain
  CHECK(Backbone::curve(1e9, 1) == doctest::Approx(1));
}

TEST_CASE("The elements of a soil follow its backbone curve" * doctest::test_suite("model")) {
  using model::plasticity::Backbone;
  const auto strains = strainsOfBackbone();
  for (const double exponent : {1.0, 0.919, 0.7, 0.4}) {
    double before = 1;
    for (const std::size_t count : {2, 3, 5, 10, 20, 50}) {
      CAPTURE(exponent);
      CAPTURE(count);
      const auto backbone = Backbone::sample(count, exponent);
      REQUIRE(backbone.shares.size() == count);
      REQUIRE(backbone.strengths.size() == count);
      CHECK(std::ranges::all_of(backbone.shares, [](double share) { return share > 0; }));
      CHECK(std::accumulate(backbone.shares.begin(), backbone.shares.end(), 0.0) ==
            doctest::Approx(1).epsilon(1e-13));
      // they yield one after the other, the last one where the elements leave the curve
      for (std::size_t i = 1; i < count; ++i) {
        CHECK(backbone.strengths[i] / backbone.shares[i] >
              backbone.strengths[i - 1] / backbone.shares[i - 1]);
      }
      CHECK(backbone.strengths.back() / backbone.shares.back() ==
            doctest::Approx(Backbone::LargestStrain).epsilon(1e-12));

      double above = 0;
      double below = 0;
      for (const double strain : strains) {
        const double error = backbone.stressAt(strain) / Backbone::curve(strain, exponent) - 1;
        above = std::max(above, error);
        below = std::max(below, -error);
      }
      // (up to the first yield and there, they lie above the curve; the share below it is an
      // estimate, good for more than some elements)
      CHECK(above <= backbone.deviation * (1 + 1e-9));
      CHECK(above >= backbone.deviation * 0.9);
      if (count >= 5) {
        CHECK(below <= backbone.deviation * 1.05);
        CHECK(below >= backbone.deviation * 0.85);
      }
      // more elements come closer
      CHECK(backbone.deviation < before);
      before = backbone.deviation;
      // all have yielded
      CHECK(backbone.stressAt(10 * Backbone::LargestStrain) ==
            backbone.stressAt(2 * Backbone::LargestStrain));
    }
  }
  // what the manual says of the usual curves
  CHECK(Backbone::sample(10, 1).deviation < 0.013);
  CHECK(Backbone::sample(20, 1).deviation < 0.0032);
  CHECK(Backbone::sample(10, 0.919).deviation < 0.018);
  CHECK(Backbone::sample(20, 0.919).deviation < 0.0045);
}

TEST_CASE("The elements of a soil share a stress as they do under a load that only grows" *
          doctest::test_suite("model")) {
  using model::plasticity::Backbone;
  const auto backbone = Backbone::sample(10, 0.919);
  for (const double strain : {0.0, 1e-6, 0.01, 0.3, 1.0, 20.0, 999.0}) {
    CAPTURE(strain);
    const auto stresses = backbone.stressesUnder(backbone.stressAt(strain));
    REQUIRE(stresses.size() == backbone.shares.size());
    for (std::size_t i = 0; i < stresses.size(); ++i) {
      CHECK(stresses[i] ==
            doctest::Approx(std::min(backbone.shares[i] * strain, backbone.strengths[i]))
                .epsilon(1e-9)
                .scale(1e-3));
    }
  }
  // more than they can bear together
  CHECK(backbone.stressesUnder(2 * backbone.stressAt(Backbone::LargestStrain)) ==
        backbone.strengths);
}

} // namespace seissol::unit_test
