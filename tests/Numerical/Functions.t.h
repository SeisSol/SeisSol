// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Numerical/Functions.h"
#include "Numerical/StableSum.h"
#include "TestHelper.h"

#include <array>
#include <limits>

namespace seissol::unit_test {

TEST_CASE("Test Jacobi polynomials" * doctest::test_suite("numerical")) {
  constexpr double Epsilon = 10 * std::numeric_limits<double>::epsilon();
  // Compare to Maple reference solution
  CHECK(seissol::functions::jacobiP(0, 1, 0, 0.5) == AbsApprox(1.0).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(1, 0, 0, -0.3) ==
        AbsApprox(-.3000000000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(1, 13, 4, -1.0) ==
        AbsApprox(-5.000000000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(10, 0, 4, -1.0) == AbsApprox(1001.).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(10, 0, 4, -0.3) ==
        AbsApprox(-1.870307686685156).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(10, 0, 4, 0.0) ==
        AbsApprox(0.8671875000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(10, 0, 4, 0.3) ==
        AbsApprox(-.3404032083257812).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(10, 0, 4, 1.0) == AbsApprox(1.).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(2, 1, 4, -1.0) == AbsApprox(15.).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(3, 2, 3, -0.3) ==
        AbsApprox(1.249375000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(4, 3, 2, 0.0) ==
        AbsApprox(0.9375000000000002).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(5, 4, 1, 0.3) ==
        AbsApprox(-1.982012812500000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiP(6, 5, 0, 1.0) == AbsApprox(462.0000000000000).epsilon(Epsilon));
}

TEST_CASE("Test first derivative of Jacobi polynomials" * doctest::test_suite("numerical")) {
  constexpr double Epsilon = 100 * std::numeric_limits<double>::epsilon();
  // Compare to Maple reference solution
  CHECK(seissol::functions::jacobiPDerivative(0, 1, 0, 0.5) == AbsApprox(0.0).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(1, 0, 0, -0.3) ==
        AbsApprox(1.000000000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(1, 13, 4, -0.9) ==
        AbsApprox(9.500000000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(7, 0, 4, -0.3) ==
        AbsApprox(-9.122014125000001).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(7, 0, 4, 0.0) ==
        AbsApprox(7.8750000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(7, 0, 4, 0.3) ==
        AbsApprox(-6.067144125000002).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(7, 0, 4, 0.9) ==
        AbsApprox(-2.71497712500000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(2, 1, 4, -0.9) ==
        AbsApprox(-22.20000000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(3, 2, 3, -0.3) ==
        AbsApprox(3.318750000000000).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(4, 3, 2, 0.0) ==
        AbsApprox(-3.749999999999998).epsilon(Epsilon));
  CHECK(seissol::functions::jacobiPDerivative(5, 4, 1, 0.3) ==
        AbsApprox(-15.37232812500000).epsilon(Epsilon));
}

TEST_CASE("Test Dubiner polynomials" * doctest::test_suite("numerical")) {
  constexpr double Epsilon = 10 * std::numeric_limits<double>::epsilon();
  const std::vector<std::array<double, 7>> tests = {
      {0, 0, 0, 0.25, 0.25, 0.25, 1},
      {1, 0, 0, 0.25, 0.25, 0.25, 0.},
      {0, 1, 0, 0.25, 0.25, 0.25, 0.},
      {0, 0, 1, 0.25, 0.25, 0.25, 0.},
      {2, 0, 0, 0.25, 0.25, 0.25, -0.1250},
      {1, 1, 0, 0.25, 0.25, 0.25, 0.},
      {0, 2, 0, 0.25, 0.25, 0.25, -0.3125},
      {1, 0, 1, 0.25, 0.25, 0.25, 0.},
      {0, 1, 1, 0.25, 0.25, 0.25, 0.},
      {0, 0, 2, 0.25, 0.25, 0.25, -0.5625},
      {3, 0, 0, 0.25, 0.25, 0.25, -0.},
      {2, 1, 0, 0.25, 0.25, 0.25, -0.125000},
      {1, 2, 0, 0.25, 0.25, 0.25, -0.},
      {0, 3, 0, 0.25, 0.25, 0.25, 0.125000},
      {2, 0, 1, 0.25, 0.25, 0.25, -0.125000},
      {1, 1, 1, 0.25, 0.25, 0.25, 0.},
      {0, 2, 1, 0.25, 0.25, 0.25, -0.31250000000000000000},
      {1, 0, 2, 0.25, 0.25, 0.25, -0.},
      {0, 1, 2, 0.25, 0.25, 0.25, -0.},
      {0, 0, 3, 0.25, 0.25, 0.25, 0.437500},
      {0, 0, 0, 0., 0.5, 0.5, 1.},
      {1, 0, 0, 0., 0.5, 0.5, 0.},
      {0, 1, 0, 0., 0.5, 0.5, 1.0},
      {0, 0, 1, 0., 0.5, 0.5, 1.0},
      {2, 0, 0, 0., 0.5, 0.5, 0.},
      {1, 1, 0, 0., 0.5, 0.5, 0.},
      {0, 2, 0, 0., 0.5, 0.5, 0.75},
      {1, 0, 1, 0., 0.5, 0.5, 0.},
      {0, 1, 1, 0., 0.5, 0.5, 2.00},
      {0, 0, 2, 0., 0.5, 0.5, -0.25},
      {3, 0, 0, 0., 0.5, 0.5, 0.},
      {2, 1, 0, 0., 0.5, 0.5, 0.},
      {1, 2, 0, 0., 0.5, 0.5, 0.},
      {0, 3, 0, 0., 0.5, 0.5, 0.500},
      {2, 0, 1, 0., 0.5, 0.5, 0.},
      {1, 1, 1, 0., 0.5, 0.5, 0.},
      {0, 2, 1, 0., 0.5, 0.5, 2.2500000000000000000},
      {1, 0, 2, 0., 0.5, 0.5, 0.},
      {0, 1, 2, 0., 0.5, 0.5, 1.0},
      {0, 0, 3, 0., 0.5, 0.5, -0.750},
      {0, 0, 0, 0., 1.0, 0., 1.},
      {1, 0, 0, 0., 1.0, 0., 0.},
      {0, 1, 0, 0., 1.0, 0., 2.0},
      {0, 0, 1, 0., 1.0, 0., -1.},
      {2, 0, 0, 0., 1.0, 0., 0.},
      {1, 1, 0, 0., 1.0, 0., 0.},
      {0, 2, 0, 0., 1.0, 0., 3.00},
      {1, 0, 1, 0., 1.0, 0., -0.},
      {0, 1, 1, 0., 1.0, 0., -2.0},
      {0, 0, 2, 0., 1.0, 0., 1.},
      {3, 0, 0, 0., 1.0, 0., 0.},
      {2, 1, 0, 0., 1.0, 0., 0.},
      {1, 2, 0, 0., 1.0, 0., 0.},
      {0, 3, 0, 0., 1.0, 0., 4.000},
      {2, 0, 1, 0., 1.0, 0., -0.},
      {1, 1, 1, 0., 1.0, 0., -0.},
      {0, 2, 1, 0., 1.0, 0., -3.0000000000000000000},
      {1, 0, 2, 0., 1.0, 0., 0.},
      {0, 1, 2, 0., 1.0, 0., 2.0},
      {0, 0, 3, 0., 1.0, 0., -1.}};
  for (const auto& t : tests) {
    CHECK(
        seissol::functions::tetraDubinerP(
            {static_cast<unsigned>(t[0]), static_cast<unsigned>(t[1]), static_cast<unsigned>(t[2])},
            {t[3], t[4], t[5]}) == AbsApprox(t[6]).epsilon(Epsilon));
  }
}

TEST_CASE("Legendre Polynomials" * doctest::test_suite("numerical")) {
  constexpr double Epsilon = 10 * std::numeric_limits<double>::epsilon();

  // compare some common contraints first
  CHECK(seissol::functions::shiftedLegendre(0, 0.5, 1) == AbsApprox(0.0).epsilon(Epsilon));

  CHECK(seissol::functions::shiftedLegendre(0, 0.5, 2) == AbsApprox(0.0).epsilon(Epsilon));
  CHECK(seissol::functions::shiftedLegendre(1, 0.5, 2) == AbsApprox(0.0).epsilon(Epsilon));

  CHECK(seissol::functions::shiftedLegendre(0, 0, 0) ==
        AbsApprox(seissol::functions::shiftedLegendre(0, 1.0, 0)).epsilon(Epsilon));
  CHECK(seissol::functions::shiftedLegendre(1, 0, 1) ==
        AbsApprox(seissol::functions::shiftedLegendre(1, 1.0, 1)).epsilon(Epsilon));
  CHECK(seissol::functions::shiftedLegendre(2, 0, 2) ==
        AbsApprox(seissol::functions::shiftedLegendre(2, 1.0, 2)).epsilon(Epsilon));

  // the values, derivatives and integrals at 1/4, from exact rational arithmetic
  const std::array<std::array<double, 4>, 6> atQuarter = {
      {{1, -0.5, 2.0, -0.1875},
       {5, -0.08984375, -4.453125, 0.02783203125},
       {8, -0.073638916015625, -5.5458984375, 0.01444244384765625},
       {11, -0.06387138366699219, -6.458152770996094, 0.00917351245880127},
       {15, 0.21001850068569183, 1.9134244322776794, -0.001494862837716937},
       {19, -0.13776721022441052, 6.252905929577537, -0.00308531542577839}}};
  for (const auto& [degree, value, derivative, integral] : atQuarter) {
    const auto n = static_cast<int>(degree);
    CHECK(seissol::functions::shiftedLegendre(n, 0.25, 0) == AbsApprox(value).epsilon(Epsilon));
    CHECK(seissol::functions::shiftedLegendre(n, 0.25, 1) ==
          AbsApprox(derivative).epsilon(n * (n + 1) * Epsilon));
    CHECK(seissol::functions::shiftedLegendre(n, 0.25, -1) == AbsApprox(integral).epsilon(Epsilon));
  }

  // compare derivatives
  constexpr auto Spacing = 1000;
  for (unsigned n = 0; n < 20; ++n) {
    // test pointwise; the recurrences round in every step, and compilers that reorder operations
    // (ICX by default) do not even round the same expression alike everywhere
    const double tolerance = (1 + n) * Epsilon;
    for (int i = 0; i <= Spacing; ++i) {
      const auto x = i / static_cast<double>(Spacing);
      CHECK(seissol::functions::shiftedLegendre(n, x, 0) ==
            AbsApprox(functions::dubinerP<1>({n}, {x})).epsilon(tolerance));
      CHECK(seissol::functions::shiftedLegendre(n, x, 1) ==
            AbsApprox(functions::gradDubinerP<1>({n}, {x})[0])
                .epsilon((1 + n * (n + 1)) * tolerance));
    }

    // test integral
    numerical::StableAccumulator<double> acc;
    for (int i = 0; i < Spacing; ++i) {
      const auto x = i / static_cast<double>(Spacing);
      const auto xp = (i + 1) / static_cast<double>(Spacing);

      // reference via trapezoid
      acc += (seissol::functions::shiftedLegendre(n, x, 0) +
              seissol::functions::shiftedLegendre(n, xp, 0)) /
             static_cast<double>(2 * Spacing);

      // (note: _very_ high error tolerance; due to the trapezoidal sum)
      CHECK(seissol::functions::shiftedLegendre(n, xp, -1) -
                seissol::functions::shiftedLegendre(n, 0, -1) ==
            AbsApprox(acc.result()).epsilon(0.001));
    }
  }
}

} // namespace seissol::unit_test
