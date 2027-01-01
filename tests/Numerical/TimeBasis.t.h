// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Numerical/Functions.h"
#include "Numerical/TimeBasis.h"
#include "TestHelper.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::unit_test {

TEST_CASE_TEMPLATE("Monomial Basis" * doctest::test_suite("numerical"), RealT, float, double) {
  // needed due to absolute error
  constexpr double Delta = 10 * std::numeric_limits<double>::epsilon();

  // https://stackoverflow.com/a/50132998
  const auto taylorTerm = [](auto x, auto j) { return std::pow(x, j) / std::tgamma(j + 1); };
  for (std::size_t i = 1; i < 10; ++i) {
    const auto basis = numerical::MonomialBasis<RealT>(i);
    for (const double span : {15.0, 0.001}) {
      const numerical::TimeStep step{.length = span, .fullLength = span};
      const double unit = numerical::MonomialBasis<RealT>::unit(step);
      for (const auto& fraction : {0.0, 1.0 / 15, 2.0 / 15, 0.0082, 1.0}) {
        const double point = fraction * span;
        const auto exp = basis.point(point, step);
        const auto expD = basis.derivative(point, step);
        const auto expInt = basis.integrate(0, point, step);
        for (std::size_t j = 0; j < i; ++j) {
          CHECK(exp[j] == AbsApprox(static_cast<RealT>(taylorTerm(point / unit, j))).delta(Delta));
          CHECK(expInt[j] ==
                AbsApprox(static_cast<RealT>(unit * taylorTerm(point / unit, j + 1))).delta(Delta));

          // needed due to size_t being unsigned
          if (j > 0) {
            CHECK(
                expD[j] ==
                AbsApprox(static_cast<RealT>(taylorTerm(point / unit, j - 1) / unit)).delta(Delta));
          } else {
            CHECK(expD[j] == AbsApprox(0.0));
          }
        }
      }
    }
  }
}

TEST_CASE("Monomial Basis: the unit of time is the power of two next to a full time step" *
          doctest::test_suite("numerical")) {
  const auto unit = [](double fullLength) {
    return numerical::MonomialBasis<double>::unit({.length = fullLength, .fullLength = fullLength});
  };

  CHECK(unit(1.0) == 1.0);
  CHECK(unit(1.41) == 1.0);
  CHECK(unit(1.42) == 2.0);
  CHECK(unit(0.71) == 1.0);
  CHECK(unit(0.70) == 0.5);
  CHECK(unit(std::ldexp(1.0, -14)) == std::ldexp(1.0, -14));

  // steps without a length
  CHECK(unit(0.0) == 1.0);

  // the length of a step before a synchronization point may differ in the last bits between those
  // who compute it, so it must not matter
  for (const double length : {1.0, 0.71, 0.70, 1e-3, 1e-15, 0.0}) {
    CHECK(numerical::MonomialBasis<double>::unit({.length = length, .fullLength = 1.0}) == 1.0);
  }
}

TEST_CASE_TEMPLATE("Monomial Basis: the unit of time changes no bit of a Taylor series" *
                       doctest::test_suite("numerical"),
                   RealT,
                   float,
                   double) {
  constexpr std::size_t Order = 6;
  const auto basis = numerical::MonomialBasis<RealT>(Order);
  const std::array<RealT, Order> derivatives{1.2e7, -3.4e9, 5.6e10, 7.8e13, -9.1e15, 2.3e18};

  // two different numbers are at least half an epsilon apart, so this accepts none but the same;
  // ICX, however, reorders operations by default, and in another way where it knows the unit
#ifdef __INTEL_LLVM_COMPILER
  constexpr double Epsilons = 64;
#else
  constexpr double Epsilons = 0.25;
#endif
  const auto same = [](RealT value) {
    return AbsApprox(value).epsilon(0).delta(Epsilons * std::numeric_limits<RealT>::epsilon());
  };

  for (const double timestep : {0.0123, 4.56e-4, 3.0}) {
    const numerical::TimeStep step{.length = timestep, .fullLength = timestep};
    const double unit = numerical::MonomialBasis<RealT>::unit(step);
    // a step of a second has the unit one
    const numerical::TimeStep second{.length = 1.0, .fullLength = 1.0};
    const auto sum = [&](const std::vector<RealT>& coeffs, double unitOfCoeffs) {
      RealT result = 0;
      double power = 1;
      for (std::size_t i = 0; i < Order; ++i) {
        result += coeffs[i] * static_cast<RealT>(power * derivatives[i]);
        power *= unitOfCoeffs;
      }
      return result;
    };
    for (const double point : {0.1 * timestep, 0.7 * timestep, timestep, 1.9 * timestep}) {
      CHECK(sum(basis.point(point, step), unit) == same(sum(basis.point(point, second), 1.0)));
      CHECK(sum(basis.derivative(point, step), unit) ==
            same(sum(basis.derivative(point, second), 1.0)));
      CHECK(sum(basis.integrate(0.05 * timestep, point, step), unit) ==
            same(sum(basis.integrate(0.05 * timestep, point, second), 1.0)));
    }
  }
}

TEST_CASE_TEMPLATE("Legendre Basis" * doctest::test_suite("numerical"), RealT, float, double) {
  // needed due to absolute error
  constexpr double Delta = 10 * std::numeric_limits<RealT>::epsilon();
  constexpr double Epsilon = 1000 * std::numeric_limits<RealT>::epsilon();

  for (std::size_t i = 1; i < 10; ++i) {
    const auto basis = numerical::LegendreBasis<RealT>(i);
    constexpr double Span = 15.0;
    // (the full length does not matter to this basis)
    constexpr numerical::TimeStep Step{.length = Span, .fullLength = 2 * Span};
    for (const auto& point : {0.0, 1.0, 2.0, 0.123, 15.0}) {
      const auto exp = basis.point(point, Step);
      const auto expD = basis.derivative(point, Step);
      const auto expInt = basis.integrate(0, point, Step);

      const auto tau = point / Span;
      for (std::size_t j = 0; j < i; ++j) {
        CHECK(exp[j] == AbsApprox(static_cast<RealT>(functions::shiftedLegendre(j, tau, 0)))
                            .delta(Delta)
                            .epsilon(Epsilon));
        CHECK(expD[j] * Span == AbsApprox(static_cast<RealT>(functions::shiftedLegendre(j, tau, 1)))
                                    .delta(Delta)
                                    .epsilon(Epsilon));
        CHECK(expInt[j] / Span ==
              AbsApprox(static_cast<RealT>(functions::shiftedLegendre(j, tau, -1) -
                                           functions::shiftedLegendre(j, 0, -1)))
                  .delta(Delta)
                  .epsilon(Epsilon));
      }
    }
  }
}

} // namespace seissol::unit_test
