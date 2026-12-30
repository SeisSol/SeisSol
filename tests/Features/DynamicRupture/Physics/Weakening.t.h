// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_WEAKENING_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_WEAKENING_T_H_

#include <doctest.h>

#include "Features/DynamicRupture/Physics/Weakening.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>

namespace seissol::unit_test {

namespace weakening {

using dr::friction_law::Weakening;

/// the slip rate that the strength is taken at (m/s)
constexpr double V = dr::friction_law::rs::SeismicSlipRate;

/// the compression of the fault (Pa)
constexpr double Compression = 120e6;

/// the parameters of a law, by and large those of TPV101 and TPV103
constexpr double A = 0.01;
constexpr double B = 0.014;
constexpr double L = 0.02;
constexpr double F0 = 0.6;
constexpr double V0 = 1e-6;

/// a fault that has crept at 1e-12 m/s for long
constexpr double Creep = 1e-12;

/// The integral of `f` over [0, end] by Simpson's rule.
template <typename F>
double integral(double end, const F& f) {
  constexpr std::size_t Steps = 20000;
  const double width = end / Steps;
  double sum = f(0.0) + f(end);
  for (std::size_t i = 1; i < Steps; ++i) {
    sum += (i % 2 == 1 ? 4 : 2) * f(static_cast<double>(i) * width);
  }
  return sum * width / 3;
}

/**
 * Checks `weakening` against the friction coefficient `friction(slip)` of a law
 * at the slip rate V: the strength has to begin and to end with it, and linear
 * slip weakening has to take up as much energy as the law, but for the part
 * `epsilon`.
 */
template <typename F>
void checkAgainst(const Weakening& weakening, double epsilon, const F& friction) {
  // (what is left of the exponentials there is below 1e-17)
  const double end = 40 * L;
  CHECK(weakening.strength == doctest::Approx(friction(0.0) * Compression));
  CHECK(weakening.residual == doctest::Approx(friction(end) * Compression));
  const double energy =
      integral(end, [&](double slip) { return friction(slip) * Compression - weakening.residual; });
  CHECK((weakening.strength - weakening.residual) * weakening.slip / 2 ==
        doctest::Approx(energy).epsilon(epsilon));
}

} // namespace weakening

TEST_CASE("Weakening with linear slip weakening" * doctest::test_suite("dynamicrupture")) {
  // (a negative cohesion strengthens the fault, also where it slides)
  const auto weakening =
      dr::friction_law::linearSlipWeakening(0.6, 0.2, 0.4, -1e6, weakening::Compression);
  CHECK(weakening.strength == doctest::Approx(73e6));
  CHECK(weakening.residual == doctest::Approx(25e6));
  CHECK(weakening.slip == 0.4);
}

TEST_CASE("Weakening with rate and state is that of the law at the seismic "
          "slip rate" *
          doctest::test_suite("dynamicrupture")) {
  using namespace weakening;
  namespace rs = dr::friction_law::rs;
  const auto logarithmic = [](double psi) {
    return A * std::asinh(V / (2 * V0) * std::exp(psi / A));
  };

  SUBCASE("for the aging and the slip law") {
    // both have the friction coefficient of the state, and the same steady
    // state
    constexpr double State = L / Creep;
    const rs::PointParameters point{.a = A, .b = B, .sl0 = L, .f0 = F0, .sr0 = V0, .state = State};
    const auto friction = [&](double state) {
      return logarithmic(F0 + B * std::log(V0 * state / L));
    };

    // the solution of dtheta/dt = 1 - V theta / L. The strength falls linearly
    // but for its end, which adds pi^2 / 3 over the square of the logarithm of
    // V theta / L before the rupture.
    const double distance = std::log(V / Creep);
    checkAgainst(
        rs::agingLawWeakening(point, Compression),
        1.1 * std::numbers::pi * std::numbers::pi / 3 / (distance * distance),
        [&](double slip) { return friction(L / V + (State - L / V) * std::exp(-slip / L)); });

    // the solution of dtheta/dt = -V theta / L ln(V theta / L)
    checkAgainst(rs::slipLawWeakening(point, Compression), 1e-6, [&](double slip) {
      return friction(L / V * std::pow(V * State / L, std::exp(-slip / L)));
    });
  }

  SUBCASE("for fast velocity weakening") {
    constexpr double WeakeningSlipRate = 0.1;
    constexpr double WeakenedFriction = 0.2;
    // a fault that holds a friction coefficient of 0.5
    const double state = A * std::log(2 * V0 / Creep * std::sinh(0.5 / A));
    // (1/2 for contacts that melt)
    for (const double exponent : {1.0, 0.5}) {
      CAPTURE(exponent);
      const double steady =
          WeakenedFriction + (F0 - (B - A) * std::log(V / V0) - WeakenedFriction) /
                                 std::pow(1 + std::pow(V / WeakeningSlipRate, 8 * exponent), 0.125);
      const double steadyState = A * std::log(2 * V0 / V * std::sinh(steady / A));
      checkAgainst(
          rs::fastVelocityWeakening({.a = A, .b = B, .sl0 = L, .f0 = F0, .sr0 = V0, .state = state},
                                    WeakeningSlipRate,
                                    WeakenedFriction,
                                    exponent,
                                    Compression),
          1e-6,
          [&](double slip) {
            return logarithmic(steadyState + (state - steadyState) * std::exp(-slip / L));
          });
    }
  }

  SUBCASE("for severe velocity weakening") {
    // The solution of dtheta/dt = V - V_0 theta / L, which nears the steady
    // state only over a slip of V / V_0 times L. An exponential over L begins
    // as it does.
    constexpr double State = Creep * L / V0;
    const auto friction = [&](double slip) {
      const double steadyState = V * L / V0;
      const double state = steadyState + (State - steadyState) * std::exp(-V0 * slip / (V * L));
      return F0 + A * V / (V + V0) - B * state / (state + L);
    };
    const auto weakening = rs::severeVelocityWeakening(
        {.a = A, .b = B, .sl0 = L, .f0 = F0, .sr0 = V0, .state = State}, Compression);
    CHECK(weakening.strength == doctest::Approx(friction(0) * Compression));
    CHECK(weakening.residual == doctest::Approx(friction(40 * L * V / V0) * Compression));
    constexpr double Step = 1e-5 * L;
    const double slope = (friction(0) - friction(Step)) * Compression / Step;
    CHECK((weakening.strength - weakening.residual) / (weakening.slip / 2) ==
          doctest::Approx(slope).epsilon(1e-4));
  }
}

TEST_CASE("Weakening is limited by the flow of the shear zone" *
          doctest::test_suite("dynamicrupture")) {
  using namespace weakening;
  namespace rs = dr::friction_law::rs;
  const Weakening friction{.strength = 90e6, .residual = 30e6, .slip = 0.4};
  // the flow at twice the slip rate V, with the exponent 2
  const auto limited = [&](double stress) {
    return rs::flowingWeakening(
        friction,
        {.stress = stress, .inverseExponent = 0.5, .logReferenceSlipRate = std::log(2 * V)});
  };

  const auto both = limited(50e6);
  const double flowing = 50e6 / std::numbers::sqrt2;
  CHECK(both.strength == doctest::Approx(flowing * std::tanh(friction.strength / flowing)));
  CHECK(both.residual == doctest::Approx(flowing * std::tanh(friction.residual / flowing)));
  CHECK(both.slip == friction.slip);
  // the energy that the strength takes up while the friction falls exponentially with the slip
  const double energy = integral(40 * friction.slip, [&](double slip) {
    const double strength = friction.residual + (friction.strength - friction.residual) *
                                                    std::exp(-2 * slip / friction.slip);
    return flowing * std::tanh(strength / flowing) - both.residual;
  });
  CHECK((both.strength - both.residual) * both.slip / 2 < energy);

  // a shear zone that does not flow
  const auto solid = limited(std::numeric_limits<double>::infinity());
  CHECK(solid.strength == friction.strength);
  CHECK(solid.residual == friction.residual);
  CHECK(solid.slip == friction.slip);

  // magma, which does not weaken
  const auto liquid = limited(1e3);
  CHECK(liquid.strength == doctest::Approx(1e3 / std::numbers::sqrt2));
  CHECK(liquid.residual == doctest::Approx(liquid.strength));
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_PHYSICS_WEAKENING_T_H_
