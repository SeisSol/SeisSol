// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_ANISOTROPICSLIPRATE_T_H_
#define SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_ANISOTROPICSLIPRATE_T_H_

// common::solveSlipRate projects the impedance only for an anisotropic material; for every other
// one, each projection collapses to the scalar impedance and there is nothing to check here. The
// tests run for the anisotropic configurations of the build.

#include <doctest.h>

#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Physics/FaultStrength.h"
#include "Features/DynamicRupture/Physics/NonlinearDamping.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <cmath>
#include <limits>

namespace seissol::unit_test {

namespace anisotropicsliprate {

using seissol::dr::ImpedanceMatrices;
using seissol::dr::ImpedancesAndEta;

/// eta = (Y+ + Y-)^-1 of a homogeneous fault in a VTI tilted out of the fault plane, rounded.
/// Symmetric positive definite, with both a shear/shear and a normal/shear coupling.
template <typename Cfg>
ImpedanceMatrices<Cfg> testImpedance() {
  ImpedanceMatrices<Cfg> impedanceMatrices;
  auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta);
  eta(0, 0) = 3.818e6;
  eta(1, 1) = 2.106e6;
  eta(2, 2) = 2.337e6;
  eta(0, 1) = eta(1, 0) = 2.11e5;
  eta(0, 2) = eta(2, 0) = 1.9e4;
  eta(1, 2) = eta(2, 1) = -2.1e4;
  return impedanceMatrices;
}

/// eta with a deliberately asymmetric shear block. Physical impedances are self-adjoint, which
/// makes eta and its transpose interchangeable -- this one tells them apart.
template <typename Cfg>
ImpedanceMatrices<Cfg> asymmetricImpedance() {
  ImpedanceMatrices<Cfg> impedanceMatrices;
  auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta);
  eta(0, 0) = 3.8e6;
  eta(0, 1) = 1.1e5;
  eta(0, 2) = 2.2e5;
  eta(1, 0) = 3.3e5;
  eta(1, 1) = 2.1e6;
  eta(1, 2) = 4.4e5;
  eta(2, 0) = 5.5e5;
  eta(2, 1) = 6.6e5;
  eta(2, 2) = 2.3e6;
  return impedanceMatrices;
}

template <typename Cfg>
ImpedanceMatrices<Cfg> isotropicImpedance(Real<Cfg> etaS) {
  ImpedanceMatrices<Cfg> impedanceMatrices;
  auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta);
  eta(0, 0) = 3.818e6;
  eta(1, 1) = etaS;
  eta(2, 2) = etaS;
  return impedanceMatrices;
}

/// The normal traction V (eta n)_n that comes with the slip of `solution`; it compresses the fault.
template <typename Cfg>
Real<Cfg>
    normalTractionOf(ImpedanceMatrices<Cfg> impedanceMatrices,
                     const seissol::dr::friction_law::common::SlipRateSolution<Cfg>& solution) {
  const auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta);
  return solution.slipRate * (eta(0, 1) * solution.direction1 + eta(0, 2) * solution.direction2);
}

/// Residual of tau0 = ((S + D) I + V eta_ss) n with S = strength + slope * V * (eta n)_n and the
/// traction D of a damping, relative to the trial traction. Zero for the exact solution, whatever
/// route produced it. `fluidPressure` is the rise of the pressure of the pore fluid, which takes
/// compression off the fault.
template <typename Cfg>
Real<Cfg> slipRateResidual(ImpedanceMatrices<Cfg> impedanceMatrices,
                           const seissol::dr::friction_law::common::SlipRateSolution<Cfg>& solution,
                           Real<Cfg> traction1,
                           Real<Cfg> traction2,
                           Real<Cfg> strength,
                           Real<Cfg> strengthSlope,
                           Real<Cfg> dampingTraction = 0,
                           Real<Cfg> fluidPressure = 0) {
  using real = Real<Cfg>;
  const auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta);
  const real slip1 = solution.slipRate * solution.direction1;
  const real slip2 = solution.slipRate * solution.direction2;

  const real localStrength =
      strength +
      strengthSlope * (normalTractionOf<Cfg>(impedanceMatrices, solution) - fluidPressure) +
      dampingTraction;

  const real residual1 =
      traction1 - (eta(1, 1) * slip1 + eta(1, 2) * slip2) - localStrength * solution.direction1;
  const real residual2 =
      traction2 - (eta(2, 1) * slip1 + eta(2, 2) * slip2) - localStrength * solution.direction2;

  return std::sqrt(residual1 * residual1 + residual2 * residual2) /
         std::sqrt(traction1 * traction1 + traction2 * traction2);
}

} // namespace anisotropicsliprate

// ---------------------------------------------------------------------------
// The solve the linear slip weakening laws and the fault receiver output share. It is checked
// against the equations it is supposed to satisfy, not against a second implementation of the
// same sweep, so a regression in either direction shows up here.
// ---------------------------------------------------------------------------
TEST_CASE_TEMPLATE_DEFINE("Anisotropic slip rate solve" * doctest::test_suite("dynamicrupture"),
                          Cfg,
                          AnisotropicSlipRateSolve) {
  using namespace anisotropicsliprate;
  using real = Real<Cfg>;

  using seissol::dr::friction_law::FaultStrength;
  using seissol::dr::friction_law::PressurizedStrength;
  using seissol::dr::friction_law::common::SlipRateSolution;
  using seissol::dr::friction_law::common::solveSlipRate;
  using seissol::dr::friction_law::nrd::Damping;
  using seissol::dr::friction_law::nrd::dampingTraction;
  using seissol::dr::friction_law::nrd::NoDamping;

  const ImpedancesAndEta<Cfg> impAndEta{};
  constexpr real Strength = 30.0e6;
  constexpr real Slope = 0.6;
  // two sweeps leave a truncation error below 1e-4 for an overshoot up to 100 percent, single
  // precision adds a few 1e-6 on top; dropping the normal coupling misses by 2e-2
  constexpr real ResidualBar = 5e-4;

  SUBCASE("solves its defining equations") {
    const auto impedanceMatrices = testImpedance<Cfg>();

    for (const real overshoot : {0.02, 0.1, 0.5, 1.0}) {
      for (const real angle : {0.0, 0.7, 2.4, 4.9}) {
        const real magnitude = Strength * (1 + overshoot);
        const real traction1 = magnitude * std::cos(angle);
        const real traction2 = magnitude * std::sin(angle);

        SlipRateSolution<Cfg> solution{};
        solveSlipRate<Cfg>(impAndEta,
                           impedanceMatrices,
                           traction1,
                           traction2,
                           magnitude,
                           FaultStrength<real>{Strength, Slope},
                           NoDamping{},
                           solution);

        REQUIRE(solution.slipRate > 0);
        CHECK(std::abs(std::sqrt(solution.direction1 * solution.direction1 +
                                 solution.direction2 * solution.direction2) -
                       1) < 1e-6);
        CHECK(slipRateResidual(impedanceMatrices, solution, traction1, traction2, Strength, Slope) <
              ResidualBar);
        // a state may follow the strength, which thus has to be the one at the slip rate
        CHECK(solution.strength ==
              doctest::Approx(Strength + Slope * normalTractionOf<Cfg>(impedanceMatrices, solution))
                  .epsilon(1e-5));
      }
    }
  }

  SUBCASE("solves its defining equations with nonlinear radiation damping") {
    // the damping acts along the slip, as the strength does, and takes a good part of the traction
    const auto impedanceMatrices = testImpedance<Cfg>();
    const Damping<real> damping{16e6, 1.2, 4};

    for (const real overshoot : {0.02, 0.1, 0.5, 1.0}) {
      for (const real angle : {0.0, 0.7, 2.4, 4.9}) {
        const real magnitude = Strength * (1 + overshoot);
        const real traction1 = magnitude * std::cos(angle);
        const real traction2 = magnitude * std::sin(angle);

        SlipRateSolution<Cfg> undamped{};
        solveSlipRate<Cfg>(impAndEta,
                           impedanceMatrices,
                           traction1,
                           traction2,
                           magnitude,
                           FaultStrength<real>{Strength, Slope},
                           NoDamping{},
                           undamped);
        SlipRateSolution<Cfg> solution{};
        solveSlipRate<Cfg>(impAndEta,
                           impedanceMatrices,
                           traction1,
                           traction2,
                           magnitude,
                           FaultStrength<real>{Strength, Slope},
                           damping,
                           solution);

        REQUIRE(solution.slipRate > 0);
        CHECK(solution.slipRate <= undamped.slipRate);
        CHECK(slipRateResidual(impedanceMatrices,
                               solution,
                               traction1,
                               traction2,
                               Strength,
                               Slope,
                               dampingTraction(damping, solution.slipRate).value) < ResidualBar);
      }
    }
  }

  SUBCASE("solves its defining equations with thermal pressurization") {
    // the heating of the step presses the fluid by up to 23 MPa, which weakens the fault while the
    // coupling strengthens it
    const auto impedanceMatrices = testImpedance<Cfg>();
    constexpr real Pressurization = 0.05;
    const PressurizedStrength<real> strength{Strength, Slope, Pressurization, 5e6};

    const auto check = [&](const auto& damping, const auto& tractionOf) {
      for (const real overshoot : {0.02, 0.1, 0.5, 1.0}) {
        for (const real angle : {0.0, 0.7, 2.4, 4.9}) {
          CAPTURE(overshoot);
          CAPTURE(angle);
          const real magnitude = Strength * (1 + overshoot);
          const real traction1 = magnitude * std::cos(angle);
          const real traction2 = magnitude * std::sin(angle);

          SlipRateSolution<Cfg> solution{};
          solveSlipRate<Cfg>(impAndEta,
                             impedanceMatrices,
                             traction1,
                             traction2,
                             magnitude,
                             strength,
                             damping,
                             solution);

          REQUIRE(solution.slipRate > 0);
          REQUIRE(solution.strength > 5e6);
          CHECK(slipRateResidual<Cfg>(impedanceMatrices,
                                      solution,
                                      traction1,
                                      traction2,
                                      Strength,
                                      Slope,
                                      tractionOf(solution.slipRate),
                                      Pressurization * solution.strength * solution.slipRate) <
                ResidualBar);
        }
      }
    };
    check(NoDamping{}, [](real /*slipRate*/) { return static_cast<real>(0); });
    const Damping<real> damping{16e6, 1.2, 4};
    check(damping, [&](real slipRate) { return dampingTraction(damping, slipRate).value; });
  }

  SUBCASE("the normal coupling is what closes the equations") {
    // dropping the strength slope is the state this solve replaces; it has to miss the residual
    // bar by a wide margin, otherwise the check above would pass for the wrong reason
    const auto impedanceMatrices = testImpedance<Cfg>();
    const real traction1 = Strength * 1.5 * std::cos(0.7);
    const real traction2 = Strength * 1.5 * std::sin(0.7);

    SlipRateSolution<Cfg> uncoupled{};
    solveSlipRate<Cfg>(impAndEta,
                       impedanceMatrices,
                       traction1,
                       traction2,
                       Strength * 1.5,
                       FaultStrength<real>{Strength, 0},
                       NoDamping{},
                       uncoupled);

    CHECK(slipRateResidual(impedanceMatrices, uncoupled, traction1, traction2, Strength, Slope) >
          10 * ResidualBar);
  }

  SUBCASE("isotropic impedance") {
    // no shear/shear and no normal/shear coupling: the slip is parallel to the trial traction and
    // the slip rate is the classical one, for any strength slope
    constexpr real EtaS = 2.2e6;
    const auto impedanceMatrices = isotropicImpedance<Cfg>(EtaS);
    const real magnitude = Strength * 1.5;
    const real angle = 0.7;
    const real traction1 = magnitude * std::cos(angle);
    const real traction2 = magnitude * std::sin(angle);

    SlipRateSolution<Cfg> solution{};
    solveSlipRate<Cfg>(impAndEta,
                       impedanceMatrices,
                       traction1,
                       traction2,
                       magnitude,
                       FaultStrength<real>{Strength, Slope},
                       NoDamping{},
                       solution);

    CHECK(solution.slipRate == doctest::Approx((magnitude - Strength) / EtaS).epsilon(1e-5));
    CHECK(solution.direction1 == doctest::Approx(std::cos(angle)).epsilon(1e-6));
    CHECK(solution.direction2 == doctest::Approx(std::sin(angle)).epsilon(1e-6));
    CHECK(solution.etaEff == doctest::Approx(EtaS).epsilon(1e-6));
    CHECK(solution.strength == doctest::Approx(Strength).epsilon(1e-6));
  }

  SUBCASE("locked fault") {
    const auto impedanceMatrices = testImpedance<Cfg>();
    const real magnitude = Strength * 0.5;

    SlipRateSolution<Cfg> solution{};
    solveSlipRate<Cfg>(impAndEta,
                       impedanceMatrices,
                       magnitude * std::cos(0.7),
                       magnitude * std::sin(0.7),
                       magnitude,
                       FaultStrength<real>{Strength, Slope},
                       NoDamping{},
                       solution);

    CHECK(solution.slipRate == static_cast<real>(0.0));
  }

  SUBCASE("vanishing trial traction") {
    const auto impedanceMatrices = testImpedance<Cfg>();

    SlipRateSolution<Cfg> solution{};
    solveSlipRate<Cfg>(impAndEta,
                       impedanceMatrices,
                       0.0,
                       0.0,
                       0.0,
                       FaultStrength<real>{Strength, Slope},
                       NoDamping{},
                       solution);

    CHECK(solution.slipRate == static_cast<real>(0.0));
    CHECK(std::isfinite(solution.direction1));
    CHECK(std::isfinite(solution.direction2));
  }

  SUBCASE("trial traction next to zero on a fault without strength") {
    // what a wave brings to a fault that nothing has loaded yet, down to the subnormal numbers
    const auto impedanceMatrices = testImpedance<Cfg>();
    constexpr real Smallest = std::numeric_limits<real>::min();

    const auto check = [&](const auto& damping) {
      for (const real magnitude : {std::numeric_limits<real>::denorm_min(),
                                   Smallest / 1000,
                                   Smallest,
                                   Smallest * 1000,
                                   std::sqrt(Smallest)}) {
        for (const real angle : {0.0, 0.7, 2.4, 4.9}) {
          CAPTURE(magnitude);
          CAPTURE(angle);
          SlipRateSolution<Cfg> solution{};
          solveSlipRate<Cfg>(impAndEta,
                             impedanceMatrices,
                             magnitude * std::cos(angle),
                             magnitude * std::sin(angle),
                             magnitude,
                             FaultStrength<real>{0, Slope},
                             damping,
                             solution);

          CHECK(std::isfinite(solution.slipRate));
          CHECK(solution.slipRate >= 0);
          CHECK(std::isfinite(solution.direction1));
          CHECK(std::isfinite(solution.direction2));
          CHECK(std::isfinite(solution.projectedTraction));
        }
      }
    };
    check(NoDamping{});
    check(Damping<real>{16e6, 1.2, 4});
  }
}

TEST_CASE_TEMPLATE_APPLY(AnisotropicSlipRateSolve,
                         ConfigsOfMaterial<model::MaterialType::Anisotropic>);

// ---------------------------------------------------------------------------
// The projections of eta the friction laws use. They index a flat, column-major array, so the
// checks below state which index is the row and which the column.
// ---------------------------------------------------------------------------
TEST_CASE_TEMPLATE_DEFINE("Anisotropic impedance projections" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          AnisotropicImpedanceProjections) {
  using namespace anisotropicsliprate;
  using real = Real<Cfg>;

  namespace common = seissol::dr::friction_law::common;

  const ImpedancesAndEta<Cfg> impAndEta{};
  auto impedanceMatrices = asymmetricImpedance<Cfg>();
  const auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta);

  constexpr real V1 = 0.37;
  constexpr real V2 = -0.91;
  const real magnitude = std::sqrt(V1 * V1 + V2 * V2);
  const real n1 = V1 / magnitude;
  const real n2 = V2 / magnitude;

  SUBCASE("matmulEta applies eta, not its transpose") {
    const auto [w1, w2] = common::matmulEta<Cfg>(impAndEta, impedanceMatrices, V1, V2);

    CHECK(w1 == doctest::Approx(eta(1, 1) * V1 + eta(1, 2) * V2).epsilon(1e-5));
    CHECK(w2 == doctest::Approx(eta(2, 1) * V1 + eta(2, 2) * V2).epsilon(1e-5));
  }

  SUBCASE("the normal coupling reads the fault-normal row") {
    const auto wn = common::matmulEtaNormal<Cfg>(impAndEta, impedanceMatrices, V1, V2);

    CHECK(wn == doctest::Approx(eta(0, 1) * V1 + eta(0, 2) * V2).epsilon(1e-5));
  }

  SUBCASE("projectEta is the quadratic form of the shear block") {
    const real etaProj = common::projectEta<Cfg>(impAndEta, impedanceMatrices, V1, V2, magnitude);
    const real invEtaProj =
        common::projectInvEta<Cfg>(impAndEta, impedanceMatrices, V1, V2, magnitude);

    const real expected =
        eta(1, 1) * n1 * n1 + (eta(1, 2) + eta(2, 1)) * n1 * n2 + eta(2, 2) * n2 * n2;
    CHECK(etaProj == doctest::Approx(expected).epsilon(1e-5));
    CHECK(invEtaProj == doctest::Approx(1.0 / expected).epsilon(1e-5));
  }
}

TEST_CASE_TEMPLATE_APPLY(AnisotropicImpedanceProjections,
                         ConfigsOfMaterial<model::MaterialType::Anisotropic>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_ANISOTROPICSLIPRATE_T_H_
