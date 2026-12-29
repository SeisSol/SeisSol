// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_ANISOTROPICSLIPRATE_T_H_
#define SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_ANISOTROPICSLIPRATE_T_H_

// common::solveSlipRate projects the impedance only where it couples the fault-normal and the
// tangential directions (dr::CoupledImpedance): on a fault in an anisotropic solid, on one that
// computes as one of a porous medium, which may have such a solid on its other side
// (dr::FullFaultImpedance: the matrices belong to the face), and on one in a damaged solid, whose
// impedance belongs to the point and the time step. For every other configuration, each projection
// collapses to the scalar impedance and there is nothing to check here. The tests run for the
// configurations of the build with such a coupling.

#include <doctest.h>

#include "Core/Common/Executor.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <type_traits>

namespace seissol::unit_test {

namespace anisotropicsliprate {

using seissol::dr::FaultStresses;
using seissol::dr::ImpedanceMatrices;
using seissol::dr::ImpedancePoints;
using seissol::dr::ImpedancesAndEta;

template <typename Cfg>
struct HasFullFaultImpedance : std::bool_constant<seissol::dr::FullFaultImpedance<Cfg>> {};

/// The point the checks below read the impedance at. A fault that carries one impedance per point
/// has to be read at the point that is asked for, so this is deliberately not the first one.
template <typename Cfg>
constexpr std::size_t Point = ImpedancePoints<Cfg> / 2;

/// eta = (Y+ + Y-)^-1 of a homogeneous fault in a VTI tilted out of the fault plane, rounded.
/// Symmetric positive definite, with both a shear/shear and a normal/shear coupling. A porous side
/// adds the pore pressure: it rises by 0.4 of what the normal stress loses, which is what the slip
/// takes off it as well.
template <typename Cfg>
ImpedanceMatrices<Cfg> testImpedance() {
  ImpedanceMatrices<Cfg> impedanceMatrices;
  for (std::size_t point = 0; point < ImpedancePoints<Cfg>; ++point) {
    auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(point));
    eta(0, 0) = 3.818e6;
    eta(1, 1) = 2.106e6;
    eta(2, 2) = 2.337e6;
    eta(0, 1) = eta(1, 0) = 2.11e5;
    eta(0, 2) = eta(2, 0) = 1.9e4;
    eta(1, 2) = eta(2, 1) = -2.1e4;
    if constexpr (seissol::dr::PorousFault<Cfg>) {
      for (std::size_t direction = 0; direction < 3; ++direction) {
        eta(3, direction) = static_cast<Real<Cfg>>(-0.4) * eta(0, direction);
        eta(direction, 3) = -eta(3, direction);
      }
      eta(3, 3) = 1.3e6;
    }
  }
  return impedanceMatrices;
}

/// eta with a deliberately asymmetric shear block. Physical impedances are self-adjoint, which
/// makes eta and its transpose interchangeable -- this one tells them apart.
template <typename Cfg>
ImpedanceMatrices<Cfg> asymmetricImpedance() {
  ImpedanceMatrices<Cfg> impedanceMatrices;
  for (std::size_t point = 0; point < ImpedancePoints<Cfg>; ++point) {
    auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(point));
    eta(0, 0) = 3.8e6;
    eta(0, 1) = 1.1e5;
    eta(0, 2) = 2.2e5;
    eta(1, 0) = 3.3e5;
    eta(1, 1) = 2.1e6;
    eta(1, 2) = 4.4e5;
    eta(2, 0) = 5.5e5;
    eta(2, 1) = 6.6e5;
    eta(2, 2) = 2.3e6;
    if constexpr (seissol::dr::PorousFault<Cfg>) {
      eta(0, 3) = 7.7e5;
      eta(1, 3) = 8.8e5;
      eta(2, 3) = 9.9e5;
      eta(3, 0) = -1.2e6;
      eta(3, 1) = -1.3e5;
      eta(3, 2) = -2.4e5;
      eta(3, 3) = 1.5e6;
    }
  }
  return impedanceMatrices;
}

template <typename Cfg>
ImpedanceMatrices<Cfg> isotropicImpedance(Real<Cfg> etaS) {
  ImpedanceMatrices<Cfg> impedanceMatrices;
  for (std::size_t point = 0; point < ImpedancePoints<Cfg>; ++point) {
    auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(point));
    eta(0, 0) = 3.818e6;
    eta(1, 1) = etaS;
    eta(2, 2) = etaS;
    if constexpr (seissol::dr::PorousFault<Cfg>) {
      eta(0, 3) = 1.5e6;
      eta(3, 0) = -1.5e6;
      eta(3, 3) = 1.3e6;
    }
  }
  return impedanceMatrices;
}

/// What the slip rate (v1, v2) takes off the normal stress that the friction acts on: in a porous
/// medium the effective one, the total one plus the pore pressure.
template <typename Cfg>
Real<Cfg> normalCoupling(ImpedanceMatrices<Cfg>& impedanceMatrices, Real<Cfg> v1, Real<Cfg> v2) {
  const auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(Point<Cfg>));
  const Real<Cfg> total = eta(0, 1) * v1 + eta(0, 2) * v2;
  if constexpr (seissol::dr::PorousFault<Cfg>) {
    return total + (eta(3, 1) * v1 + eta(3, 2) * v2);
  } else {
    return total;
  }
}

/// The same of the slip of `solution`.
template <typename Cfg>
Real<Cfg>
    normalTractionOf(ImpedanceMatrices<Cfg> impedanceMatrices,
                     const seissol::dr::friction_law::common::SlipRateSolution<Cfg>& solution) {
  return normalCoupling<Cfg>(impedanceMatrices,
                             solution.slipRate * solution.direction1,
                             solution.slipRate * solution.direction2);
}

/// Residual of tau0 = (S I + V eta_ss) n with S = strength + slope * V * c, c the normal coupling
/// along n, relative to the trial traction. Zero for the exact solution, whatever route produced
/// it.
template <typename Cfg>
Real<Cfg> slipRateResidual(ImpedanceMatrices<Cfg> impedanceMatrices,
                           const seissol::dr::friction_law::common::SlipRateSolution<Cfg>& solution,
                           Real<Cfg> traction1,
                           Real<Cfg> traction2,
                           Real<Cfg> strength,
                           Real<Cfg> strengthSlope) {
  using real = Real<Cfg>;
  const auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(Point<Cfg>));
  const real slip1 = solution.slipRate * solution.direction1;
  const real slip2 = solution.slipRate * solution.direction2;

  const real localStrength =
      strength + strengthSlope * normalCoupling<Cfg>(impedanceMatrices, slip1, slip2);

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
TEST_CASE_TEMPLATE_DEFINE("Coupled slip rate solve" * doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CoupledSlipRateSolve) {
  using namespace anisotropicsliprate;
  using real = Real<Cfg>;

  using seissol::dr::friction_law::common::SlipRateSolution;
  using seissol::dr::friction_law::common::solveSlipRate;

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
                           FaultStresses<Cfg, Executor::Host>{},
                           Point<Cfg>,
                           traction1,
                           traction2,
                           magnitude,
                           Strength,
                           Slope,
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

  SUBCASE("the normal coupling is what closes the equations") {
    // dropping the strength slope is the state this solve replaces; it has to miss the residual
    // bar by a wide margin, otherwise the check above would pass for the wrong reason
    const auto impedanceMatrices = testImpedance<Cfg>();
    const real traction1 = Strength * 1.5 * std::cos(0.7);
    const real traction2 = Strength * 1.5 * std::sin(0.7);

    SlipRateSolution<Cfg> uncoupled{};
    solveSlipRate<Cfg>(impAndEta,
                       impedanceMatrices,
                       FaultStresses<Cfg, Executor::Host>{},
                       Point<Cfg>,
                       traction1,
                       traction2,
                       Strength * 1.5,
                       Strength,
                       0.0,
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
                       FaultStresses<Cfg, Executor::Host>{},
                       Point<Cfg>,
                       traction1,
                       traction2,
                       magnitude,
                       Strength,
                       Slope,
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
                       FaultStresses<Cfg, Executor::Host>{},
                       Point<Cfg>,
                       magnitude * std::cos(0.7),
                       magnitude * std::sin(0.7),
                       magnitude,
                       Strength,
                       Slope,
                       solution);

    CHECK(solution.slipRate == static_cast<real>(0.0));
  }

  SUBCASE("vanishing trial traction") {
    const auto impedanceMatrices = testImpedance<Cfg>();

    SlipRateSolution<Cfg> solution{};
    solveSlipRate<Cfg>(impAndEta,
                       impedanceMatrices,
                       FaultStresses<Cfg, Executor::Host>{},
                       Point<Cfg>,
                       0.0,
                       0.0,
                       0.0,
                       Strength,
                       Slope,
                       solution);

    CHECK(solution.slipRate == static_cast<real>(0.0));
    CHECK(std::isfinite(solution.direction1));
    CHECK(std::isfinite(solution.direction2));
  }

  SUBCASE("trial traction next to zero on a fault without strength") {
    // what a wave brings to a fault that nothing has loaded yet, down to the subnormal numbers
    const auto impedanceMatrices = testImpedance<Cfg>();
    constexpr real Smallest = std::numeric_limits<real>::min();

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
                           FaultStresses<Cfg, Executor::Host>{},
                           Point<Cfg>,
                           magnitude * std::cos(angle),
                           magnitude * std::sin(angle),
                           magnitude,
                           0.0,
                           Slope,
                           solution);

        CHECK(std::isfinite(solution.slipRate));
        CHECK(solution.slipRate >= 0);
        CHECK(std::isfinite(solution.direction1));
        CHECK(std::isfinite(solution.direction2));
        CHECK(std::isfinite(solution.projectedTraction));
      }
    }
  }
}

TEST_CASE_TEMPLATE_APPLY(CoupledSlipRateSolve,
                         ConfigsWhere<anisotropicsliprate::HasFullFaultImpedance>);

// ---------------------------------------------------------------------------
// The projections of eta the friction laws use. They index a flat, column-major array, so the
// checks below state which index is the row and which the column.
// ---------------------------------------------------------------------------
TEST_CASE_TEMPLATE_DEFINE("Coupled impedance projections" * doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CoupledImpedanceProjections) {
  using namespace anisotropicsliprate;
  using real = Real<Cfg>;

  namespace common = seissol::dr::friction_law::common;

  const ImpedancesAndEta<Cfg> impAndEta{};
  auto impedanceMatrices = asymmetricImpedance<Cfg>();
  const auto eta = init::eta<Cfg>::view::create(impedanceMatrices.eta.at(Point<Cfg>));

  constexpr real V1 = 0.37;
  constexpr real V2 = -0.91;
  const real magnitude = std::sqrt(V1 * V1 + V2 * V2);
  const real n1 = V1 / magnitude;
  const real n2 = V2 / magnitude;

  SUBCASE("matmulEta applies eta, not its transpose") {
    const auto [w1, w2] = common::matmulEta<Cfg>(
        impAndEta, impedanceMatrices, FaultStresses<Cfg, Executor::Host>{}, Point<Cfg>, V1, V2);

    CHECK(w1 == doctest::Approx(eta(1, 1) * V1 + eta(1, 2) * V2).epsilon(1e-5));
    CHECK(w2 == doctest::Approx(eta(2, 1) * V1 + eta(2, 2) * V2).epsilon(1e-5));
  }

  SUBCASE("the normal coupling reads the fault-normal row") {
    const auto wn = common::matmulEtaNormal<Cfg>(
        impAndEta, impedanceMatrices, FaultStresses<Cfg, Executor::Host>{}, Point<Cfg>, V1, V2);

    CHECK(wn == doctest::Approx(eta(0, 1) * V1 + eta(0, 2) * V2).epsilon(1e-5));

    if constexpr (seissol::dr::PorousFault<Cfg>) {
      const auto wp = common::matmulEtaPressure<Cfg>(impedanceMatrices, Point<Cfg>, V1, V2);

      CHECK(wp == doctest::Approx(eta(3, 1) * V1 + eta(3, 2) * V2).epsilon(1e-5));
    }
  }

  SUBCASE("the friction follows the normal stress it acts on") {
    const real etaNormal = common::projectEtaNormal<Cfg>(impAndEta,
                                                         impedanceMatrices,
                                                         FaultStresses<Cfg, Executor::Host>{},
                                                         Point<Cfg>,
                                                         V1,
                                                         V2,
                                                         magnitude);

    CHECK(etaNormal ==
          doctest::Approx(normalCoupling<Cfg>(impedanceMatrices, n1, n2)).epsilon(1e-5));
  }

  SUBCASE("projectEta is the quadratic form of the shear block") {
    const FaultStresses<Cfg, Executor::Host> noStresses{};
    const real etaProj = common::projectEta<Cfg>(
        impAndEta, impedanceMatrices, noStresses, Point<Cfg>, V1, V2, magnitude);
    const real invEtaProj = common::projectInvEta<Cfg>(
        impAndEta, impedanceMatrices, noStresses, Point<Cfg>, V1, V2, magnitude);

    const real expected =
        eta(1, 1) * n1 * n1 + (eta(1, 2) + eta(2, 1)) * n1 * n2 + eta(2, 2) * n2 * n2;
    CHECK(etaProj == doctest::Approx(expected).epsilon(1e-5));
    CHECK(invEtaProj == doctest::Approx(1.0 / expected).epsilon(1e-5));
  }

  SUBCASE("the slip direction solves with the shear block, not with its transpose") {
    // updateSlipDirection returns the unit n with (S I + V eta_ss) n along the trial traction
    constexpr real Strength = 1.5e6;
    constexpr real SlipRate = 0.8;
    const auto [d1, d2] = common::updateSlipDirection<Cfg>(impAndEta,
                                                           impedanceMatrices,
                                                           FaultStresses<Cfg, Executor::Host>{},
                                                           Point<Cfg>,
                                                           Strength,
                                                           SlipRate,
                                                           V1,
                                                           V2,
                                                           magnitude);
    const real r1 = (Strength + SlipRate * eta(1, 1)) * d1 + SlipRate * eta(1, 2) * d2;
    const real r2 = SlipRate * eta(2, 1) * d1 + (Strength + SlipRate * eta(2, 2)) * d2;
    const real length = std::sqrt(r1 * r1 + r2 * r2);
    CHECK(std::sqrt(d1 * d1 + d2 * d2) == doctest::Approx(1.0).epsilon(1e-5));
    CHECK(r1 / length == doctest::Approx(n1).epsilon(1e-5));
    CHECK(r2 / length == doctest::Approx(n2).epsilon(1e-5));
  }
}

TEST_CASE_TEMPLATE_APPLY(CoupledImpedanceProjections,
                         ConfigsWhere<anisotropicsliprate::HasFullFaultImpedance>);

// ---------------------------------------------------------------------------
// Where the impedance belongs to the point (a damaged material), the solve reads the eta the
// precomputation of the timestep keeps with the stresses at the point it is asked for: the face and
// every other point hold a far softer impedance, which a solve that reads them misses the
// equations with.
// ---------------------------------------------------------------------------
TEST_CASE_TEMPLATE_DEFINE("Slip rate solve with the impedance of a point" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          NodalSlipRateSolve) {
  using namespace anisotropicsliprate;
  using real = Real<Cfg>;

  using seissol::dr::friction_law::common::SlipRateSolution;
  using seissol::dr::friction_law::common::solveSlipRate;

  // not the first point, so that a solve which ignores the index cannot pass
  constexpr std::size_t Node = seissol::dr::misc::NumPaddedPoints<Cfg> / 2;

  const ImpedancesAndEta<Cfg> impAndEta{};
  const auto decoy = isotropicImpedance<Cfg>(1.0e3);
  const auto source = testImpedance<Cfg>();
  const auto stresses = std::make_unique<FaultStresses<Cfg, Executor::Host>>();
  for (std::size_t k = 0; k < 9; ++k) {
    for (std::size_t point = 0; point < seissol::dr::misc::NumPaddedPoints<Cfg>; ++point) {
      stresses->eta[k][point] = decoy.eta.at(0)[k];
    }
    stresses->eta[k][Node] = source.eta.at(0)[k];
  }

  constexpr real Strength = 30.0e6;
  constexpr real Slope = 0.6;
  constexpr real ResidualBar = 5e-4;
  for (const real angle : {0.0, 0.7, 2.4}) {
    const real magnitude = Strength * 1.3;
    const real traction1 = magnitude * std::cos(angle);
    const real traction2 = magnitude * std::sin(angle);

    SlipRateSolution<Cfg> solution{};
    solveSlipRate<Cfg>(impAndEta,
                       decoy,
                       *stresses,
                       Node,
                       traction1,
                       traction2,
                       magnitude,
                       Strength,
                       Slope,
                       solution);

    REQUIRE(solution.slipRate > 0);
    CHECK(slipRateResidual(source, solution, traction1, traction2, Strength, Slope) < ResidualBar);
  }
}

TEST_CASE_TEMPLATE_APPLY(NodalSlipRateSolve, ConfigsOfMaterial<model::MaterialType::Damage>);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_DYNAMICRUPTURE_FRICTIONLAWS_ANISOTROPICSLIPRATE_T_H_
