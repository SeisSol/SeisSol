// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_COUPLEDTIMESOLVE_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_COUPLEDTIMESOLVE_T_H_

#include <doctest.h>

#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/AgingLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/SevereVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/SlipLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/ThermalPressurization.h"
#include "TestConfigs.h"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace coupledtest {

using namespace seissol::dr;
using namespace seissol::dr::friction_law;

/// one face whose points all carry the same parameters of rate and state
template <typename Cfg>
struct Face {
  using real = Real<Cfg>;
  static constexpr auto Points = misc::NumPaddedPoints<Cfg>;
  real a[1][Points]{};
  real b[1][Points]{};
  real f0[1][Points]{};
  real muW[1][Points]{};
  real srW[1][Points]{};
  real sl0[1][Points]{};
  FrictionLawData<Cfg> data{};
  FrictionLawContext<Cfg, seissol::dr::friction_law::common::RangeType::CPU> ctx{};

  Face(double aValue, double bValue, double f0Value, double sl0Value, double sr0) {
    for (std::uint32_t i = 0; i < Points; ++i) {
      a[0][i] = static_cast<real>(aValue);
      b[0][i] = static_cast<real>(bValue);
      f0[0][i] = static_cast<real>(f0Value);
      muW[0][i] = static_cast<real>(0.2);
      srW[0][i] = static_cast<real>(0.1);
      sl0[0][i] = static_cast<real>(sl0Value);
    }
    data.a = a;
    data.b = b;
    data.f0 = f0;
    data.muW = muW;
    data.srW = srW;
    data.sl0 = sl0;
    data.drParameters.rsSr0 = static_cast<real>(sr0);
    ctx.data = &data;
    ctx.ltsFace = 0;
  }
  Face(const Face&) = delete;
  Face& operator=(const Face&) = delete;
  Face(Face&&) = delete;
  Face& operator=(Face&&) = delete;
  ~Face() = default;
};

inline double relative(double value, double target, double floor) {
  return std::abs(value - target) / std::max(std::abs(target), floor);
}

/**
 * The coupled interface of the law `LawT` at a point against the law itself: the state of a time
 * point and its friction coefficient as stateVariableAt and updateMuFolded form them, V dPsi / dV
 * and V dmu / dV (at the state) as the dual numbers give them, dPsi / dPsi_before and dmu / dPsi
 * against central differences of the interface itself.
 */
template <typename Cfg, typename LawT>
void checkLaw(Face<Cfg>& face,
              const std::vector<double>& slipRates,
              const std::vector<double>& states,
              const std::vector<double>& timeIncrements) {
  using real = Real<Cfg>;
  constexpr bool Single = std::is_same_v<real, float>;
  // the law and the interface form the same expressions; contraction into FMAs may differ
  const double valueTolerance = Single ? 4e-6 : 1e-13;
  const double slopeTolerance = Single ? 2e-3 : 1e-7;
  const double differenceTolerance = Single ? 5e-2 : 1e-5;
  const auto parameters = LawT::coupledParameters(face.data, 0, 0);
  const auto lawParameters = LawT::loadParameters(face.ctx);
  for (const double slipRateValue : slipRates) {
    for (const double stateValue : states) {
      for (const double timeIncrementValue : timeIncrements) {
        const auto v = static_cast<real>(slipRateValue);
        const auto reference = static_cast<real>(stateValue);
        const auto dt = static_cast<real>(timeIncrementValue);
        CAPTURE(slipRateValue);
        CAPTURE(stateValue);
        CAPTURE(timeIncrementValue);

        const auto step = LawT::coupledStateStep(parameters, v, dt);
        const real state = LawT::coupledState(step, reference);
        const auto lawState = LawT::stateVariableAt(
            lawParameters, 0, reference, dt, static_cast<LawT::StateScalar>(v));
        REQUIRE(std::isfinite(static_cast<double>(state)));
        CHECK(relative(state, static_cast<double>(static_cast<real>(lawState)), 1e-30) <=
              valueTolerance);

        real slope{};
        real decay{};
        LawT::coupledStateDerivatives(step, reference, state, slope, decay);
        // the aging law in double: the dual numbers differentiate its relaxation weight
        // (1 - e^{-z}) / z by the quotient rule, whose numerator cancels to -z^2 / 2; in single
        // precision that costs the reference itself up to a tenth of dw / dz
        using ReferenceScalar = std::conditional_t<std::is_same_v<LawT, AgingLaw<Cfg, NoTP<Cfg>>>,
                                                   double,
                                                   typename LawT::StateScalar>;
        const auto dualState =
            LawT::stateVariableAt(lawParameters,
                                  0,
                                  reference,
                                  dt,
                                  Dual<ReferenceScalar>(static_cast<ReferenceScalar>(v), 1));
        const double lawSlope = static_cast<double>(dualState.derivative) * slipRateValue;
        CHECK(relative(slope, lawSlope, std::abs(static_cast<double>(state)) * 1e-6 + 1e-30) <=
              slopeTolerance);

        // dPsi / dPsi_before, against a central difference in the relative change h
        const double h = Single ? 1e-2 : 1e-5;
        const double up = LawT::coupledState(step, static_cast<real>(stateValue * (1 + h)));
        const double down = LawT::coupledState(step, static_cast<real>(stateValue * (1 - h)));
        const double differenceDecay = (up - down) / (2 * h * stateValue);
        CHECK(relative(decay, differenceDecay, 1e-6) <= differenceTolerance);

        // the friction coefficient at that state
        real mu{};
        real muSlope{};
        real stateSlope{};
        LawT::coupledFriction(parameters, v, state, mu, muSlope, stateSlope);
        REQUIRE(std::isfinite(static_cast<double>(mu)));
        const auto lawMu = LawT::updateMuFolded(lawParameters, 0, Dual<real>(v, 1), reference, dt);
        CHECK(relative(mu, lawMu.value, 1e-6) <= valueTolerance * 10);

        // V dmu / dV at the state: updateMu with the coefficients of that state
        for (auto& buffered : face.ctx.stateVariableBuffer) {
          buffered = state;
        }
        const auto details = LawT::getMuDetails(face.ctx, lawParameters);
        const auto dualMu = LawT::updateMu(lawParameters, 0, Dual<real>(v, 1), details);
        CHECK(relative(muSlope,
                       static_cast<double>(dualMu.derivative) * slipRateValue,
                       std::abs(static_cast<double>(mu)) * 1e-6 + 1e-12) <= slopeTolerance);

        // dmu / dPsi against a central difference of the interface
        const double hs = Single ? 1e-2 : 1e-6;
        real muUp{};
        real muDown{};
        real unused1{};
        real unused2{};
        LawT::coupledFriction(
            parameters, v, static_cast<real>(state * (1 + hs)), muUp, unused1, unused2);
        LawT::coupledFriction(
            parameters, v, static_cast<real>(state * (1 - hs)), muDown, unused1, unused2);
        const double differenceStateSlope =
            (static_cast<double>(muUp) - static_cast<double>(muDown)) / (2 * hs * state);
        CHECK(relative(stateSlope, differenceStateSlope, 1e-3 / std::abs(state) + 1e-12) <=
              differenceTolerance);
      }
    }
  }
}

} // namespace coupledtest

TEST_CASE_TEMPLATE_DEFINE("DR coupled time solve: the interface of the laws of rate and state" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CoupledTimeSolveInterface) {
  using namespace coupledtest;

  static_assert(AgingLaw<Cfg, NoTP<Cfg>>::SupportsCoupledTimeSolve);
  static_assert(SlipLaw<Cfg, NoTP<Cfg>>::SupportsCoupledTimeSolve);
  static_assert(FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>::SupportsCoupledTimeSolve);
  static_assert(SevereVelocityWeakeningLaw<Cfg, NoTP<Cfg>>::SupportsCoupledTimeSolve);
  static_assert(
      !FastVelocityWeakeningLaw<Cfg, ThermalPressurization<Cfg>>::SupportsCoupledTimeSolve);

  const std::vector<double> slipRates{1e-14, 1e-9, 1e-4, 0.05, 1.0, 4.0};
  const std::vector<double> timeIncrements{1e-4, 2e-3};

  SUBCASE("fast velocity weakening") {
    Face<Cfg> face(0.01, 0.014, 0.6, 0.4, 1e-6);
    checkLaw<Cfg, FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>(
        face, slipRates, {0.3, 0.55, 0.8}, timeIncrements);
  }
  SUBCASE("aging") {
    Face<Cfg> face(0.008, 0.012, 0.6, 0.02, 1e-6);
    checkLaw<Cfg, AgingLaw<Cfg, NoTP<Cfg>>>(face, slipRates, {1e-3, 1.0, 1e6}, timeIncrements);
  }
  SUBCASE("slip") {
    Face<Cfg> face(0.008, 0.012, 0.6, 0.02, 1e-6);
    checkLaw<Cfg, SlipLaw<Cfg, NoTP<Cfg>>>(face, slipRates, {1e-3, 1.0, 1e6}, timeIncrements);
  }
  SUBCASE("severe velocity weakening") {
    Face<Cfg> face(0.008, 0.012, 0.6, 0.02, 1e-6);
    checkLaw<Cfg, SevereVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>(
        face, slipRates, {1e-6, 1e-3, 0.5}, timeIncrements);
  }
}

TEST_CASE_TEMPLATE_APPLY(CoupledTimeSolveInterface, DynamicRuptureConfigs);

// The low-velocity friction of a fault that strengthens with the slip rate falls to zero at the
// lowest slip rates, and there the state variable of the steady state has no bound: the state of a
// fault at rest does not move all the same. In double precision, the steady-state friction is
// already zero where its slope is not yet (1 + (V / V_w)^8 rounds to one).
TEST_CASE_TEMPLATE_DEFINE("DR coupled time solve: a fault that strengthens with the slip rate" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CoupledTimeSolveStrengthening) {
  using namespace coupledtest;
  using real = Real<Cfg>;
  using LawT = FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>;

  const auto keepsItsState = [](double a, double slipRate) {
    CAPTURE(a);
    CAPTURE(slipRate);
    const Face<Cfg> face(a, 0.01, 0.55, 0.25, 1e-6);
    const auto parameters = LawT::coupledParameters(face.data, 0, 0);
    const auto step =
        LawT::coupledStateStep(parameters, static_cast<real>(slipRate), static_cast<real>(1e-3));
    CHECK(std::isfinite(step.steadyState));
    CHECK(relative(step.steadyStateSlope, -a, 1) <= 1e-6);

    constexpr auto State = static_cast<real>(0.4);
    const real state = LawT::coupledState(step, State);
    CHECK(relative(state, State, 1) <= 1e-15);
    real slope{};
    real decay{};
    LawT::coupledStateDerivatives(step, State, state, slope, decay);
    CHECK(std::abs(slope) <= static_cast<real>(1e-14));
    CHECK(relative(decay, 1, 1) <= 1e-15);
  };
  keepsItsState(0.02, static_cast<double>(rs::almostZero<real>()));
  keepsItsState(0.04, static_cast<double>(rs::almostZero<real>()));
  keepsItsState(0.04, 1e-15);
}

TEST_CASE_TEMPLATE_APPLY(CoupledTimeSolveStrengthening, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_COUPLEDTIMESOLVE_T_H_
