// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_COUPLEDTIMESOLVE_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_COUPLEDTIMESOLVE_T_H_

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/AgingLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/CoupledTimeSolve.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FastVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawDriver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/SevereVelocityWeakeningLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/SlipLaw.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/ThermalPressurization.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <random>
#include <string>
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
        const auto friction = LawT::coupledFriction(parameters, step, v, state);
        REQUIRE(std::isfinite(static_cast<double>(friction.mu)));
        const auto lawMu = LawT::updateMuFolded(lawParameters, 0, Dual<real>(v, 1), reference, dt);
        CHECK(relative(friction.mu, lawMu.value, 1e-6) <= valueTolerance * 10);
        // the terms bound the friction coefficient, but for its regularization
        CHECK(friction.terms * (1 + valueTolerance) >= std::min(friction.mu, friction.stateSlope));

        // V dmu / dV at the state: updateMu with the coefficients of that state
        for (auto& buffered : face.ctx.stateVariableBuffer) {
          buffered = state;
        }
        const auto details = LawT::getMuDetails(face.ctx, lawParameters);
        const auto dualMu = LawT::updateMu(lawParameters, 0, Dual<real>(v, 1), details);
        CHECK(relative(friction.slope,
                       static_cast<double>(dualMu.derivative) * slipRateValue,
                       std::abs(static_cast<double>(friction.mu)) * 1e-6 + 1e-12) <=
              slopeTolerance);

        // dmu / dPsi against a central difference of the interface
        const double hs = Single ? 1e-2 : 1e-6;
        const double muUp =
            LawT::coupledFriction(parameters, step, v, static_cast<real>(state * (1 + hs))).mu;
        const double muDown =
            LawT::coupledFriction(parameters, step, v, static_cast<real>(state * (1 - hs))).mu;
        const double differenceStateSlope = (muUp - muDown) / (2 * hs * state);
        CHECK(relative(friction.stateSlope, differenceStateSlope, 1e-3 / std::abs(state) + 1e-12) <=
              differenceTolerance);
      }
    }
  }
}

/**
 * A face of a law of rate and state in a step: what the solver reads of the fault and of the waves,
 * and what it writes. A copy of a face goes through a step of its own.
 */
template <typename Cfg>
struct FaultFace {
  using real = Real<Cfg>;
  static constexpr auto Points = misc::NumPaddedPoints<Cfg>;
  static constexpr auto TimePoints = misc::TimeSteps<Cfg>;
  /// a nucleation, and the initial state
  static constexpr std::uint32_t Sources = 2;
  using PerPoint = real[1][Points];

  alignas(Alignment) PerPoint a{};
  alignas(Alignment) PerPoint b{};
  alignas(Alignment) PerPoint f0{};
  alignas(Alignment) PerPoint muW{};
  alignas(Alignment) PerPoint srW{};
  alignas(Alignment) PerPoint sl0{};
  alignas(Alignment) real sourceStress[Sources][6][Points]{};
  alignas(Alignment) real sourcePressure[Sources][Points]{};
  alignas(Alignment) real sourceOnset[Sources][Points]{};
  alignas(Alignment) real sourceRiseTime[Sources][Points]{};
  alignas(Alignment) real waves[1][TimePoints][FaultLoadLayout<Cfg>::Load]{};
  alignas(Alignment) real wavesPlus[1][TimePoints][FaultLoadLayout<Cfg>::State]{};
  alignas(Alignment) real wavesMinus[1][TimePoints][FaultLoadLayout<Cfg>::State]{};
  ImpedancesAndEta<Cfg> impAndEta{};
  ImpedanceMatrices<Cfg> impedanceMatrices{};
  DRGodunovData<Cfg> godunovData{};

  alignas(Alignment) PerPoint stateVariable{};
  alignas(Alignment) PerPoint mu{};
  alignas(Alignment) PerPoint slipRateMagnitude{};
  alignas(Alignment) PerPoint slipRate1{};
  alignas(Alignment) PerPoint slipRate2{};
  alignas(Alignment) PerPoint accumulatedSlipMagnitude{};
  alignas(Alignment) PerPoint slip1{};
  alignas(Alignment) PerPoint slip2{};
  alignas(Alignment) PerPoint traction1{};
  alignas(Alignment) PerPoint traction2{};
  alignas(Alignment) PerPoint peakSlipRate{};
  alignas(Alignment) PerPoint ruptureTime{};
  alignas(Alignment) PerPoint dynStressTime{};
  bool ruptureTimePending[1][Points]{};
  bool dynStressTimePending[1][Points]{};
  bool convergenceInner[1][Points]{};
  bool convergenceOuter[1][Points]{};
  alignas(Alignment) real imposedTraction[1][FaultLoadLayout<Cfg>::Traction]{};
  alignas(Alignment) real imposedStatePlus[1][FaultLoadLayout<Cfg>::State]{};
  alignas(Alignment) real imposedStateMinus[1][FaultLoadLayout<Cfg>::State]{};
  DREnergyOutput<Cfg> energies{};

  FrictionLawParameters<real> parameters{};
  real deltaT[TimePoints]{};
  real timeWeights[TimePoints]{};
  real fullUpdateTime{};

  /// Points of an elastic fault on which a rupture arrives, or has passed, each of them another
  /// one: under a normal stress of some ten MPa, near the shear stress that its friction bears at
  /// the slip rate of the step before.
  template <typename LawT>
  void randomize(std::mt19937& rng, const std::array<double, 2>& states) {
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    const auto between = [&](double low, double high) { return low + (high - low) * unit(rng); };
    const auto decades = [&](double low, double high) {
      return std::pow(10.0, between(std::log10(low), std::log10(high)));
    };

    parameters.rsSr0 = static_cast<real>(1e-6);
    parameters.sourceCount = Sources;
    parameters.isFrictionEnergyRequired = true;
    parameters.isCheckAbortCriteraEnabled = true;
    parameters.terminatorSlipRateThreshold = static_cast<real>(0.05);
    fullUpdateTime = static_cast<real>(0.75);
    // the time points of a step lie symmetric in it, and the last interval reaches to its end
    constexpr double Step = 2e-3;
    const double first = Step * between(0.2, 0.8) / TimePoints;
    const double distance = TimePoints > 1 ? (Step - 2 * first) / (TimePoints - 1) : 0;
    double weights = 0;
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      deltaT[o] =
          static_cast<real>((o == 0 ? first : distance) + (o + 1 == TimePoints ? first : 0));
      timeWeights[o] = static_cast<real>(between(0.5, 1.5));
      weights += timeWeights[o];
    }
    for (auto& weight : timeWeights) {
      weight *= static_cast<real>(Step / weights);
    }

    const double zp = 2670.0 * between(4000.0, 8000.0);
    const double zs = zp / between(1.5, 2.0);
    const double zpNeig = zp * between(0.6, 1.6);
    const double zsNeig = zs * between(0.6, 1.6);
    const double etaP = zp * zpNeig / (zp + zpNeig);
    const double etaS = zs * zsNeig / (zs + zsNeig);
    impAndEta.zp.fill(zp);
    impAndEta.zs.fill(zs);
    impAndEta.zpNeig.fill(zpNeig);
    impAndEta.zsNeig.fill(zsNeig);
    impAndEta.invZp.fill(1 / zp);
    impAndEta.invZs.fill(1 / zs);
    impAndEta.invZpNeig.fill(1 / zpNeig);
    impAndEta.invZsNeig.fill(1 / zsNeig);
    impAndEta.etaP.fill(etaP);
    impAndEta.etaS.fill(etaS);
    impAndEta.invEtaS.fill(1 / etaS);
    godunovData.doubledSurfaceArea = 2e4;

    // the waves: some MPa, or m/s
    const auto wave = [&](auto& values, double scale) {
      for (auto& ofTime : values[0]) {
        for (auto& value : ofTime) {
          value = static_cast<real>(scale * between(-1.0, 1.0));
        }
      }
    };
    wave(waves, 1.0);
    wave(wavesPlus, 0.5);
    wave(wavesMinus, 0.5);
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      if constexpr (FaultHandsTraction<Cfg>) {
        const misc::PointColumnBlocks<init::faultLoad<Cfg>, real> blocks(waves[0][0]);
        for (const auto column : {friction_law::common::LoadColumns::StickNormal,
                                  friction_law::common::LoadColumns::StickTraction1,
                                  friction_law::common::LoadColumns::StickTraction2}) {
          for (std::uint32_t i = 0; i < Points; ++i) {
            blocks[o][column][i] *= static_cast<real>(5e6);
          }
        }
      } else {
        const misc::PointColumnBlocks<init::QInterpolated<Cfg>, real> plus(wavesPlus[0][0]);
        const misc::PointColumnBlocks<init::QInterpolated<Cfg>, real> minus(wavesMinus[0][0]);
        for (std::uint32_t q = 0; q < misc::NumQuantities<Cfg>; ++q) {
          if (!misc::isVelocity(q)) {
            for (std::uint32_t i = 0; i < Points; ++i) {
              plus[o][q][i] *= static_cast<real>(5e6);
              minus[o][q][i] *= static_cast<real>(5e6);
            }
          }
        }
      }
    }

    for (std::uint32_t i = 0; i < Points; ++i) {
      a[0][i] = static_cast<real>(between(0.008, 0.02));
      b[0][i] = static_cast<real>(between(0.01, 0.016));
      f0[0][i] = static_cast<real>(between(0.5, 0.7));
      muW[0][i] = static_cast<real>(between(0.1, 0.25));
      srW[0][i] = static_cast<real>(between(0.05, 0.5));
      sl0[0][i] = static_cast<real>(between(0.2, 0.5));
      stateVariable[0][i] = static_cast<real>(decades(states[0], states[1]));
      const double slipRate = decades(1e-14, 10.0);
      const double rake = between(0.0, 6.28);
      slipRateMagnitude[0][i] = static_cast<real>(slipRate);
      slipRate1[0][i] = static_cast<real>(slipRate * std::cos(rake));
      slipRate2[0][i] = static_cast<real>(slipRate * std::sin(rake));
    }
    const auto view = data();
    for (std::uint32_t i = 0; i < Points; ++i) {
      // the friction coefficient of the step before
      const auto law = LawT::coupledParameters(view, 0, i);
      const auto step = LawT::coupledStateStep(law, slipRateMagnitude[0][i], deltaT[0]);
      const auto friction =
          LawT::coupledFriction(law, step, slipRateMagnitude[0][i], stateVariable[0][i]);
      mu[0][i] = friction.mu;
      const double normal = -between(3e7, 1.2e8);
      const double shear =
          -normal * friction.mu + etaS * static_cast<double>(slipRateMagnitude[0][i]);
      const double angle = between(0.0, 6.28);
      sourceStress[1][0][i] = static_cast<real>(normal);
      sourceStress[1][3][i] = static_cast<real>(shear * std::cos(angle));
      sourceStress[1][5][i] = static_cast<real>(shear * std::sin(angle));
      sourcePressure[1][i] = static_cast<real>(between(0.0, 1e7));
      sourceStress[0][0][i] = static_cast<real>(between(-5e6, 5e6));
      sourceStress[0][3][i] = static_cast<real>(between(-5e6, 5e6));
      sourceStress[0][5][i] = static_cast<real>(between(-5e6, 5e6));
      // before, within and behind its rise
      sourceOnset[0][i] = static_cast<real>(between(0.0, 0.8));
      sourceRiseTime[0][i] = static_cast<real>(between(0.0, 0.5));
      // half of the points have ruptured before, half of those have weakened
      const bool ruptured = slipRateMagnitude[0][i] > static_cast<real>(0.001) || i % 2 == 0;
      ruptureTimePending[0][i] = !ruptured;
      ruptureTime[0][i] = static_cast<real>(ruptured ? between(0.1, 0.7) : 0.0);
      dynStressTimePending[0][i] = !ruptured || i % 4 == 0;
      dynStressTime[0][i] = dynStressTimePending[0][i] ? static_cast<real>(0) : ruptureTime[0][i];
      peakSlipRate[0][i] = static_cast<real>(decades(1e-14, 10.0));
      accumulatedSlipMagnitude[0][i] = static_cast<real>(between(0.0, 0.01));
      slip1[0][i] = static_cast<real>(between(-0.01, 0.01));
      slip2[0][i] = static_cast<real>(between(-0.01, 0.01));
      convergenceInner[0][i] = true;
      convergenceOuter[0][i] = true;
      energies.timeSinceSlipRateBelowThreshold[i] = static_cast<real>(between(0.0, 0.1));
    }
  }

  FrictionLawData<Cfg> data() {
    FrictionLawData<Cfg> view{};
    view.drParameters = parameters;
    view.impAndEta = &impAndEta;
    view.impedanceMatrices = &impedanceMatrices;
    view.godunovData = &godunovData;
    view.stressSourceInFaultCS = sourceStress;
    view.stressSourcePressure = sourcePressure;
    view.stressSourceOnset = sourceOnset;
    view.stressSourceRiseTime = sourceRiseTime;
    view.faultLoad = waves;
    view.qInterpolatedPlus = wavesPlus;
    view.qInterpolatedMinus = wavesMinus;
    view.a = a;
    view.b = b;
    view.f0 = f0;
    view.muW = muW;
    view.srW = srW;
    view.sl0 = sl0;
    view.stateVariable = stateVariable;
    view.mu = mu;
    view.slipRateMagnitude = slipRateMagnitude;
    view.slipRate1 = slipRate1;
    view.slipRate2 = slipRate2;
    view.accumulatedSlipMagnitude = accumulatedSlipMagnitude;
    view.slip1 = slip1;
    view.slip2 = slip2;
    view.traction1 = traction1;
    view.traction2 = traction2;
    view.peakSlipRate = peakSlipRate;
    view.ruptureTime = ruptureTime;
    view.ruptureTimePending = ruptureTimePending;
    view.dynStressTime = dynStressTime;
    view.dynStressTimePending = dynStressTimePending;
    view.convergenceInner = convergenceInner;
    view.convergenceOuter = convergenceOuter;
    view.imposedTraction = imposedTraction;
    view.imposedStatePlus = imposedStatePlus;
    view.imposedStateMinus = imposedStateMinus;
    view.energyData = &energies;
    return view;
  }

  /// A step of the face with the sequential solve, on the host, or with the coupled one.
  template <typename LawT, bool Coupled>
  void step() {
    const auto view = data();
    FrictionLawArgs<Cfg> args{};
    args.data = &view;
    args.spaceWeights = init::quadweights<Cfg>::Values;
    args.resampleMatrix = init::resample<Cfg>::Values;
    std::copy_n(timeWeights, TimePoints, args.timeWeights);
    std::copy_n(deltaT, TimePoints, args.deltaT);
    args.fullUpdateTime = fullUpdateTime;
    if constexpr (Coupled) {
      // the threads of the points, up to where they meet
      alignas(Alignment) std::array<real, Points> buffer{};
      for (std::uint32_t point = 0; point < Points; ++point) {
        FrictionLawContext<Cfg, seissol::dr::friction_law::common::RangeType::GPU> ctx{};
        ctx.data = &view;
        ctx.args = &args;
        ctx.fullUpdateTime = fullUpdateTime;
        ctx.pointIndex = point;
        coupled::FrictionLawDriver<Cfg, LawT>::evaluatePoint(ctx);
        buffer[point] = ctx.stateVariableBuffer[point];
      }
      alignas(Alignment) std::array<real, Points> resampled = buffer;
      if constexpr (LawT::ResamplesStateVariable) {
        resampleOnHost<Cfg>(args.resampleMatrix, buffer.data(), resampled);
      }
      for (std::uint32_t point = 0; point < Points; ++point) {
        stateVariable[0][point] =
            (LawT::BuffersStateChange ? stateVariable[0][point] : 0) + resampled[point];
      }
    } else {
      FrictionLawContext<Cfg, seissol::dr::friction_law::common::RangeType::CPU> ctx{};
      ctx.data = &view;
      ctx.args = &args;
      ctx.fullUpdateTime = fullUpdateTime;
      friction_law::FrictionLawDriver<Cfg, LawT>::evaluate(ctx);
    }
  }
};

/**
 * A step of a face with the coupled solve against one with the sequential solve: the same slip
 * rates up to the tolerance of both, and all that the step writes.
 */
template <typename Cfg, typename LawT>
void checkStep(std::mt19937& rng, const std::array<double, 2>& states, bool acrossVelocities) {
  using real = Real<Cfg>;
  using Face = FaultFace<Cfg>;
  constexpr double Rounding = std::is_same_v<real, float> ? 1e-5 : 1e-9;
  const auto initial = std::make_unique<Face>();
  initial->template randomize<LawT>(rng, states);
  initial->parameters.energiesFromAcrossFaultVelocities = acrossVelocities;
  const auto sequential = std::make_unique<Face>(*initial);
  const auto coupledFace = std::make_unique<Face>(*initial);
  sequential->template step<LawT, false>();
  coupledFace->template step<LawT, true>();

  const double stepLength =
      std::accumulate(std::begin(initial->deltaT), std::end(initial->deltaT), 0.0);
  for (std::uint32_t i = 0; i < misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations; ++i) {
    CAPTURE(i);
    CAPTURE(initial->slipRateMagnitude[0][i]);
    CAPTURE(initial->stateVariable[0][i]);
    REQUIRE(sequential->convergenceInner[0][i]);
    REQUIRE(sequential->convergenceOuter[0][i]);
    CHECK(coupledFace->convergenceInner[0][i]);
    CHECK(coupledFace->convergenceOuter[0][i]);

    // What the two solves are free to differ by. The slip rate at which the friction bears the
    // shear stress carries the rounding errors of both, over what the friction and the radiation
    // damping change by with log V; and the iterations of a solve end at a tolerance.
    const double slipRate = sequential->slipRateMagnitude[0][i];
    const double state = std::abs(sequential->stateVariable[0][i]);
    const double etaS = initial->impAndEta.etaS(i);
    const double conditioning = [&] {
      const auto law = LawT::coupledParameters(initial->data(), 0, i);
      const auto step = LawT::coupledStateStep(law, slipRate, initial->deltaT[0]);
      const auto friction =
          LawT::coupledFriction(law, step, slipRate, sequential->stateVariable[0][i]);
      constexpr double LargestNormalStress = 1.5e8;
      const double damping = etaS * slipRate / LargestNormalStress;
      return (friction.mu + friction.terms + damping) / (friction.slope + damping);
    }();
    const double relativeError = Rounding * std::max(1.0, conditioning) +
                                 2 * static_cast<double>(initial->parameters.rsSlipRateTolerance);
    const double rateError = relativeError * slipRate;
    // the slip of the step, also that of its other time points
    const double slip = static_cast<double>(sequential->accumulatedSlipMagnitude[0][i]) -
                        static_cast<double>(initial->accumulatedSlipMagnitude[0][i]);
    const double slipError = relativeError * (slipRate * stepLength + std::abs(slip));
    const double tractionError = Rounding * 5e8 + etaS * rateError;
    // the slip over the shortest slip length moves the state variables of the laws in relative
    // terms, but for the one that is a slip itself
    const double stateError = Rounding * state + slipError * (1 + 10 * state / 0.2);

    const auto compare = [&](const std::string& name, const auto& ofFace, double error) {
      const double reference = ofFace(*sequential);
      const double value = ofFace(*coupledFace);
      CAPTURE(name);
      CAPTURE(reference);
      CAPTURE(value);
      CAPTURE(value - reference);
      CAPTURE(error);
      CHECK(std::abs(value - reference) <= error);
    };
    compare("slip rate", [&](Face& face) { return face.slipRateMagnitude[0][i]; }, rateError);
    compare("slip rate 1", [&](Face& face) { return face.slipRate1[0][i]; }, rateError);
    compare("slip rate 2", [&](Face& face) { return face.slipRate2[0][i]; }, rateError);
    compare(
        "peak slip rate",
        [&](Face& face) { return face.peakSlipRate[0][i]; },
        relativeError * sequential->peakSlipRate[0][i]);
    compare("mu", [&](Face& face) { return face.mu[0][i]; }, tractionError / 5e7);
    compare("state variable", [&](Face& face) { return face.stateVariable[0][i]; }, stateError);
    const double sumError = Rounding * 0.01 + slipError;
    compare("slip", [&](Face& face) { return face.accumulatedSlipMagnitude[0][i]; }, sumError);
    compare("slip 1", [&](Face& face) { return face.slip1[0][i]; }, sumError);
    compare("slip 2", [&](Face& face) { return face.slip2[0][i]; }, sumError);
    compare("traction 1", [&](Face& face) { return face.traction1[0][i]; }, tractionError);
    compare("traction 2", [&](Face& face) { return face.traction2[0][i]; }, tractionError);

    CHECK(sequential->ruptureTimePending[0][i] == coupledFace->ruptureTimePending[0][i]);
    CHECK(sequential->dynStressTimePending[0][i] == coupledFace->dynStressTimePending[0][i]);
    // both add the time in the step to the time of the simulation
    const double timeError = Rounding * initial->fullUpdateTime;
    compare("rupture time", [&](Face& face) { return face.ruptureTime[0][i]; }, timeError);
    compare("dynamic stress time", [&](Face& face) { return face.dynStressTime[0][i]; }, timeError);
    const auto timeAtRest = [&](Face& face) {
      const double time = face.energies.timeSinceSlipRateBelowThreshold[i];
      return std::isfinite(time) ? time : -1.0;
    };
    compare("time at rest", timeAtRest, timeError);
    compare(
        "slip of the energies",
        [&](Face& face) { return face.energies.accumulatedSlip[i]; },
        sumError);
    compare(
        "frictional energy",
        [&](Face& face) { return face.energies.frictionalEnergy[i]; },
        initial->godunovData.doubledSurfaceArea *
            (5e7 * sumError + tractionError * slipRate * stepLength));

    // the tractions, or the states at both sides, integrated over the step
    if constexpr (FaultHandsTraction<Cfg>) {
      for (std::uint32_t q = 0; q < 3; ++q) {
        const auto imposed = [&](Face& face) {
          return misc::PointColumns<init::imposedTraction<Cfg>, real>(
              face.imposedTraction[0])[q][i];
        };
        compare("imposed traction", imposed, tractionError * stepLength);
      }
    } else {
      // (behind these come the memory variables, where the solver of an attenuating medium counts
      // them among its quantities: no flux reads them, and the two solves leave other values there)
      constexpr std::size_t Quantities = model::MaterialOf<Cfg>::NumElasticQuantities;
      for (std::uint32_t q = 0; q < Quantities; ++q) {
        const double error =
            (misc::isVelocity(q) ? Rounding * 100 + rateError : 10 * tractionError) * stepLength;
        const auto imposedPlus = [&](Face& face) {
          return misc::PointColumns<init::QInterpolated<Cfg>, real>(face.imposedStatePlus[0])[q][i];
        };
        const auto imposedMinus = [&](Face& face) {
          return misc::PointColumns<init::QInterpolated<Cfg>, real>(
              face.imposedStateMinus[0])[q][i];
        };
        compare("imposed state, plus side", imposedPlus, error);
        compare("imposed state, minus side", imposedMinus, error);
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

TEST_CASE_TEMPLATE_DEFINE("DR coupled time solve: a step of a face as with the sequential solve" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CoupledTimeSolveStep) {
  using namespace coupledtest;
  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261230);
  const auto check = [&](auto law, const std::array<double, 2>& states) {
    using LawT = decltype(law)::type;
    if constexpr (coupled::Solvable<Cfg, LawT>) {
      for (std::uint32_t repetition = 0; repetition < 20; ++repetition) {
        CAPTURE(repetition);
        checkStep<Cfg, LawT>(rng, states, repetition % 2 == 0);
      }
    }
  };
  SUBCASE("fast velocity weakening") {
    check(std::type_identity<FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>(), {0.3, 0.8});
  }
  SUBCASE("aging") { check(std::type_identity<AgingLaw<Cfg, NoTP<Cfg>>>(), {1e-3, 1e6}); }
  SUBCASE("slip") { check(std::type_identity<SlipLaw<Cfg, NoTP<Cfg>>>(), {1e-3, 1e6}); }
  SUBCASE("severe velocity weakening") {
    check(std::type_identity<SevereVelocityWeakeningLaw<Cfg, NoTP<Cfg>>>(), {1e-3, 0.5});
  }
}

TEST_CASE_TEMPLATE_APPLY(CoupledTimeSolveStep, DynamicRuptureConfigs);

TEST_CASE_TEMPLATE_DEFINE("DR coupled time solve: points at the ends of the range of slip rates" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          CoupledTimeSolveEnds) {
  using namespace coupledtest;
  using real = Real<Cfg>;
  using LawT = FastVelocityWeakeningLaw<Cfg, NoTP<Cfg>>;
  constexpr auto TimePoints = misc::TimeSteps<Cfg>;
  const Face<Cfg> face(0.01, 0.014, 0.6, 0.4, 1e-6);
  const auto parameters = LawT::coupledParameters(face.data, 0, 0);
  const real tolerance = 4 * std::numeric_limits<real>::epsilon();
  coupled::PointProblem<real, TimePoints> problem{};
  problem.invEta = static_cast<real>(1 / 4.6e6);
  real deltaT[TimePoints]{};
  for (std::uint32_t o = 0; o < TimePoints; ++o) {
    deltaT[o] = static_cast<real>(1e-3);
    problem.tau[o] = static_cast<real>(3e7 + 1e6 * o);
  }

  SUBCASE("without strength, the fault slips freely") {
    // the friction is not to be iterated for at all
    const auto solution = coupled::solve<LawT>(parameters,
                                               problem,
                                               deltaT,
                                               static_cast<real>(0.5),
                                               static_cast<real>(1e-12),
                                               tolerance,
                                               1);
    CHECK(solution.converged);
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      CHECK(solution.slipRate[o] == problem.tau[o] * problem.invEta);
    }
  }
  SUBCASE("without shear traction, it does not slip") {
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      problem.tau[o] = 0;
      problem.absSigma[o] = static_cast<real>(5e7);
    }
    const auto solution = coupled::solve<LawT>(
        parameters, problem, deltaT, static_cast<real>(0.5), static_cast<real>(1), tolerance, 60);
    CHECK(solution.converged);
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      CHECK(solution.slipRate[o] <= static_cast<real>(1e-30));
      CHECK(solution.slipRate[o] > 0);
    }
  }
  SUBCASE("far beyond the slip rate of the weakening, the friction stays finite") {
    // (V / V_w)^8 leaves the range of the numbers
    const auto v = static_cast<real>(
        0.1 * std::pow(10.0, std::numeric_limits<real>::max_exponent10 / 8.0 + 1));
    const auto step = LawT::coupledStateStep(parameters, v, deltaT[0]);
    CHECK(std::isfinite(step.steadyState));
    // -a, as the steady-state friction stays at mu_w
    CHECK(relative(step.steadyStateSlope, -0.01, 1e-3) <= 0.01);
  }
  // solves the problem, and checks that its residual changes its sign next to the solution
  const auto check = [&](const auto& law, double state, double start) {
    const auto state0 = static_cast<real>(state);
    const auto solution = coupled::solve<LawT>(
        law, problem, deltaT, state0, static_cast<real>(start), tolerance, 60 * TimePoints);
    REQUIRE(solution.converged);
    real change = 0;
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      CAPTURE(o);
      const auto residual = [&](double by, real* changeAt) {
        const auto v = static_cast<real>(solution.slipRate[o] * by);
        const auto step = LawT::coupledStateStep(law, v, deltaT[o]);
        const real after = change + LawT::coupledStateChange(step, state0 + change);
        if (changeAt != nullptr) {
          *changeAt = after;
        }
        const auto friction = LawT::coupledFriction(law, step, v, state0 + after);
        return problem.invEta * (problem.tau[o] - problem.absSigma[o] * friction.mu) - v;
      };
      const double by = std::is_same_v<real, float> ? 1e-3 : 1e-9;
      CHECK(residual(1 - by, nullptr) > 0);
      CHECK(residual(1 + by, nullptr) < 0);
      real next{};
      residual(1, &next);
      change = next;
    }
    CHECK(relative(solution.stateVariableBuffer, change, 1e-3) <=
          10 * static_cast<double>(tolerance));
  };
  SUBCASE("from rest to a fast slip rate, and back") {
    // the state variable of a fault at rest does not bear the load, that of a sliding one does
    const auto under = [&](double state, double start, double sigma) {
      for (std::uint32_t o = 0; o < TimePoints; ++o) {
        problem.absSigma[o] = static_cast<real>(sigma * (1 + 0.01 * o));
      }
      check(parameters, state, start);
    };
    under(0.2, 1e-16, 5e7);
    under(0.9, 5.0, 5e7);
    under(0.9, 1e-35, 3e7);
    under(0.4, 1e-8, 1e6);
  }

  // Faults that strengthen with the slip rate so much that the steady-state friction is zero at the
  // lowest slip rates, where the state variable of the steady state has no bound.
  constexpr double Sigma = 5e7;
  SUBCASE("a strengthening fault under a load that falls within the step") {
    // From the slip rate of the start, the step to the lower load ends below zero if it is linear
    // in the slip rate, as the radiation damping dominates the residual.
    const Face<Cfg> strengtheningFace(0.02, 0.01, 0.55, 0.25, 1e-6);
    constexpr double Start = 1.0;
    constexpr double State = 0.43;
    const double strength = Sigma * (State + 0.02 * std::log(Start / 1e-6));
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      const double residual = o % 2 == 0 ? 0.6 : -2.1;
      problem.absSigma[o] = static_cast<real>(Sigma);
      problem.tau[o] = static_cast<real>(strength + 4.6e6 * (Start + residual));
    }
    check(LawT::coupledParameters(strengtheningFace.data, 0, 0), State, Start);
  }
  SUBCASE("a strengthening fault at rest slips under a load") {
    // the steady-state friction at the start is zero, its slope not yet in double precision
    const Face<Cfg> strengtheningFace(0.04, 0.01, 0.55, 0.25, 1e-6);
    constexpr double State = 0.5;
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      const double slipRate = 1e-9 * (o + 1);
      problem.absSigma[o] = static_cast<real>(Sigma);
      problem.tau[o] = static_cast<real>(Sigma * (State + 0.04 * std::log(slipRate / 1e-6)));
    }
    check(LawT::coupledParameters(strengtheningFace.data, 0, 0), State, 1e-20);
  }
}

TEST_CASE_TEMPLATE_APPLY(CoupledTimeSolveEnds, DynamicRuptureConfigs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SOLVER_COUPLEDTIMESOLVE_T_H_
