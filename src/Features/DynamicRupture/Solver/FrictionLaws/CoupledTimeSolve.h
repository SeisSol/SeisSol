// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_COUPLEDTIMESOLVE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_COUPLEDTIMESOLVE_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/WaveCoupling.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

/**
 * The rate-and-state friction of a step solved for all of its time points at once, on the device
 * (DynamicRupture.rstimesolve = 'coupled').
 *
 * The sequential solve (RateAndState::updateFrictionAndSlip, which FrictionLawDriver calls for one
 * time point after the other) runs a bracketed Newton (rtsafe) per time point: one long chain of
 * instructions, each of which waits for the one before it. Here, a thread keeps the time points of
 * its point side by side in its registers, and one Newton iteration updates all of them. Most of
 * what an iteration computes, the elementary functions above all, does not depend on the other time
 * points, so that a processor always has instructions to issue; and the time points share their
 * iterations, two or three at most points.
 *
 * The discretization is the sequential one: the slip rate of a time point is held over the interval
 * before it (the box of RateAndState), and the state variable of a time point follows from the one
 * before it and its own slip rate. The time points couple through the state variable alone, so the
 * Jacobian is lower triangular, and the Newton step a forward substitution.
 *
 * The time points settle one after the other: one that meets the criterion of rtsafe is final once
 * all of those before it are. The first one that is not solves an equation of its own, as nothing
 * before it moves any more; from the moment on that a Newton step leaves its bracket, or after some
 * iterations, the solve keeps the bracket of this equation over the iterations, as rtsafe does. So
 * it converges where rtsafe does, to a root of the same discretization, and needs no fallback.
 * Where the residual of a time point has several roots, the root may differ from the one of the
 * sequential solve, as it may between two starts of rtsafe; both start from the slip rate of the
 * previous step.
 *
 * Covered: the laws of rate and state without thermal pressurization (aging, slip, fast and severe
 * velocity weakening), elastic and viscoelastic materials. Everything else takes the sequential
 * solve. A law takes part through its coupled interface (see
 * FastVelocityWeakeningLaw::coupledStateStep and the functions next to it).
 */
namespace seissol::dr::friction_law::coupled {

/// whether the coupled solve covers the friction law `LawT` in the configuration `Cfg`
template <typename Cfg, typename LawT>
constexpr bool Solvable = [] {
  if constexpr (requires { LawT::SupportsCoupledTimeSolve; }) {
    return LawT::SupportsCoupledTimeSolve &&
           (model::MaterialOf<Cfg>::Type == model::MaterialType::Elastic ||
            model::MaterialOf<Cfg>::Type == model::MaterialType::Viscoelastic);
  } else {
    return false;
  }
}();

/// what a point solves for in a step: at each time point, the magnitude of the shear traction if
/// the fault did not slip, with the initial stress, and that of the effective normal stress
template <typename RealT, std::uint32_t TimePoints>
struct PointProblem {
  RealT tau[TimePoints]{};
  RealT absSigma[TimePoints]{};
  /// 1 / eta_s
  RealT invEta{};
};

template <typename RealT, std::uint32_t TimePoints>
struct PointSolution {
  RealT slipRate[TimePoints]{};
  /// the friction coefficient
  RealT mu[TimePoints]{};
  /// the state variable at the end of the step; for a law with BuffersStateChange, its change over
  /// the step (as FrictionLawContext::stateVariableBuffer)
  RealT stateVariableBuffer{};
  /// whether all time points converged
  bool converged{};
};

/**
 * Solves the time points of a step at a point (see the top of the file) for the friction law
 * `LawT`, from the state variable `stateVariable0` at the start of the step and the slip rate
 * `slipRateStart` as the first guess of every time point; `deltaT` are the intervals of the time
 * points, `tolerance` is that of a relative step of the slip rate.
 */
template <typename LawT, typename ParametersT, typename RealT, std::uint32_t TimePoints>
SEISSOL_HOSTDEVICE inline PointSolution<RealT, TimePoints>
    solve(const ParametersT& parameters,
          const PointProblem<RealT, TimePoints>& problem,
          const RealT (&deltaT)[TimePoints],
          RealT stateVariable0,
          RealT slipRateStart,
          RealT tolerance,
          std::uint32_t maxIterations) {
  using std::exp;
  constexpr auto Zero = static_cast<RealT>(0);
  constexpr auto One = static_cast<RealT>(1);
  constexpr auto Two = static_cast<RealT>(2);
  constexpr auto LogClip = static_cast<RealT>(60);
  constexpr auto Eps = std::numeric_limits<RealT>::epsilon();
  // the lower end of the bracket in closed form, as rtsafe takes it
  constexpr auto Lowest = rs::almostZero<RealT>();
  // the iteration from which on the bracket is kept in any case
  constexpr std::uint32_t Careful = 8;
  static_assert(TimePoints < 32, "The time points take a bit each.");
  constexpr std::uint32_t All = (1U << TimePoints) - 1U;

  PointSolution<RealT, TimePoints> solution{};
  auto& v = solution.slipRate;

  // the upper end of the bracket in closed form: the slip rate without any strength
  const auto freeSlip = [&](std::uint32_t j) {
    return std::max(Lowest, problem.tau[j] * problem.invEta);
  };
#pragma unroll
  for (std::uint32_t j = 0; j < TimePoints; ++j) {
    v[j] = problem.absSigma[j] > Zero ? std::min(std::max(slipRateStart, Lowest), freeSlip(j))
                                      : freeSlip(j);
  }

  // the time points before this one are final
  std::uint32_t settled = 0;
  // the bracket of the time point `kept`, from the iterations up to now; an end that has not been
  // evaluated lies beyond all slip rates
  std::uint32_t kept = TimePoints;
  RealT keptLow = Zero;
  RealT keptHigh = std::numeric_limits<RealT>::max();

  for (std::uint32_t iteration = 0; iteration < maxIterations; ++iteration) {
    typename LawT::CoupledStateStep steps[TimePoints]{};
#pragma unroll
    for (std::uint32_t j = 0; j < TimePoints; ++j) {
      steps[j] = LawT::coupledStateStep(parameters, v[j], deltaT[j]);
    }

    // the state variable before each time point and at it, in the arithmetic of the sequential
    // solve
    RealT before[TimePoints]{};
    RealT state[TimePoints]{};
    {
      RealT running = stateVariable0;
      [[maybe_unused]] RealT change = Zero;
#pragma unroll
      for (std::uint32_t j = 0; j < TimePoints; ++j) {
        before[j] = running;
        if constexpr (LawT::BuffersStateChange) {
          change += LawT::coupledStateChange(steps[j], running);
          running = stateVariable0 + change;
        } else {
          running = LawT::coupledState(steps[j], running);
        }
        state[j] = running;
      }
      solution.stateVariableBuffer = LawT::BuffersStateChange ? change : running;
    }

    // the residual, as rtsafe forms it; a time point is done where the rounding errors of its terms
    // are all that is left of it
    rs::FrictionAtPoint<RealT> friction[TimePoints]{};
    RealT residual[TimePoints]{};
    std::uint32_t done = (1U << settled) - 1U;
#pragma unroll
    for (std::uint32_t j = 0; j < TimePoints; ++j) {
      friction[j] = LawT::coupledFriction(parameters, steps[j], v[j], state[j]);
      solution.mu[j] = friction[j].mu;
      residual[j] = problem.invEta * (problem.tau[j] - problem.absSigma[j] * friction[j].mu) - v[j];
      const RealT noise =
          Eps * problem.invEta *
          (static_cast<RealT>(8) * problem.tau[j] + Two * problem.absSigma[j] * friction[j].terms);
      done |= std::abs(residual[j]) <= noise ? 1U << j : 0U;
    }
    if (done == All) {
      settled = TimePoints;
      break;
    }

    // The coupled Newton step, in log V: a forward substitution, carried by the change of the state
    // variable. Next to it, the step of each time point at the current state before it.
    RealT slope[TimePoints]{};
    RealT coupledStep[TimePoints]{};
    RealT singleStep[TimePoints]{};
    {
      RealT stateChange = Zero;
#pragma unroll
      for (std::uint32_t j = 0; j < TimePoints; ++j) {
        RealT stateSlope{};
        RealT decay{};
        LawT::coupledStateDerivatives(steps[j], before[j], state[j], stateSlope, decay);
        const RealT ofStrength = problem.invEta * problem.absSigma[j];
        const RealT ofState = ofStrength * friction[j].stateSlope;
        // V times the derivative of the residual by V
        slope[j] = -(ofStrength * friction[j].slope + ofState * stateSlope) - v[j];
        const RealT inverse = j < settled ? Zero : One / slope[j];
        singleStep[j] = -residual[j] * inverse;
        coupledStep[j] = singleStep[j] + ofState * decay * inverse * stateChange;
        stateChange = decay * stateChange + stateSlope * coupledStep[j];
        done |= std::abs(coupledStep[j]) < tolerance ? 1U << j : 0U;
      }
    }
    if (done == All) {
      settled = TimePoints;
      break;
    }

    // Where the strength dominates the residual, it is nearly linear in log V, and in V where the
    // radiation damping does; but a step in V that ends at zero or below tells no slip rate.
    const auto moved = [&](std::uint32_t j, RealT step) {
      const RealT x = slope[j] < -Two * v[j] || step <= -One
                          ? v[j] * exp(std::min(std::max(step, -LogClip), LogClip))
                          : v[j] * (One + step);
      return std::min(std::max(x, Lowest), freeSlip(j));
    };
    RealT next[TimePoints]{};
    std::uint32_t outside = 0;
#pragma unroll
    for (std::uint32_t j = 0; j < TimePoints; ++j) {
      next[j] = moved(j, coupledStep[j]);
      // the residual falls with the slip rate, so its sign tells on which side the root lies
      const bool inside = residual[j] > Zero ? next[j] > v[j] : next[j] < v[j];
      outside |= inside ? 0U : 1U << j;
    }

    if ((outside & ~done) != 0U || iteration >= Careful) {
      // each step in its bracket: the coupled one, else the one of the time point on its own, else
      // a geometric bisection
      RealT low[TimePoints]{};
      RealT high[TimePoints]{};
#pragma unroll
      for (std::uint32_t j = 0; j < TimePoints; ++j) {
        const bool above = residual[j] > Zero;
        low[j] = above ? v[j] : Zero;
        high[j] = above ? std::numeric_limits<RealT>::max() : v[j];
        if (j == kept) {
          low[j] = std::max(low[j], keptLow);
          high[j] = std::min(high[j], keptHigh);
        }
        const auto inside = [&](RealT x) { return x > low[j] && x < high[j]; };
        if (((done >> j) & 1U) == 0U && !inside(next[j])) {
          next[j] = moved(j, singleStep[j]);
          if (!inside(next[j])) {
            next[j] =
                std::sqrt(std::max(low[j], Lowest)) * std::sqrt(std::min(high[j], freeSlip(j)));
          }
          done |= std::abs(next[j] - v[j]) <= tolerance * v[j] ? 1U << j : 0U;
        }
      }
      kept = settled;
#pragma unroll
      for (std::uint32_t j = 0; j < TimePoints; ++j) {
        keptLow = j == settled ? low[j] : keptLow;
        keptHigh = j == settled ? high[j] : keptHigh;
      }
    }

    // the time points that are done from the first one on are final
    settled = 0;
    {
      bool leading = true;
#pragma unroll
      for (std::uint32_t j = 0; j < TimePoints; ++j) {
        leading = leading && ((done >> j) & 1U) != 0U;
        settled += leading ? 1U : 0U;
      }
    }
    if (settled == TimePoints) {
      break;
    }
    // A final time point keeps the slip rate that it was evaluated at, so that the state variable
    // and the friction coefficient of the last evaluation belong to it.
    if (iteration + 1 < maxIterations) {
#pragma unroll
      for (std::uint32_t j = 0; j < TimePoints; ++j) {
        v[j] = j < settled ? v[j] : next[j];
      }
    }
  }

  solution.converged = settled == TimePoints;
  return solution;
}

/**
 * A step of the friction law `LawT` with the coupled solve at the point of a thread: what
 * friction_law::FrictionLawDriver does for one time point after the other.
 */
template <typename Cfg, typename LawT>
struct FrictionLawDriver {
  using real = Real<Cfg>;
  using Context = FrictionLawContext<Cfg, common::RangeType::GPU>;
  static constexpr std::uint32_t TimePoints = misc::TimeSteps<Cfg>;

  /// All threads of a face call it together: they meet where the law resamples its state variable.
  SEISSOL_HOSTDEVICE static void evaluate(Context& __restrict ctx) {
    evaluatePoint(ctx);
    LawT::resampleStateVar(ctx);
  }

  /// All of the step but the end of its state variable, which stays in ctx.stateVariableBuffer.
  SEISSOL_HOSTDEVICE static void evaluatePoint(Context& __restrict ctx) {
    constexpr auto Zero = static_cast<real>(0);
    constexpr auto One = static_cast<real>(1);
    constexpr std::uint32_t Last = TimePoints - 1;
    const auto& data = *ctx.data;
    const auto& args = *ctx.args;
    const auto& dr = data.drParameters;
    const std::size_t face = ctx.ltsFace;
    const std::uint32_t point = ctx.pointIndex;

    ctx.stateVariableBuffer[point] = Zero;
    if (point >= misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations) {
      // a point that only pads the storage of the face
      return;
    }

    // What the point reads for the solve, first and together: the stress sources below branch, and
    // a compiler issues no load of a later block before it, so that every block of loads would wait
    // for the memory on its own.
    WaveCoupling<Cfg, common::RangeType::GPU> waves(
        ctx, dr.etaDampEnd > ctx.fullUpdateTime ? dr.etaDamp : One);
    const auto parameters = LawT::coupledParameters(data, face, point);
    const real etaS = data.impAndEta[face].etaS(point);
    const real stateVariable0 = data.stateVariable[face][point];
    const real previousSlipRate = data.slipRateMagnitude[face][point];
    const bool ruptureTimePending = data.ruptureTimePending[face][point];
    const bool dynStressTimePending = data.dynStressTimePending[face][point];
    PointProblem<real, TimePoints> problem{};
    problem.invEta = data.impAndEta[face].invEtaS(point);

    // the stresses if the fault did not slip, at the time points and integrated over the step
    real normalStress[TimePoints]{};
    real traction1[TimePoints]{};
    real traction2[TimePoints]{};
    real normalStressIntegral = Zero;
    real traction1Integral = Zero;
    real traction2Integral = Zero;
#pragma unroll
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      waves.stresses(ctx, o);
      waves.integrate(ctx, o);
      const real weight = args.timeWeights[o];
      normalStress[o] = ctx.faultStresses.normalStress[point];
      traction1[o] = ctx.faultStresses.traction1[point];
      traction2[o] = ctx.faultStresses.traction2[point];
      normalStressIntegral += weight * normalStress[o];
      traction1Integral += weight * traction1[o];
      traction2Integral += weight * traction2[o];
    }
    const real lastTraction1 = traction1[Last];
    const real lastTraction2 = traction2[Last];

    addInitialStress(ctx, normalStress, traction1, traction2);

    // the tractions stay far from the ends of the range of the numbers, so their squares do as well
#pragma unroll
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      problem.tau[o] = std::sqrt(traction1[o] * traction1[o] + traction2[o] * traction2[o]);
      problem.absSigma[o] = -std::min(normalStress[o], Zero);
    }
    // the slip rate of the previous step; the first step has only that of the initial state
    const real slipRateStart =
        previousSlipRate > Zero
            ? previousSlipRate
            : misc::magnitude(data.slipRate1[face][point], data.slipRate2[face][point]);
    // the iterations rtsafe may take, for each time point: a time point may need all of them once
    // the ones before it have settled
    const auto solution =
        solve<LawT>(parameters,
                    problem,
                    args.deltaT,
                    stateVariable0,
                    slipRateStart,
                    std::max(static_cast<real>(dr.rsSlipRateTolerance),
                             static_cast<real>(4) * std::numeric_limits<real>::epsilon()),
                    TimePoints * dr.rsMaxNumberSlipRateUpdates);
    ctx.stateVariableBuffer[point] = solution.stateVariableBuffer;

    // the components of the slip rate (RateAndState::calcSlipRateAndTraction)
    const auto& slipRate = solution.slipRate;
    real slip = Zero;
    real slip1 = Zero;
    real slip2 = Zero;
    real slipRateIntegral = Zero;
    real slipRate1Integral = Zero;
    real slipRate2Integral = Zero;
    real largestSlipRate = Zero;
    real smallestMu = solution.mu[0];
    real lastSlipRate1 = Zero;
    real lastSlipRate2 = Zero;
#pragma unroll
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      const real quotient =
          slipRate[o] / (problem.absSigma[o] * solution.mu[o] + etaS * slipRate[o]);
      const real slipRate1 = quotient * traction1[o];
      const real slipRate2 = quotient * traction2[o];
      slip += args.deltaT[o] * slipRate[o];
      slip1 += args.deltaT[o] * slipRate1;
      slip2 += args.deltaT[o] * slipRate2;
      slipRateIntegral += args.timeWeights[o] * slipRate[o];
      slipRate1Integral += args.timeWeights[o] * slipRate1;
      slipRate2Integral += args.timeWeights[o] * slipRate2;
      largestSlipRate = std::max(largestSlipRate, slipRate[o]);
      smallestMu = std::min(smallestMu, solution.mu[o]);
      lastSlipRate1 = slipRate1;
      lastSlipRate2 = slipRate2;
    }

    // What the outputs read, before anything is stored: a compiler cannot tell the arrays of the
    // layer apart, so a load after a store waits for it.
    const real accumulatedSlipMagnitude = data.accumulatedSlipMagnitude[face][point] + slip;
    const real totalSlip1 = data.slip1[face][point] + slip1;
    const real totalSlip2 = data.slip2[face][point] + slip2;
    const real peakSlipRate = data.peakSlipRate[face][point];
    const bool energyFromSlipRate =
        dr.isFrictionEnergyRequired && !dr.energiesFromAcrossFaultVelocities;
    // double, as the energy output keeps it
    const double slipOfEnergy =
        energyFromSlipRate ? data.energyData[face].accumulatedSlip[point] + slipRateIntegral : 0.0;

    // the times of the events, which few steps have
    constexpr real RuptureFrontThreshold = 0.001;
    const real dynStressThreshold = dynamicStressThreshold(data, face, point);
    const bool event = ruptureTimePending
                           ? largestSlipRate > RuptureFrontThreshold
                           : dynStressTimePending && smallestMu <= dynStressThreshold;
    const bool abortCriteria = dr.isFrictionEnergyRequired && dr.isCheckAbortCriteraEnabled;
    if (event || abortCriteria) {
      writeEvents(ctx, solution, previousSlipRate, dynStressThreshold, abortCriteria);
    }
    if (!solution.converged) {
      data.convergenceInner[face][point] = false;
      data.convergenceOuter[face][point] = false;
    }

    // what the step leaves to the waves, the outputs and the next step
    ctx.tractionResults.normalStress[point] = normalStressIntegral;
    ctx.tractionResults.traction1[point] = traction1Integral - etaS * slipRate1Integral;
    ctx.tractionResults.traction2[point] = traction2Integral - etaS * slipRate2Integral;
    waves.imposeIntegrated(ctx);
    waves.finish(ctx);
    if (energyFromSlipRate) {
      data.energyData[face].accumulatedSlip[point] = slipOfEnergy;
    }
    data.accumulatedSlipMagnitude[face][point] = accumulatedSlipMagnitude;
    data.slip1[face][point] = totalSlip1;
    data.slip2[face][point] = totalSlip2;
    if (largestSlipRate > peakSlipRate) {
      data.peakSlipRate[face][point] = largestSlipRate;
    }
    data.slipRateMagnitude[face][point] = slipRate[Last];
    data.mu[face][point] = solution.mu[Last];
    data.slipRate1[face][point] = lastSlipRate1;
    data.slipRate2[face][point] = lastSlipRate2;
    data.traction1[face][point] = lastTraction1 - etaS * lastSlipRate1;
    data.traction2[face][point] = lastTraction2 - etaS * lastSlipRate2;
  }

  private:
  /// Adds the initial stress at the time points of the step (see common::computeInitialStress);
  /// the pore pressure counts as a normal stress.
  SEISSOL_HOSTDEVICE static void addInitialStress(const Context& ctx,
                                                  real (&normalStress)[TimePoints],
                                                  real (&traction1)[TimePoints],
                                                  real (&traction2)[TimePoints]) {
    const auto& data = *ctx.data;
    const auto& args = *ctx.args;
    const std::uint32_t point = ctx.pointIndex;
    const auto sourceCount = data.drParameters.sourceCount;
    // the sources that are in full effect all over the step: the initial state, and the nucleations
    // of the past
    real constantNormal = static_cast<real>(0);
    real constant1 = static_cast<real>(0);
    real constant2 = static_cast<real>(0);
    for (std::uint32_t source = 0; source < sourceCount; ++source) {
      const std::size_t index = ctx.ltsFace * sourceCount + source;
      const auto& stress = data.stressSourceInFaultCS[index];
      const real normal = stress[0][point] + data.stressSourcePressure[index][point];
      const real shear1 = stress[3][point];
      const real shear2 = stress[5][point];
      const real onset = data.stressSourceOnset[index][point];
      const real riseTime = data.stressSourceRiseTime[index][point];
      real time = ctx.fullUpdateTime + args.deltaT[0];
      if (time - onset >= std::max(riseTime, static_cast<real>(0))) {
        constantNormal += normal;
        constant1 += shear1;
        constant2 += shear2;
      } else {
#pragma unroll
        for (std::uint32_t o = 0; o < TimePoints; ++o) {
          const real fraction = stressSourceFraction<real>(time, riseTime, onset);
          normalStress[o] += normal * fraction;
          traction1[o] += shear1 * fraction;
          traction2[o] += shear2 * fraction;
          time += o < TimePoints - 1 ? args.deltaT[o + 1] : static_cast<real>(0);
        }
      }
    }
#pragma unroll
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      normalStress[o] += constantNormal;
      traction1[o] += constant1;
      traction2[o] += constant2;
    }
  }

  /// the friction coefficient that sets the dynamic stress time (saveDynamicStressOutput)
  SEISSOL_HOSTDEVICE static real dynamicStressThreshold(const FrictionLawData<Cfg>& data,
                                                        std::size_t face,
                                                        std::uint32_t point) {
    const real muW = data.muW[face][point];
    return muW + static_cast<real>(0.05) * (data.f0[face][point] - muW);
  }

  /// The rupture time, the dynamic stress time, and with `abortCriteria`, the time since the slip
  /// rate fell below the threshold, over the time points in their order (see
  /// common::saveRuptureFrontOutput, RateAndState::saveDynamicStressOutput, and
  /// common::updateTimeSinceSlipRateBelowThreshold).
  SEISSOL_HOSTDEVICE static void writeEvents(const Context& ctx,
                                             const PointSolution<real, TimePoints>& solution,
                                             real previousSlipRate,
                                             real dynStressThreshold,
                                             bool abortCriteria) {
    constexpr real RuptureFrontThreshold = 0.001;
    const auto& data = *ctx.data;
    const auto& args = *ctx.args;
    const std::size_t face = ctx.ltsFace;
    const std::uint32_t point = ctx.pointIndex;
    bool ruptureTimePending = data.ruptureTimePending[face][point];
    bool dynStressTimePending = data.dynStressTimePending[face][point];
    real ruptureTime = data.ruptureTime[face][point];
    real dynStressTime = data.dynStressTime[face][point];
    real previousMu = data.mu[face][point];
    real timeSince = abortCriteria ? data.energyData[face].timeSinceSlipRateBelowThreshold[point]
                                   : static_cast<real>(0);
#pragma unroll
    for (std::uint32_t o = 0; o < TimePoints; ++o) {
      const real slipRate = solution.slipRate[o];
      const real mu = solution.mu[o];
      const auto times = common::subStepTimes<Cfg>(ctx.fullUpdateTime, args.deltaT, o);
      const auto rateTimes = common::slipRateTimes<Cfg>(times, LawT::SlipRateAtIntervalEnds);
      if (ruptureTimePending && slipRate > RuptureFrontThreshold) {
        ruptureTime = common::crossingTime<Cfg>(previousSlipRate,
                                                slipRate,
                                                RuptureFrontThreshold,
                                                rateTimes.previousPoint,
                                                rateTimes.point);
        ruptureTimePending = false;
      }
      if (ruptureTime > static_cast<real>(0) && ruptureTime <= times.point &&
          dynStressTimePending && mu <= dynStressThreshold) {
        dynStressTime =
            std::max(ruptureTime,
                     common::crossingTime<Cfg>(
                         previousMu, mu, dynStressThreshold, times.previousPoint, times.point));
        dynStressTimePending = false;
      }
      if (ruptureTimePending) {
        timeSince = std::numeric_limits<real>::infinity();
      } else {
        timeSince = slipRate < data.drParameters.terminatorSlipRateThreshold
                        ? timeSince + args.deltaT[o]
                        : static_cast<real>(0);
      }
      previousSlipRate = slipRate;
      previousMu = mu;
    }
    data.ruptureTimePending[face][point] = ruptureTimePending;
    data.ruptureTime[face][point] = ruptureTime;
    data.dynStressTimePending[face][point] = dynStressTimePending;
    data.dynStressTime[face][point] = dynStressTime;
    if (abortCriteria) {
      data.energyData[face].timeSinceSlipRateBelowThreshold[point] = timeSince;
    }
  }
};

} // namespace seissol::dr::friction_law::coupled

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_COUPLEDTIMESOLVE_H_
