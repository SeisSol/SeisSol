// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_RATEANDSTATE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_RATEANDSTATE_H_

#include "Core/Common/Marker.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <limits>

#ifdef __INTEL_LLVM_COMPILER
#if __INTEL_LLVM_COMPILER >= 20250000
#define SEISSOL_INTEL_SIMD_EXCEPTION
// icpx 2026.0 still crashes in its vectorizer (vplan-vec) in single precision, on the strength
// and slip rate loop of calcSlipRateAndTraction and on the loops of invertSlipRateIterative; they
// stay scalar for it in either precision. Re-check with newer releases.
#if __INTEL_LLVM_COMPILER < 20260100
#define SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
#endif
#endif
#endif // __INTEL_LLVM_COMPILER

namespace seissol::dr::friction_law {

namespace rs_detail {
/// whether the loops that some releases of icpx fail to vectorize (see above) are vectorized
#ifdef SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
constexpr bool VectorizeStrict = false;
#else
constexpr bool VectorizeStrict = true;
#endif
#ifdef SEISSOL_INTEL_SIMD_EXCEPTION
constexpr bool VectorizeSelect = false;
#else
constexpr bool VectorizeSelect = true;
#endif
} // namespace rs_detail

/**
 * What a rate-and-state law keeps of the points of the range during a sub-step: the variables that
 * are computed initially in each sub-step and those that the fixed point of the slip rate sweeps.
 * `StrengthT` is how the strength follows from friction and normal stress (see RateAndState).
 */
template <typename Cfg, common::RangeType Type, typename StrengthT>
struct RateAndStateStep {
  /// the state variable at the start of the step, which the state is integrated from. Careful, the
  /// state variable must always be corrected from it and not from the current state variable!
  PointValues<Cfg, Type> stateVarReference{};
  /// the shear traction along the slip direction; direction dependent, see
  /// updateDirectionAndProjections
  PointValues<Cfg, Type> absoluteShearTraction{};
  /// the slip rate the state variable is integrated with: the mean of the one at the start of the
  /// step and the latest iterate (Kaneko 2008, step 6)
  PointValues<Cfg, Type> localSlipRate{};
  /// the normal stress that the strength takes, negative in compression
  PointValues<Cfg, Type> normalStress{};
  /// the effective normal stress before the slip rate dependent part and the clamp; the Newton
  /// solve needs it to evaluate sigma(V) itself
  PointValues<Cfg, Type> normalStressStick{};
  /// what turns the effective normal stress and the friction coefficient into the strength
  StrengthT::template StepValues<Type> strengthValues{};
  /// direction dependent, as the three below
  PointValues<Cfg, Type> etaInv{};
  PointValues<Cfg, Type> etaNormal{};
  /// unit slip direction; equals the normalized trial traction unless the impedance is anisotropic
  PointValues<Cfg, Type> slipDirection1{};
  PointValues<Cfg, Type> slipDirection2{};
};

/**
 * The parameters of a rate-and-state law on a face, taken from the context once, before the loops
 * over the points. Through the context, a loop would read the pointers and the scalars again for
 * every point: the results that it stores might lie in the same memory, as far as the compiler
 * knows. These reads keep GCC from vectorizing the loop as soon as only some of the points need
 * them.
 */
template <typename Cfg>
struct RateAndStateParameters {
  using real = Real<Cfg>;

  /// at the points of the face
  const real* __restrict a;
  const real* __restrict b;
  const real* __restrict f0;
  const real* __restrict sl0;
  /// the reference slip rate
  real sr0;

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE explicit RateAndStateParameters(const FrictionLawContext<Cfg, Type>& ctx)
      : a(ctx.data->a[ctx.ltsFace]), b(ctx.data->b[ctx.ltsFace]), f0(ctx.data->f0[ctx.ltsFace]),
        sl0(ctx.data->sl0[ctx.ltsFace]), sr0(ctx.data->drParameters.rsSr0) {}
};

/**
 * General implementation of a rate and state solver, once for the host and the device (see
 * FrictionLawDriver). The law `LawT` supplies, at a point of a face:
 *   StateScalar, FoldsStateVariable, MuDetails<Type>,
 *   Parameters: RateAndStateParameters, or a class derived from it,
 *   copyLawStorageToLocal(data, layerData, place),
 *   stateVariableAt(parameters, pointIndex, stateVarReference, timeIncrement, slipRate), and, if it
 *   sets BuffersStateChange, stateVariableChange with the same arguments,
 *   updateMuFolded(parameters, pointIndex, slipRate, stateVarReference, timeIncrement), and, if it
 *   sets TakesTemperature, the temperature of the shear zone as the last argument of both,
 *   getMuDetails(ctx, parameters), updateMu(parameters, pointIndex, slipRate, details),
 *   resampleStateVar(ctx).
 * `PorePressureT` (NoPorePressure, ThermalPressurization, DrainedDilatancy) computes the pressure
 * of the pore fluid, and `StrengthT` says how the strength follows from the friction coefficient
 * and the normal stress (ImmediateNormalStress, RegularizedNormalStress, ViscousFlow).
 */
template <typename Cfg, typename LawT, typename PorePressureT, typename StrengthT>
class RateAndState {
  private:
  // only the CRTP subclass `LawT` constructs this base
  RateAndState() = default;
  friend LawT;

  public:
  using real = Real<Cfg>;

  template <common::RangeType Type>
  using Step = RateAndStateStep<Cfg, Type, StrengthT>;

  // the slip rate of a sub-step is the one the friction solve finds at its time point
  static constexpr bool SlipRateAtIntervalEnds = false;
  static constexpr bool CollocatesInTime = false;

  /// Whether the buffer of a step holds the change of the state variable since the start of the
  /// step, to be added to it once at the end, instead of the state variable itself. The changes
  /// over the sub-steps are small against the state variable, and every addition to it cuts off
  /// what lies below its last digit, which single precision notices. It takes a law whose state
  /// variable stays of the same magnitude over a step: where it falls by decades, the change would
  /// keep the rounding error of the state variable that the step started from.
  static constexpr bool BuffersStateChange = false;

  /// Whether the law takes the temperature of the shear zone, which `PorePressureT` has to know
  /// then. It takes the one at the end of the sub-step, at the slip rate that it is asked for.
  static constexpr bool TakesTemperature = false;

  static void copySpecificStorageDataToLocal(FrictionLawData<Cfg>* data,
                                             DynamicRupture::Layer& layerData,
                                             seissol::initializer::AllocationPlace place) {
    data->a = layerData.var<LTSRateAndState::RsA>(Cfg(), place);
    data->sl0 = layerData.var<LTSRateAndState::RsSl0>(Cfg(), place);
    data->stateVariable = layerData.var<LTSRateAndState::StateVariable>(Cfg(), place);
    data->f0 = layerData.var<LTSRateAndState::RsF0>(Cfg(), place);
    data->muW = layerData.var<LTSRateAndState::RsMuW>(Cfg(), place);
    data->b = layerData.var<LTSRateAndState::RsB>(Cfg(), place);
    data->unconvergedSlipRates = layerData.var<LTSRateAndState::UnconvergedSlipRates>(Cfg(), place);
    data->unconvergedStates = layerData.var<LTSRateAndState::UnconvergedStates>(Cfg(), place);
    LawT::copyLawStorageToLocal(data, layerData, place);
    PorePressureT::copyStorageToLocal(data, layerData, place);
    StrengthT::copyStorageToLocal(data, layerData, place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void preHook(FrictionLawContext<Cfg, Type>& ctx) {
    // copy state variable from last time step, unless its change is buffered: that is zero yet
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      if constexpr (LawT::BuffersStateChange) {
        ctx.stateVariableBuffer[pointIndex] = 0;
      } else {
        ctx.stateVariableBuffer[pointIndex] = ctx.data->stateVariable[ctx.ltsFace][pointIndex];
      }
    });
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void postHook(FrictionLawContext<Cfg, Type>& ctx) {
    LawT::resampleStateVar(ctx);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void updateFrictionAndSlip(FrictionLawContext<Cfg, Type>& ctx,
                                                       std::uint32_t timeIndex) {
    alignas(pointAlignment<Cfg, Type>()) Step<Type> step{};
    // the pressurization of this step of this face
    alignas(pointAlignment<Cfg, Type>()) typename PorePressureT::template StepCoefficients<Type>
        pressureStep{};

    // compute initial slip rate and reference values
    calcInitialVariables(ctx, step, timeIndex);
    // compute slip rates by solving non-linear system of equations
    updateStateVariableIterative(ctx, step, pressureStep, timeIndex);

    // compute the final pressure of the pore fluid and normalStress
    PorePressureT::finalizeFluidPressure(
        ctx,
        [&](std::uint32_t pointIndex) { return shearHeating(ctx, step, pressureStep, pointIndex); },
        [&](std::uint32_t pointIndex) {
          return ctx.data->slipRateMagnitude[ctx.ltsFace][pointIndex];
        },
        timeIndex,
        pressureStep);
    updateDirectionAndProjections(ctx, step);
    updateNormalStress(ctx, step);
    // compute final slip rates and traction from average of the iterative solution and initial
    // guess
    calcSlipRateAndTraction(ctx, step, timeIndex);
    StrengthT::store(ctx, step.normalStress);
  }

  //! The friction coefficient, whose falling to the weakened one is the dynamic stress time. Where
  //! the strength limits it (StrengthT::LimitsFriction), the published one tells how fast the shear
  //! zone flows, not how far its friction has weakened: then it is the one of the law alone, at the
  //! present slip rate and state variable.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static PointValues<Cfg, Type>
      dynamicStressQuantity(FrictionLawContext<Cfg, Type>& ctx) {
    const auto ltsFace = ctx.ltsFace;
    PointValues<Cfg, Type> mu{};
    if constexpr (StrengthT::LimitsFriction) {
      const typename LawT::Parameters parameters(ctx);
      forEachPoint<rs_detail::VectorizeStrict>(ctx, [&](std::uint32_t pointIndex) {
        const real slipRate = ctx.data->slipRateMagnitude[ltsFace][pointIndex];
        const real stateVariable =
            LawT::BuffersStateChange
                ? ctx.data->stateVariable[ltsFace][pointIndex] + ctx.stateVariableBuffer[pointIndex]
                : ctx.stateVariableBuffer[pointIndex];
        // no time passes, which leaves the state variable as it is
        constexpr real TimeIncrement = 0;
        if constexpr (LawT::TakesTemperature) {
          mu[pointIndex] = LawT::updateMuFolded(parameters,
                                                pointIndex,
                                                slipRate,
                                                stateVariable,
                                                TimeIncrement,
                                                PorePressureT::getTemperature(ctx, pointIndex));
        } else {
          mu[pointIndex] =
              LawT::updateMuFolded(parameters, pointIndex, slipRate, stateVariable, TimeIncrement);
        }
      });
    } else {
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        mu[pointIndex] = ctx.data->mu[ltsFace][pointIndex];
      });
    }
    return mu;
  }

  /**
   * output time when the friction coefficient has fallen to the weakened one after the rupture
   * arrived, interpolated between the time points of the previous and the current evaluation (see
   * common::crossingTime), and not before the rupture time
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void saveDynamicStressOutput(FrictionLawContext<Cfg, Type>& ctx,
                                                         const PointValues<Cfg, Type>& previousMu,
                                                         const common::SubStepTimes<Cfg>& times) {
    const auto ltsFace = ctx.ltsFace;
    alignas(pointAlignment<Cfg, Type>()) const PointValues<Cfg, Type> currentMu =
        dynamicStressQuantity(ctx);
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real ruptureTime = ctx.data->ruptureTime[ltsFace][pointIndex];
      const real muW = ctx.data->muW[ltsFace][pointIndex];
      const real threshold =
          muW + static_cast<real>(0.05) * (ctx.data->f0[ltsFace][pointIndex] - muW);
      const real mu = currentMu[pointIndex];
      if (ruptureTime > static_cast<real>(0.0) && ruptureTime <= times.point &&
          ctx.data->dynStressTimePending[ltsFace][pointIndex] && mu <= threshold) {
        ctx.data->dynStressTime[ltsFace][pointIndex] =
            std::max(ruptureTime,
                     common::crossingTime<Cfg>(
                         previousMu[pointIndex], mu, threshold, times.previousPoint, times.point));
        ctx.data->dynStressTimePending[ltsFace][pointIndex] = false;
      }
    });
  }

  /*
   * Compute shear stress magnitude, localSlipRate, effective normal stress, reference state
   * variable. Also sets slipRateMagnitude member to reference value.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void calcInitialVariables(FrictionLawContext<Cfg, Type>& ctx,
                                                      Step<Type>& step,
                                                      std::uint32_t timeIndex) {
    const auto ltsFace = ctx.ltsFace;
    FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = ctx.data->impAndEta[ltsFace];
    FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices =
        ctx.data->impedanceMatrices[ltsFace];

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      step.stateVarReference[pointIndex] = ctx.stateVariableBuffer[pointIndex];
      if constexpr (LawT::BuffersStateChange) {
        step.stateVarReference[pointIndex] += ctx.data->stateVariable[ltsFace][pointIndex];
      }

      // calculate absolute value of stress in Y and Z direction
      const real totalTraction1 =
          ctx.initialStress.traction1[pointIndex] + ctx.faultStresses.traction1[pointIndex];
      const real totalTraction2 =
          ctx.initialStress.traction2[pointIndex] + ctx.faultStresses.traction2[pointIndex];
      const real absoluteTraction = misc::magnitude(totalTraction1, totalTraction2);
      step.absoluteShearTraction[pointIndex] = absoluteTraction;

      step.etaInv[pointIndex] = common::projectInvEta<Cfg>(
          impAndEta, impedanceMatrices, totalTraction1, totalTraction2, absoluteTraction);

      step.etaNormal[pointIndex] = common::projectEtaNormal<Cfg>(
          impAndEta, impedanceMatrices, totalTraction1, totalTraction2, absoluteTraction);

      // initial slip direction: the trial traction. For isotropy this stays exact.
      const real invAbsolute = misc::inverseMagnitude(absoluteTraction);
      step.slipDirection1[pointIndex] = totalTraction1 * invAbsolute;
      step.slipDirection2[pointIndex] = totalTraction2 * invAbsolute;

      // The following process is adapted from that described by Kaneko et al. (2008)
      const real slipRateMagnitude =
          std::max(rs::almostZero<real>(),
                   misc::magnitude(ctx.data->slipRate1[ltsFace][pointIndex],
                                   ctx.data->slipRate2[ltsFace][pointIndex]));
      ctx.data->slipRateMagnitude[ltsFace][pointIndex] = slipRateMagnitude;
      step.localSlipRate[pointIndex] = slipRateMagnitude;
    });

    StrengthT::prepare(ctx, timeIndex, step.localSlipRate, step.strengthValues);
    // after the loop: updateNormalStress reads the slip rate magnitude, which is only set above
    updateNormalStress(ctx, step);
  }

  /**
   * Anisotropy: sweeps the slip direction, and with it every direction dependent projection of the
   * impedance. A no-op for isotropy, where the slip is exactly parallel to the trial traction.
   *
   * The exact condition is tau0 = (S I + V eta_ss) n with |n| = 1, see common::updateSlipDirection.
   * The strength belonging to the current slip rate is recovered as S = n^T tau0 - V * eta_proj,
   * so no additional friction law evaluation is needed here. Riding along with the existing outer
   * fixed-point loop makes the sweep essentially free. It skips the points that `frozen` marks,
   * whose fixed point has converged (see updateStateVariableIterative).
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void updateDirectionAndProjections(
      [[maybe_unused]] FrictionLawContext<Cfg, Type>& ctx,
      [[maybe_unused]] Step<Type>& step,
      [[maybe_unused]] const PointArray<std::int32_t, Cfg, Type>* frozen = nullptr) {
    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
      const auto ltsFace = ctx.ltsFace;
      FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = ctx.data->impAndEta[ltsFace];
      FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices =
          ctx.data->impedanceMatrices[ltsFace];
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        const real totalTraction1 =
            ctx.initialStress.traction1[pointIndex] + ctx.faultStresses.traction1[pointIndex];
        const real totalTraction2 =
            ctx.initialStress.traction2[pointIndex] + ctx.faultStresses.traction2[pointIndex];
        const real trialMagnitude = misc::magnitude(totalTraction1, totalTraction2);
        const real slipRate = ctx.data->slipRateMagnitude[ltsFace][pointIndex];

        const real etaProj = common::projectEta<Cfg>(impAndEta,
                                                     impedanceMatrices,
                                                     step.slipDirection1[pointIndex],
                                                     step.slipDirection2[pointIndex],
                                                     static_cast<real>(1.0));

        const real strength = step.absoluteShearTraction[pointIndex] - slipRate * etaProj;

        const auto [updated1, updated2] = common::updateSlipDirection<Cfg>(impAndEta,
                                                                           impedanceMatrices,
                                                                           strength,
                                                                           slipRate,
                                                                           totalTraction1,
                                                                           totalTraction2,
                                                                           trialMagnitude);
        // A direction that changes by no more than its rounding error has been found. Otherwise,
        // the sweeps can go back and forth between two neighboring directions forever, and take
        // the slip rate along by more than the tolerance of its fixed point.
        constexpr real Rounding = 4 * std::numeric_limits<real>::epsilon();
        const bool found = std::abs(updated1 - step.slipDirection1[pointIndex]) <= Rounding &&
                           std::abs(updated2 - step.slipDirection2[pointIndex]) <= Rounding;
        // without a branch, see updateStateVariableIterative
        const bool keep = found || (frozen != nullptr && (*frozen)[pointIndex] != 0);
        // a direction that stays leaves all that follows from it as it is
        const real n1 = keep ? step.slipDirection1[pointIndex] : updated1;
        const real n2 = keep ? step.slipDirection2[pointIndex] : updated2;
        step.slipDirection1[pointIndex] = n1;
        step.slipDirection2[pointIndex] = n2;

        step.absoluteShearTraction[pointIndex] = n1 * totalTraction1 + n2 * totalTraction2;

        step.etaInv[pointIndex] = common::projectInvEta<Cfg>(
            impAndEta, impedanceMatrices, n1, n2, static_cast<real>(1.0));
        step.etaNormal[pointIndex] = common::projectEtaNormal<Cfg>(
            impAndEta, impedanceMatrices, n1, n2, static_cast<real>(1.0));
      });
    }
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      updateStateVariableIterative(FrictionLawContext<Cfg, Type>& ctx,
                                   Step<Type>& step,
                                   PorePressureT::template StepCoefficients<Type>& pressureStep,
                                   std::uint32_t timeIndex) {
    static_assert(LawT::FoldsStateVariable || !LawT::BuffersStateChange,
                  "a change has to be added to the buffer once per sub-step, not per iteration");
    static_assert(LawT::BuffersStateChange || !LawT::TakesTemperature,
                  "only the change of a buffered state variable takes the temperature");
    const auto ltsFace = ctx.ltsFace;
    const real timeIncrement = ctx.args->deltaT[timeIndex];
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> testSlipRate{};
    // whether the fixed point of a point has converged. A converged point stays where it is while
    // the other points of its face (host) or warp (device) iterate on, so that its result does not
    // depend on the points it is evaluated with. int not bool: keeps ICX SIMD happy
    PointArray<std::int32_t, Cfg, Type> convergedOuter{};
    // whether the last Newton iteration of a point has converged
    PointArray<std::int32_t, Cfg, Type> convergedInner{};

    // use:
    // - (inner loop) Newton-Raphson to find the fixed point slip rate with a _fixed_ state and
    // stress
    // - (outer loop) fixed-point iteration to find the fixed point slip rate with varying state and
    // stress; using the previous Newton-Raphson step (why not combine? Mainly because: thermal
    // pressurization might happen which could be a bit expensive to differentiate (though it's
    // doable; just only take all code paths that have tauV in them). Maybe the state can be
    // combined in; however that might need some more nonlinear function evaluations per step, and
    // thus could be slower). The fixed-point iteration is "regularized" by averging it with the
    // previous estimate. I.e. we compute x_(n+1) = (x_n + f(x_n)) / 2. Any fixed point we find is a
    // fixed point of f.

    // procedure source: Kaneko 2008; doi:10.1029/2007JB005154 . Section 2.3. But extended for a
    // virtually unlimited number of outer fixed point iterations.

    // The pressurization of this step is affine in the shear heating, so one walk over the
    // wavenumber grid covers every iteration below. They need no pressure of their own: the inner
    // solve takes the one that the shear heating at its trial slip rate leaves.
    PorePressureT::prepareFluidPressure(ctx, timeIndex, pressureStep);

    const typename LawT::Parameters parameters(ctx);

    for (std::uint32_t j = 0; j < ctx.data->drParameters.rsNumberStateVariableUpdates; j++) {
      if constexpr (!LawT::FoldsStateVariable) {
        forEachPoint(ctx, [&](std::uint32_t pointIndex) {
          if (convergedOuter[pointIndex] != 0) {
            return;
          }
          // fault strength using friction coefficient and fluid pressure from previous
          // timestep/iteration update state variable using sliprate from the previous time step
          ctx.stateVariableBuffer[pointIndex] = static_cast<real>(LawT::stateVariableAt(
              parameters,
              pointIndex,
              step.stateVarReference[pointIndex],
              timeIncrement,
              static_cast<LawT::StateScalar>(step.localSlipRate[pointIndex])));
        });
      }
      updateDirectionAndProjections(ctx, step, &convergedOuter);

      // solve for new slip rate
      invertSlipRateIterative(
          ctx, step, pressureStep, timeIncrement, testSlipRate, convergedOuter, convergedInner);

      // Relative, like the criterion of the inner solve: the slip rates this loop walks
      // through span twenty decades, and a fixed step in m/s is a different demand at every
      // one of them -- no requirement at all where a point creeps, and more precision than
      // the inner solve resolves where it slips fast. The tolerance is raised to a few ulp,
      // since no nonzero relative step is smaller.
      const auto stateTolerance =
          std::max(static_cast<real>(ctx.data->drParameters.rsStateTolerance),
                   static_cast<real>(4.0) * std::numeric_limits<real>::epsilon());
      // A converged point keeps its values. All of them are computed and written nevertheless: a
      // branch would keep the loop from being vectorized, or lead to stores under a mask, which are
      // slow on many processors.
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        const bool frozen = convergedOuter[pointIndex] != 0;
        const real previousSlipRate = ctx.data->slipRateMagnitude[ltsFace][pointIndex];
        const real slipRate = testSlipRate[pointIndex];

        // update local slip rate, now using V=(Vnew+Vold)/2
        // For the next SV update, use the mean slip rate between the initial guess and the one
        // found (Kaneko 2008, step 6)
        const real meanSlipRate = static_cast<real>(0.5) * (previousSlipRate + slipRate);
        step.localSlipRate[pointIndex] = frozen ? step.localSlipRate[pointIndex] : meanSlipRate;

        const bool converges =
            std::abs(slipRate - previousSlipRate) <= stateTolerance * std::abs(slipRate);
        convergedOuter[pointIndex] = (frozen || converges) ? 1 : 0;

        // solve again for Vnew
        ctx.data->slipRateMagnitude[ltsFace][pointIndex] = frozen ? previousSlipRate : slipRate;
      });

      // exit early (on the device per warp, which prevents the divergence of its threads)
      if (allPoints(ctx, convergedOuter)) {
        break;
      }
    }

    if constexpr (Type == common::RangeType::GPU) {
      deviceBarrier(ctx);
    }

    countUnconverged(ctx, convergedInner, ctx.data->unconvergedSlipRates[ltsFace]);
    countUnconverged(ctx, convergedOuter, ctx.data->unconvergedStates[ltsFace]);
  }

  /// Adds one to the counts of the points of the range that `converged` does not mark.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      countUnconverged(FrictionLawContext<Cfg, Type>& ctx,
                       const PointArray<std::int32_t, Cfg, Type>& converged,
                       std::uint32_t* __restrict counts) {
    if constexpr (Type == common::RangeType::CPU) {
      // mostly, the counts of the face need not be touched
      if (allPoints(ctx, converged)) {
        return;
      }
    }
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      if (converged[pointIndex] == 0) {
        ++counts[pointIndex];
      }
    });
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void calcSlipRateAndTraction(FrictionLawContext<Cfg, Type>& ctx,
                                                         const Step<Type>& step,
                                                         std::uint32_t timeIndex) {
    const auto ltsFace = ctx.ltsFace;
    const real deltaT = ctx.args->deltaT[timeIndex];
    FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = ctx.data->impAndEta[ltsFace];
    FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices =
        ctx.data->impedanceMatrices[ltsFace];
    const typename LawT::Parameters parameters(ctx);

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      // SV from mean slip rate in tmp; an opening renews the contacts of the two sides as slip does
      const auto meanSlipRate = static_cast<LawT::StateScalar>(step.localSlipRate[pointIndex] +
                                                               ctx.openingRate[pointIndex]);
      const real reference = step.stateVarReference[pointIndex];
      if constexpr (LawT::TakesTemperature) {
        ctx.stateVariableBuffer[pointIndex] += static_cast<real>(
            LawT::stateVariableChange(parameters,
                                      pointIndex,
                                      reference,
                                      deltaT,
                                      meanSlipRate,
                                      PorePressureT::getTemperature(ctx, pointIndex)));
      } else if constexpr (LawT::BuffersStateChange) {
        ctx.stateVariableBuffer[pointIndex] += static_cast<real>(
            LawT::stateVariableChange(parameters, pointIndex, reference, deltaT, meanSlipRate));
      } else {
        ctx.stateVariableBuffer[pointIndex] = static_cast<real>(
            LawT::stateVariableAt(parameters, pointIndex, reference, deltaT, meanSlipRate));
      }
    });
    if constexpr (Type == common::RangeType::CPU) {
      for (std::uint32_t pointIndex = 0;
           pointIndex < misc::NumBoundaryGaussPoints<Cfg> * Cfg::NumSimulations;
           ++pointIndex) {
        assert(std::isfinite(ctx.stateVariableBuffer[pointIndex]) && "Inf/NaN detected");
      }
    }

    // Where the law can state its state variable as a function of the slip rate, the friction
    // coefficient follows the accepted slip rate directly and the coefficients that would be
    // precomputed from a supplied state have no meaning here.
    alignas(pointAlignment<Cfg, Type>()) const auto details = frozenMuDetails(ctx, parameters);

    forEachPoint<rs_detail::VectorizeStrict>(ctx, [&](std::uint32_t pointIndex) {
      const real slipRateMagnitude = ctx.data->slipRateMagnitude[ltsFace][pointIndex];
      // update LocMu for next strength determination, only needed for last update
      real mu{};
      if constexpr (LawT::TakesTemperature) {
        mu = LawT::updateMuFolded(parameters,
                                  pointIndex,
                                  slipRateMagnitude,
                                  step.stateVarReference[pointIndex],
                                  deltaT,
                                  PorePressureT::getTemperature(ctx, pointIndex));
      } else if constexpr (LawT::FoldsStateVariable) {
        mu = LawT::updateMuFolded(
            parameters, pointIndex, slipRateMagnitude, step.stateVarReference[pointIndex], deltaT);
      } else {
        mu = LawT::updateMu(parameters, pointIndex, slipRateMagnitude, details);
      }
      if constexpr (StrengthT::LimitsFriction) {
        mu = StrengthT::friction(
            step.strengthValues, pointIndex, slipRateMagnitude, mu, step.normalStress[pointIndex]);
      }
      ctx.data->mu[ltsFace][pointIndex] = mu;
      const real strength = -mu * step.normalStress[pointIndex];

      // the direction along which the slip rate is decomposed; scaled such that dividing by
      // `divisor` yields the unit slip direction. For isotropy slipDirection is the (normalized)
      // trial traction and absoluteShearTraction is its magnitude.
      const real dirTraction1 =
          step.slipDirection1[pointIndex] * step.absoluteShearTraction[pointIndex];
      const real dirTraction2 =
          step.slipDirection2[pointIndex] * step.absoluteShearTraction[pointIndex];

      const real eta = common::projectEta<Cfg>(impAndEta,
                                               impedanceMatrices,
                                               step.slipDirection1[pointIndex],
                                               step.slipDirection2[pointIndex],
                                               static_cast<real>(1.0));

      const auto divisor = strength + eta * slipRateMagnitude;
      const real slipRate1 = slipRateMagnitude * dirTraction1 / divisor;
      const real slipRate2 = slipRateMagnitude * dirTraction2 / divisor;
      ctx.data->slipRate1[ltsFace][pointIndex] = slipRate1;
      ctx.data->slipRate2[ltsFace][pointIndex] = slipRate2;

      const auto [tU1, tU2] =
          common::matmulEta<Cfg>(impAndEta, impedanceMatrices, slipRate1, slipRate2);

      // calculate traction
      // note that the normal stress written here is the *dynamic* normal traction, i.e. in the
      // same space as faultStresses/qInterpolated -- not the effective normal stress used for the
      // friction strength above (which additionally carries the initial stress, the initial
      // pressure, thermal pressurization and the min(., 0) clamp).
      ctx.tractionResults.normalStress[pointIndex] = ctx.faultStresses.normalStress[pointIndex] -
                                                     slipRateMagnitude * step.etaNormal[pointIndex];
      ctx.tractionResults.traction1[pointIndex] = ctx.faultStresses.traction1[pointIndex] - tU1;
      ctx.tractionResults.traction2[pointIndex] = ctx.faultStresses.traction2[pointIndex] - tU2;
      ctx.data->traction1[ltsFace][pointIndex] = ctx.tractionResults.traction1[pointIndex];
      ctx.data->traction2[ltsFace][pointIndex] = ctx.tractionResults.traction2[pointIndex];

      // Compute slip
      // ABS of locSlipRate removed as it would be the accumulated slip that is usually not needed
      // in the solver, see linear slip weakening
      ctx.data->accumulatedSlipMagnitude[ltsFace][pointIndex] += slipRateMagnitude * deltaT;

      // update directional slip
      ctx.data->slip1[ltsFace][pointIndex] += slipRate1 * deltaT;
      ctx.data->slip2[ltsFace][pointIndex] += slipRate2 * deltaT;
    });
  }

  /**
   * Solve for new slip rate (\f$\hat{s}\f$) with a bracketed Newton (rtsafe). \f$\hat{s}\f$ solves
   * \f[g := -\frac{1}{\eta}(|\sigma(\hat{s})|\,\mu(\hat{s}) - \Theta) - \hat{s} = 0,\f]
   * c.f. Carsten Uphoff's dissertation eq. (4.57), with \f$\eta\f$ projected onto the fault plane
   * per point and \f$\sigma\f$ following the slip rate through the anisotropic normal coupling.
   * The root is bracketed in closed form, and the bracket survives that coupling because it only
   * needs \f$\mu(0)=0\f$, \f$\mu\ge0\f$ and \f$|\sigma|\ge0\f$ (endpoints are NOT evaluated):
   *   g(0+)           = +invEta * Theta            > 0
   *   g(Theta*invEta) = -invEta * |sigma| * mu    <= 0.
   * The root need not be unique, and for a law that folds its state variable it usually is not. The
   * state variable weakens with the slip rate, so once it travels inside the residual
   * \f$\partial\mu/\partial V\f$ changes sign -- around a metre per second for the fast law --
   * and \f$g'\f$ rises towards zero with it: a plain isotropic fault at 50 MPa reaches
   * \f$g' = -0.72\f$ there, and stepping rupture histories through the fast law leaves 471 of 3240
   * inversions with more than one root inside the bracket. The anisotropic normal coupling weakens
   * \f$g'\f$ further (cf. the derivative below). Bisection converges to a root in the bracket
   * either way, so the solver does not rest on uniqueness -- but which root it converges to is
   * decided by where it starts, which is why the warm start below matters for more than speed:
   * started at the previous step 2 of those 3240 land on a different root than a bisection from the
   * whole bracket would, started at the free-slip limit 469 of them do.
   * We take Newton while it stays in the bracket and outruns bisection, else bisect. The bracket
   * is non-increasing and loses half of its decades on every fallback, so the iterate settles and
   * termination is relative in SLIP-RATE space (|dV| < xacc * V). Two floors keep that test
   * reachable in finite precision: xacc is clamped to a few ulp, and an iterate whose residual has
   * sunk into the rounding noise of its own evaluation counts as converged, because no further step
   * can be told from noise.
   * At the points that `frozen` does not mark, sets `slipRateTest` to the slip rate and
   * `convergedInner` to whether the iteration has converged.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      invertSlipRateIterative(FrictionLawContext<Cfg, Type>& ctx,
                              const Step<Type>& step,
                              const PorePressureT::template StepCoefficients<Type>& pressureStep,
                              real timeIncrement,
                              PointValues<Cfg, Type>& slipRateTest,
                              const PointArray<std::int32_t, Cfg, Type>& frozen,
                              PointArray<std::int32_t, Cfg, Type>& convergedInner) {
    const auto ltsFace = ctx.ltsFace;
    const typename LawT::Parameters parameters(ctx);

    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> muF{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> g{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> xLow{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> xHigh{};
    // previous step, for the "outrun bisection" test
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> dxOld{};
    // rounding noise of the residual, per point
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> gNoise{};
    // d(mu)/dV, from the same pass as mu itself
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> dMuF{};
    // |sigma| at the trial slip rate
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> absSigma{};
    // and its derivative, from the same pass
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> dAbsSigma{};
    // int not bool: keeps ICX SIMD happy (cf. below)
    PointArray<std::int32_t, Cfg, Type> converged{};

    // Number of roundings that enter one residual evaluation; used to size both floors below.
    constexpr real NoiseFactor = 4;
    constexpr real Eps = std::numeric_limits<real>::epsilon();

    // rsSlipRateTolerance is a RELATIVE step tolerance. A nonzero step is at least one ulp of the
    // iterate, so a tolerance below Eps cannot be met at all and would leave the exact-fixed-point
    // guard as the only way out. Clamp it to a few ulp.
    const real xacc =
        std::max(static_cast<real>(ctx.data->drParameters.rsSlipRateTolerance), NoiseFactor * Eps);

    // Where the law can state its state variable as a function of the slip rate, the residual
    // evaluates it at the trial slip rate rather than at one the outer fixed point supplies, and
    // the coefficients that would be precomputed from a frozen state have no meaning here.
    alignas(pointAlignment<Cfg, Type>()) const auto details = frozenMuDetails(ctx, parameters);

    // closed-form bracket + warm start (clamped previous-step V); no endpoint evaluations
    forEachPoint<rs_detail::VectorizeStrict>(ctx, [&](std::uint32_t pointIndex) {
      const real lo = rs::almostZero<real>();
      const real hi =
          std::max(lo, step.absoluteShearTraction[pointIndex] * step.etaInv[pointIndex]);
      // A point whose strength takes no normal stress at the free-slip limit has its root there:
      // |sigma| vanishes, g is the line Theta * invEta - V, and g(hi) = 0. That is worth taking
      // directly, because it is the one root rtsafe cannot approach: a root on the bracket
      // boundary leaves the Newton step the same size as the previous one, so the guard falls
      // back to bisection on every iteration and the solve spends its whole budget halving.
      const bool openAtLimit = StrengthT::isOpen(
          step.strengthValues,
          pointIndex,
          stickAt(step,
                  PorePressureT::fluidPressureOffset(pressureStep, pointIndex, hi),
                  hi,
                  pointIndex));
      xLow[pointIndex] = lo;
      xHigh[pointIndex] = hi;
      const real previousSlipRate = ctx.data->slipRateMagnitude[ltsFace][pointIndex];
      slipRateTest[pointIndex] = openAtLimit ? hi : std::min(std::max(previousSlipRate, lo), hi);
      dxOld[pointIndex] = hi - lo;
      // a point whose outer fixed point has converged is not solved again
      converged[pointIndex] = (openAtLimit || frozen[pointIndex] != 0) ? 1 : 0;
    });

    for (std::uint32_t i = 0; i < ctx.data->drParameters.rsMaxNumberSlipRateUpdates; i++) {

      // residual + bracket maintenance. Transcendental mu() eval stays vectorized and unmasked;
      // converged lanes' brackets are simply never read again, so no mask is needed here.
      // >>> precision knob: evaluate muF/g (and dG below) in double -- promote |sigma| and Theta
      //     (lossless float->double) -- to drop the noise floor AND make the sign(g) test exact.
      forEachPoint<rs_detail::VectorizeStrict>(ctx, [&](std::uint32_t pointIndex) {
        const real x = slipRateTest[pointIndex];
        // one pass through mu() yields the value and its derivative; the friction law is written
        // once and instantiated for a dual number here. Where the state variable is folded in, the
        // derivative that comes back is the one of the composition mu(V, psi(V)).
        const Dual<real> trial(x, static_cast<real>(1.0));
        Dual<real> mu{};
        if constexpr (LawT::FoldsStateVariable) {
          mu = foldedMuAt(parameters, step, pressureStep, pointIndex, timeIncrement, trial);
        } else {
          mu = LawT::updateMu(parameters, pointIndex, trial, details);
        }
        // sigma follows the trial slip rate, so it is evaluated at x rather than taken frozen:
        // that moves the normal coupling and the pressurization out of the outer fixed point and
        // into this Newton. The dual carries d|sigma|/dV of the whole composition, including the
        // part that reaches through mu.
        const auto absSigmaDual = abs(normalStressAt(step, pressureStep, pointIndex, trial, mu));
        absSigma[pointIndex] = absSigmaDual.value;
        dAbsSigma[pointIndex] = absSigmaDual.derivative;
        if constexpr (StrengthT::LimitsFriction) {
          dAbsSigma[pointIndex] *=
              StrengthT::limit(step.strengthValues, pointIndex, trial, mu, absSigmaDual.value);
        }
        muF[pointIndex] = mu.value;
        dMuF[pointIndex] = mu.derivative;
        g[pointIndex] = -step.etaInv[pointIndex] * (absSigma[pointIndex] * muF[pointIndex] -
                                                    step.absoluteShearTraction[pointIndex]) -
                        x;
        // |sigma| * mu and tau cancel at the root, so the rounding error of g does not shrink
        // with the iterate: it stays at Eps times the magnitude of the two cancelling terms. Below
        // that level the sign of g -- and with it the bracket update -- carries no information.
        gNoise[pointIndex] =
            NoiseFactor * Eps * step.etaInv[pointIndex] *
            (absSigma[pointIndex] * muF[pointIndex] + step.absoluteShearTraction[pointIndex]);
        // g decreasing: g>0 => root above x
        const bool gPos = g[pointIndex] > static_cast<real>(0);
        xLow[pointIndex] = gPos ? x : xLow[pointIndex];
        xHigh[pointIndex] = !gPos ? x : xHigh[pointIndex];
      });

      // Newton-or-bisect select (contains the division: guarded by the *non-strict* ICX macro).
      forEachPoint<rs_detail::VectorizeSelect>(ctx, [&](std::uint32_t pointIndex) {
        const real x = slipRateTest[pointIndex];

        const real dGFrozen = -step.etaInv[pointIndex] * (absSigma[pointIndex] * dMuF[pointIndex]) -
                              static_cast<real>(1.0);
        const real dGCoupled =
            -step.etaInv[pointIndex] * (absSigma[pointIndex] * dMuF[pointIndex] +
                                        dAbsSigma[pointIndex] * muF[pointIndex]) -
            static_cast<real>(1.0);
        // A fault that loses normal stress as it slips (etaNormal < 0) is the only case in which
        // the coupling can weaken g. It stays strictly decreasing as long as
        //   |etaNormal| * mu < eta_proj + |sigma| * mu' ,
        // which is NOT a comfortable margin: scanning dGCoupled over the whole bracket, a locked
        // point at |etaNormal| = eta_proj already peaks at dGCoupled = -0.06, and turns positive
        // slightly above that ratio; a slipping or nearly open point holds out to roughly three
        // times eta_proj. Positive definiteness of the 3x3 impedance bounds the ratio by
        // sqrt(eta_nn / eta_proj), so a strongly anisotropic material lands close to the edge.
        // Past it g has several roots in the bracket and the solve returns one of them -- still a
        // solution of the discrete problem, but not necessarily the intended branch. This is why
        // the bracket, rather than the derivative, carries the robustness here.
        // For etaNormal > 0 the coupled derivative is the better conditioned of the two. dGFrozen
        // is negative by construction, which keeps the Newton step pointing into the bracket even
        // when the coupled one would not.
        const real dG = (dGCoupled < static_cast<real>(0.0)) ? dGCoupled : dGFrozen;

        // Which variable the residual is closer to linear in is written in dG itself: it carries
        // the strength term and the -1 of the radiation damping. Where the strength term wins,
        // mu is in its logarithmic branch and g is nearly linear in log V; where the damping
        // wins, g is nearly linear in V. The two are equal at dG = -2.
        //
        // The log step is Newton on h(u) = g(exp(u)), h'(u) = dG * V, hence multiplicative. The
        // clamp keeps exp() inside the range before the bracket test gets to reject the step, and
        // a multiplicative step cannot leave the positive axis.
        real xNewton{};
        if (dG < static_cast<real>(-2.0)) {
          const real du = std::min(std::max(-g[pointIndex] / (dG * x), static_cast<real>(-60.0)),
                                   static_cast<real>(60.0));
          xNewton = x * vmath::exp(du);
        } else {
          xNewton = x - g[pointIndex] / dG;
        }
        // Bisect geometrically. The bracket spans the whole admissible range of slip rates,
        // from almostZero() up to the free-slip limit tau/eta_s, so its arithmetic midpoint sits
        // many orders of magnitude above the root of a locked or creeping point, and a fallback
        // would then need one halving per factor of two to walk back down. The geometric midpoint
        // halves the number of decades instead, which is the scale the root lives on. The two
        // square roots keep the product from underflowing for the smallest brackets.
        const real xBisect = std::sqrt(xLow[pointIndex]) * std::sqrt(xHigh[pointIndex]);
        const bool useBisect =
            (xNewton <= xLow[pointIndex]) || (xNewton >= xHigh[pointIndex]) ||
            (std::abs(static_cast<real>(2.0) * g[pointIndex]) > std::abs(dxOld[pointIndex] * dG));
        const real xUpdated = useBisect ? xBisect : xNewton;
        const real stepSize = xUpdated - x;

        // V-space convergence, residual-noise floor, and the no-representable-change guard
        // => cannot livelock
        const bool laneConv = (std::abs(stepSize) < xacc * std::abs(x)) ||
                              (std::abs(g[pointIndex]) <= gNoise[pointIndex]) || (xUpdated == x);
        const std::int32_t nowConv = (converged[pointIndex] != 0 || laneConv) ? 1 : 0;
        converged[pointIndex] = nowConv;

        // freeze converged lanes at the accepted point (so muF stays the consistent pair);
        // advance the rest
        slipRateTest[pointIndex] = (nowConv != 0) ? x : xUpdated;
        dxOld[pointIndex] = stepSize;
      });

      // exit early (on the device per warp, which prevents the divergence of its threads)
      if (allPoints(ctx, converged)) {
        break;
      }
    }

    // publish mu consistent with the accepted slip rate
    forEachPoint<rs_detail::VectorizeStrict>(ctx, [&](std::uint32_t pointIndex) {
      if constexpr (Type == common::RangeType::GPU) {
        // on the host, the points of a face are evaluated together, whether frozen or not
        if (frozen[pointIndex] != 0) {
          return;
        }
      }
      real mu{};
      if constexpr (LawT::FoldsStateVariable) {
        mu = foldedMuAt(
            parameters, step, pressureStep, pointIndex, timeIncrement, slipRateTest[pointIndex]);
      } else {
        mu = LawT::updateMu(parameters, pointIndex, slipRateTest[pointIndex], details);
      }
      if constexpr (StrengthT::LimitsFriction) {
        const real slipRate = slipRateTest[pointIndex];
        mu = StrengthT::friction(step.strengthValues,
                                 pointIndex,
                                 slipRate,
                                 mu,
                                 normalStressAt(step, pressureStep, pointIndex, slipRate, mu));
      }
      const real previousMu = ctx.data->mu[ltsFace][pointIndex];
      ctx.data->mu[ltsFace][pointIndex] = frozen[pointIndex] != 0 ? previousMu : mu;
    });
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      convergedInner[pointIndex] =
          frozen[pointIndex] != 0 ? convergedInner[pointIndex] : converged[pointIndex];
    });
  }

  /// The friction coefficient of a law that folds its state variable, at the trial slip rate
  /// `slipRate` of a sub-step, a real or a number that carries its derivative.
  template <common::RangeType Type, typename ParametersT, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S foldedMuAt(
      const ParametersT& parameters,
      const Step<Type>& step,
      [[maybe_unused]] const PorePressureT::template StepCoefficients<Type>& pressureStep,
      std::uint32_t pointIndex,
      real timeIncrement,
      S slipRate) {
    const real reference = step.stateVarReference[pointIndex];
    if constexpr (LawT::TakesTemperature) {
      return LawT::updateMuFolded(
          parameters,
          pointIndex,
          slipRate,
          reference,
          timeIncrement,
          PorePressureT::temperatureAt(
              pressureStep, pointIndex, tractionAt(step, pointIndex, slipRate) * slipRate));
    } else {
      return LawT::updateMuFolded(parameters, pointIndex, slipRate, reference, timeIncrement);
    }
  }

  /// the coefficients of mu precomputed from the state variable of the points; empty for a law that
  /// folds its state variable into the residual, as there is no frozen one to precompute them from.
  /// The parameters are those of the law, which is not complete yet where this is declared
  template <common::RangeType Type, typename ParametersT>
  SEISSOL_HOSTDEVICE static auto frozenMuDetails(const FrictionLawContext<Cfg, Type>& ctx,
                                                 const ParametersT& parameters) {
    if constexpr (!LawT::FoldsStateVariable) {
      return LawT::getMuDetails(ctx, parameters);
    } else {
      return typename LawT::template MuDetails<Type>{};
    }
  }

  /**
   * Effective normal stress, including the anisotropic normal/shear coupling.
   *
   * With the 3x3 impedance eta, shear slip changes the fault-normal traction:
   *   sigma(V) = sigma_stick - V * etaNormal,   etaNormal = (eta * n)_n
   * For every isotropic material etaNormal is zero and this reduces to the previous formula.
   *
   * The slip rate is taken from slipRateMagnitude, i.e. from the previous time step or, after the
   * solve, from this one, and so is the pressure of the pore fluid. normalStressStick keeps the
   * part that does not depend on them, so that the Newton solve can follow sigma(V) itself. The
   * strength takes the normal stress that `StrengthT` makes of it.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void updateNormalStress(FrictionLawContext<Cfg, Type>& ctx,
                                                    Step<Type>& step) {
    const auto ltsFace = ctx.ltsFace;
    // Todo(SW): consider poroelastic materials together with thermal pressurization
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      // the stick keeps what does not follow this step's shear heating; the pressurization
      // enters where sigma is formed, so that the solve can resolve it instead of lagging it
      const real stick = ctx.strengthNormalStress[pointIndex];
      const real normalStress = std::min(static_cast<real>(0.0),
                                         stick - PorePressureT::getFluidPressure(ctx, pointIndex) -
                                             ctx.data->slipRateMagnitude[ltsFace][pointIndex] *
                                                 step.etaNormal[pointIndex]);
      step.normalStressStick[pointIndex] = stick;
      step.normalStress[pointIndex] = StrengthT::at(step.strengthValues, pointIndex, normalStress);
    });
  }

  /// tau * V, the shear heating of this step at the slip rate that the solve has found: under the
  /// normal stress that this heating leaves, as in the solve.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      shearHeating(const FrictionLawContext<Cfg, Type>& ctx,
                   const Step<Type>& step,
                   const PorePressureT::template StepCoefficients<Type>& pressureStep,
                   std::uint32_t pointIndex) {
    const real slipRate = ctx.data->slipRateMagnitude[ctx.ltsFace][pointIndex];
    const real mu = ctx.data->mu[ctx.ltsFace][pointIndex];
    return -mu * normalStressAt(step, pressureStep, pointIndex, slipRate, mu) * slipRate;
  }

  /// The traction that the trial slip rate `slipRate` leaves on the fault. It is the strength at
  /// the root of the solve, so that a shear heating with it is the one there.
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      tractionAt(const Step<Type>& step, std::uint32_t pointIndex, S slipRate) {
    return step.absoluteShearTraction[pointIndex] - slipRate / step.etaInv[pointIndex];
  }

  /// The normal stress that the strength takes at the slip rate `slipRate`, for which the law has
  /// the friction coefficient `mu`, with the pressure of the shear heating of this step.
  template <common::RangeType Type, typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      normalStressAt(const Step<Type>& step,
                     const PorePressureT::template StepCoefficients<Type>& pressureStep,
                     std::uint32_t pointIndex,
                     S slipRate,
                     S mu) {
    const S stick = stickAt(step,
                            PorePressureT::fluidPressureOffset(pressureStep, pointIndex, slipRate),
                            slipRate,
                            pointIndex);
    const real pressureSlope = PorePressureT::fluidPressureSlope(pressureStep, pointIndex);
    if constexpr (StrengthT::LimitsFriction) {
      // the strength is not linear in the normal stress, so that there is no closed form with it
      const S heating = tractionAt(step, pointIndex, slipRate) * slipRate;
      return StrengthT::at(step.strengthValues, pointIndex, stick - heating * pressureSlope);
    } else {
      return StrengthT::at(step.strengthValues, pointIndex, stick, pressureSlope, slipRate, mu);
    }
  }

  /**
   * The normal stress a trial slip rate belongs to, before the pressurization of this step: the
   * stick, less the pore pressure the step reaches without shear heating (pressureOffset, which
   * depends on the slip rate if this opens pores), and less the normal traction the slip moves
   * through the anisotropic coupling, which vanishes for every other material.
   * rs::effectiveNormalStress adds the pressurization by the shear heating of the
   * trial slip rate. The effective normal stress of updateNormalStress is no stick here: it already
   * holds the pressure of a shear heating.
   */
  template <typename S, typename PressureT, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S stickAt(const Step<Type>& step,
                                                            PressureT pressureOffset,
                                                            S slipRate,
                                                            std::uint32_t pointIndex) {
    return (step.normalStressStick[pointIndex] - pressureOffset) -
           slipRate * step.etaNormal[pointIndex];
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_RATEANDSTATE_H_
