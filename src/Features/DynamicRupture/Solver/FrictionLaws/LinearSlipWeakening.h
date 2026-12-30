// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_LINEARSLIPWEAKENING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_LINEARSLIPWEAKENING_H_

#include "Core/Common/Marker.h"
#include "Core/Common/MaterialType.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/FaultStrength.h"
#include "Features/DynamicRupture/Physics/PrakashClifton.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace seissol::dr::friction_law {

/**
 * The linear slip weakening friction laws, once for the host and the device: the hooks of a law for
 * FrictionLawDriver, which the solvers of the host (cpu::LinearSlipWeakeningLaw) and of the device
 * (gpu::LinearSlipWeakeningLaw) run. The specialization `SpecializationT` adapts the strength, the
 * state variable and the resampling of the slip rate (NoSpecialization, TPApprox, and either with
 * PrakashClifton); `PorePressureT` computes the pressure of the pore fluid (NoPorePressure,
 * ThermalPressurization); the damping `DampingT` adds a traction that depends on the slip rate
 * (NonlinearDamping), or none (Undamped).
 *
 * The friction coefficient depends on the slip, which the slip rates at the time points of a step
 * add up to by one of two rules (see FrictionTimeRule). The box rule needs a single run over the
 * time points: the slip rate of a time point holds over its sub-step, and the friction coefficient
 * at the end of a sub-step is the one that the next time point takes. With the collocation rule,
 * whose laws have the specialization Collocation, the slip at a time point depends on the slip
 * rates at all of them. The step then runs over them several times
 * (DRParameters::frictionTimeSweeps), always with the slip rates found last (ctx.slipRates), at
 * first with the one that the step before has ended with. preHook does so for all sweeps but the
 * last one, which is the loop of FrictionLawDriver.
 */
template <typename Cfg, typename SpecializationT, typename PorePressureT, typename DampingT>
class LinearSlipWeakening {
  public:
  using real = Real<Cfg>;

  // the slip rate of a sub-step is the one the friction solve finds at its time point
  static constexpr bool SlipRateAtIntervalEnds = false;
  static constexpr bool CollocatesInTime = SpecializationT::CollocatesInTime;
  static_assert(!CollocatesInTime || !PorePressureT::Active,
                "The pressurization of the pore fluid evolves from one sub-step to the next.");
  static_assert(!PorePressureT::Dilates,
                "The porosity in the steady state grows with the logarithm of the slip rate, which "
                "this law lets go down to zero.");

  static void copySpecificStorageDataToLocal(FrictionLawData<Cfg>* data,
                                             DynamicRupture::Layer& layerData,
                                             seissol::initializer::AllocationPlace place) {
    data->dC = layerData.var<LTSLinearSlipWeakening::DC>(Cfg(), place);
    data->muS = layerData.var<LTSLinearSlipWeakening::MuS>(Cfg(), place);
    data->muD = layerData.var<LTSLinearSlipWeakening::MuD>(Cfg(), place);
    data->cohesion = layerData.var<LTSLinearSlipWeakening::Cohesion>(Cfg(), place);
    data->forcedRuptureTime =
        layerData.var<LTSLinearSlipWeakening::ForcedRuptureTime>(Cfg(), place);
    SpecializationT::copyStorageToLocal(data, layerData, place);
    PorePressureT::copyStorageToLocal(data, layerData, place);
    DampingT::copyStorageToLocal(data, layerData, place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void preHook(FrictionLawContext<Cfg, Type>& ctx) {
    if constexpr (CollocatesInTime) {
      predictSlipRates(ctx);
    }
  }

  /// With the collocation rule: finds the slip rates that the last sweep over the time points
  /// starts from, by all sweeps before it.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void predictSlipRates(FrictionLawContext<Cfg, Type>& ctx) {
    constexpr uint32_t TimeSteps = misc::TimeSteps<Cfg>;
    const auto ltsFace = ctx.ltsFace;
    const auto sweeps = ctx.data->drParameters.timeSweeps;

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.initialSlip[pointIndex] = ctx.data->accumulatedSlipMagnitude[ltsFace][pointIndex];
    });
    takeSlipRate(ctx, 0, ctx.data->slipRateMagnitude[ltsFace], true);
    if (sweeps == 1) {
      return;
    }

    // what the sweeps do not change
    const typename PorePressureT::template StepCoefficients<Type> pressureStep{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> traction1[TimeSteps]{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> traction2[TimeSteps]{};
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> normalStress[TimeSteps]{};
    for (uint32_t timeIndex = 0; timeIndex < TimeSteps; ++timeIndex) {
      evaluateStresses(ctx, timeIndex, ctx.fullUpdateTime + ctx.args->slipTimes[timeIndex]);
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        traction1[timeIndex][pointIndex] =
            ctx.initialStress.traction1[pointIndex] + ctx.faultStresses.traction1[pointIndex];
        traction2[timeIndex][pointIndex] =
            ctx.initialStress.traction2[pointIndex] + ctx.faultStresses.traction2[pointIndex];
        normalStress[timeIndex][pointIndex] = ctx.strengthNormalStress[pointIndex];
      });
    }

    FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = ctx.data->impAndEta[ltsFace];
    FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices =
        ctx.data->impedanceMatrices[ltsFace];
    for (std::uint32_t sweep = 1; sweep < sweeps; ++sweep) {
      // the one at the time point before
      alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> slipRate{};
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        slipRate[pointIndex] = ctx.data->slipRateMagnitude[ltsFace][pointIndex];
      });
      for (uint32_t timeIndex = 0; timeIndex < TimeSteps; ++timeIndex) {
        alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> slip{};
        calcSlip(ctx, timeIndex, slip);
        calcStateVariableHook(ctx, slip, ctx.fullUpdateTime + ctx.args->slipTimes[timeIndex]);
        frictionFunctionHook(ctx, slipRate);
        forEachPoint(ctx, [&](std::uint32_t pointIndex) {
          ctx.normalStressBuffer[pointIndex] = normalStress[timeIndex][pointIndex];
        });
        calcStrengthHook(ctx, timeIndex);
        forEachPoint<!DampingT::Active>(ctx, [&](std::uint32_t pointIndex) {
          PointSolution solution{};
          solvePoint(ctx,
                     impAndEta,
                     impedanceMatrices,
                     pressureStep,
                     pointIndex,
                     traction1[timeIndex][pointIndex],
                     traction2[timeIndex][pointIndex],
                     solution);
          slipRate[pointIndex] = solution.slipRate;
        });
        takeSlipRate(ctx, timeIndex, slipRate, sweep == 1);
      }
    }
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void postHook(FrictionLawContext<Cfg, Type>& /*ctx*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void updateFrictionAndSlip(FrictionLawContext<Cfg, Type>& ctx,
                                                       uint32_t timeIndex) {
    const auto ltsFace = ctx.ltsFace;
    if constexpr (CollocatesInTime) {
      // the friction coefficient at the time point
      alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> slip{};
      calcSlip(ctx, timeIndex, slip);
      calcStateVariableHook(ctx, slip, ctx.fullUpdateTime + ctx.args->slipTimes[timeIndex]);
      frictionFunctionHook(ctx, ctx.data->slipRateMagnitude[ltsFace]);
    }

    // the pressurization of this step of this face
    alignas(pointAlignment<Cfg, Type>()) typename PorePressureT::template StepCoefficients<Type>
        pressureStep{};
    PorePressureT::prepareFluidPressure(ctx, timeIndex, pressureStep);

    // computes the normal stress that the fault strength takes
    calcNormalStress(ctx, pressureStep);
    // computes fault strength, which is the critical value whether active slip exists.
    calcStrengthHook(ctx, timeIndex);
    if (ctx.data->gap != nullptr) {
      // The strength of an open point is its cohesion, as it is under no compression; and of that,
      // only the share that the bond of the two sides has left acts across the gap.
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        ctx.strengthBuffer[pointIndex] *= ctx.cohesionShare[pointIndex];
      });
    }
    // computes resulting slip rates, traction and slip dependent on current friction
    // coefficient and strength
    calcSlipRateAndTraction(ctx, pressureStep, timeIndex);
    SpecializationT::storeStrength(ctx);
    // All of the strength heats the fault, the cohesion included, but not the damping, which stands
    // for the dissipation in the rock beside it.
    PorePressureT::finalizeFluidPressure(
        ctx,
        [&](std::uint32_t pointIndex) {
          return ctx.strengthBuffer[pointIndex] *
                 ctx.data->slipRateMagnitude[ctx.ltsFace][pointIndex];
        },
        [&](std::uint32_t pointIndex) {
          return ctx.data->slipRateMagnitude[ctx.ltsFace][pointIndex];
        },
        timeIndex,
        pressureStep);

    // the slip at the end of the sub-step
    const bool isLast = timeIndex + 1 == misc::TimeSteps<Cfg>;
    if constexpr (CollocatesInTime) {
      takeSlipRate(ctx,
                   timeIndex,
                   ctx.data->slipRateMagnitude[ltsFace],
                   ctx.data->drParameters.timeSweeps == 1);
      calcSlip(ctx,
               isLast ? misc::TimeSteps<Cfg> : timeIndex,
               ctx.data->accumulatedSlipMagnitude[ltsFace]);
    } else {
      integrateSlip(ctx, timeIndex);
    }

    // the friction coefficient there, for the next sub-step; with the collocation rule, which
    // begins every one with a coefficient of its own, only the one that the step leaves
    if (!CollocatesInTime || isLast) {
      real time = ctx.fullUpdateTime;
      for (uint32_t i = 0; i <= timeIndex; ++i) {
        time += ctx.args->deltaT[i];
      }
      if (ctx.data->gap != nullptr) {
        // an opening breaks the contacts of the two sides as slip does
        alignas(pointAlignment<Cfg, Type>()) const PointValues<Cfg, Type> weakening =
            dynamicStressQuantity(ctx);
        calcStateVariableHook(ctx, weakening, time);
      } else {
        calcStateVariableHook(ctx, ctx.data->accumulatedSlipMagnitude[ltsFace], time);
      }
      frictionFunctionHook(ctx, ctx.data->slipRateMagnitude[ltsFace]);
    }
  }

  /// With the collocation rule: takes the slip rate `slipRate` of the time point `timeIndex` into
  /// the slip; and, as a guess, for the time points after it if `forLaterOnes`.
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void takeSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                                              uint32_t timeIndex,
                                              const ValuesT& slipRate,
                                              bool forLaterOnes) {
    SpecializationT::resampleSlipRate(ctx, slipRate, ctx.slipRates[timeIndex]);
    if (forLaterOnes) {
      for (uint32_t later = timeIndex + 1; later < misc::TimeSteps<Cfg>; ++later) {
        forEachPoint(ctx, [&](std::uint32_t pointIndex) {
          ctx.slipRates[later][pointIndex] = ctx.slipRates[timeIndex][pointIndex];
        });
      }
    }
  }

  /// With the collocation rule: the slip `slip` at the time `moment` of
  /// FrictionLawArgs::slipTimes, with the slip rates known so far.
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void
      calcSlip(const FrictionLawContext<Cfg, Type>& ctx, uint32_t moment, ValuesT& slip) {
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> sum = ctx.initialSlip;
    for (uint32_t i = 0; i < misc::TimeSteps<Cfg>; ++i) {
      const real integral = ctx.args->slipIntegrals[moment][i];
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        sum[pointIndex] += integral * ctx.slipRates[i][pointIndex];
      });
    }
    forEachPoint(ctx, [&](std::uint32_t pointIndex) { slip[pointIndex] = sum[pointIndex]; });
  }

  /// The effective normal stress that the strength takes, before the fault slips in the sub-step:
  /// that of the waves and of the stress sources (see computeStrengthNormalStress), less the pore
  /// pressure that the shear zone reaches without slip; negative in compression.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      calcNormalStress(FrictionLawContext<Cfg, Type>& ctx,
                       const PorePressureT::template StepCoefficients<Type>& pressureStep) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.normalStressBuffer[pointIndex] =
          ctx.strengthNormalStress[pointIndex] -
          PorePressureT::fluidPressureOffset(pressureStep, pointIndex, static_cast<real>(0.0));
    });
  }

  /**
   * calculate fault strength (Uphoff eq 2.44) with addition cohesion term.
   * This is the strength at rest: how the slip rate of the sub-step changes the normal stress in an
   * anisotropic medium and the pressure of the pore fluid by the shear heating is resolved exactly
   * in calcSlipRateAndTraction, using the slope filled in below.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void calcStrengthHook(FrictionLawContext<Cfg, Type>& ctx,
                                                  uint32_t timeIndex) {
    const auto deltaT{ctx.args->deltaT[timeIndex]};
    const auto vStar{ctx.data->drParameters.vStar};
    const auto prakashLength{ctx.data->drParameters.prakashLength};
    const auto ltsFace = ctx.ltsFace;

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      auto& strength = ctx.strengthBuffer[pointIndex];

      const real totalNormalStress = ctx.normalStressBuffer[pointIndex];

      strength =
          -ctx.data->cohesion[ltsFace][pointIndex] -
          ctx.data->mu[ltsFace][pointIndex] * std::min(totalNormalStress, static_cast<real>(0.0));

      strength = SpecializationT::strengthHook(ctx,
                                               strength,
                                               ctx.data->slipRateMagnitude[ltsFace][pointIndex],
                                               deltaT,
                                               vStar,
                                               prakashLength,
                                               pointIndex);

      if constexpr (PorePressureT::Active ||
                    model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
        // d(strength) / d(-sigma_eff). Zero while the normal stress is clamped -- note that the
        // clamp is evaluated at the uncorrected normal stress, which is second order in the
        // coupling and only matters right at the opening threshold.
        ctx.strengthSlopeBuffer[pointIndex] =
            (totalNormalStress < 0 ? ctx.data->mu[ltsFace][pointIndex] : static_cast<real>(0.0)) *
            SpecializationT::strengthHookSlope(
                ctx.data->slipRateMagnitude[ltsFace][pointIndex], deltaT, vStar, prakashLength);
      }
    });
  }

  /// What the friction solve finds at a point.
  struct PointSolution {
    real slipRate{};
    /// The traction along the slip. `divisor` is its magnitude where the fault slips, which the
    /// strength, the damping and the radiated waves take up together.
    real traction1{};
    real traction2{};
    real divisor{};
    /// the strength at the slip rate
    real strength{};
  };

  /**
   * Solves for the slip rate of the point `pointIndex` under the tractions `totalTraction1` and
   * `totalTraction2`, with the strength at rest (ctx.strengthBuffer) and how the slip changes it.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static void
      solvePoint(const FrictionLawContext<Cfg, Type>& ctx,
                 const ImpedancesAndEta<Cfg>& impAndEta,
                 const ImpedanceMatrices<Cfg>& impedanceMatrices,
                 const PorePressureT::template StepCoefficients<Type>& pressureStep,
                 std::uint32_t pointIndex,
                 real totalTraction1,
                 real totalTraction2,
                 PointSolution& solution) {
    // calculate absolute value of stress in Y and Z direction
    const real absoluteTraction = misc::magnitude(totalTraction1, totalTraction2);

    if constexpr (PorePressureT::Active || DampingT::Active ||
                  model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
      std::conditional_t<PorePressureT::Active, PressurizedStrength<real>, FaultStrength<real>>
          strength{};
      strength.atRest = ctx.strengthBuffer[pointIndex];
      strength.slope = ctx.strengthSlopeBuffer[pointIndex];
      if constexpr (PorePressureT::Active) {
        strength.pressurization = -PorePressureT::fluidPressureSlope(pressureStep, pointIndex);
        strength.floor = strength.atRest + strength.slope * ctx.normalStressBuffer[pointIndex];
      }
      common::SlipRateSolution<Cfg> slip{};
      common::solveSlipRate<Cfg>(impAndEta,
                                 impedanceMatrices,
                                 totalTraction1,
                                 totalTraction2,
                                 absoluteTraction,
                                 strength,
                                 DampingT::at(ctx, pointIndex),
                                 slip);
      solution.slipRate = slip.slipRate;
      solution.traction1 = slip.direction1 * slip.projectedTraction;
      solution.traction2 = slip.direction2 * slip.projectedTraction;
      solution.divisor = (PorePressureT::Active || DampingT::Active)
                             ? slip.projectedTraction
                             : strength.atRest + slip.etaEff * slip.slipRate;
      solution.strength = slip.strength;
    } else {
      const real strength = ctx.strengthBuffer[pointIndex];
      const real eta = common::projectEta<Cfg>(
          impAndEta, impedanceMatrices, totalTraction1, totalTraction2, absoluteTraction);
      const real invEta = common::projectInvEta<Cfg>(
          impAndEta, impedanceMatrices, totalTraction1, totalTraction2, absoluteTraction);
      solution.slipRate = std::max(static_cast<real>(0.0), (absoluteTraction - strength) * invEta);
      solution.traction1 = totalTraction1;
      solution.traction2 = totalTraction2;
      solution.divisor = strength + eta * solution.slipRate;
      solution.strength = strength;
    }
    // A fault without strength that carries no traction does not slip, and its divisor is zero.
    solution.divisor = std::max(solution.divisor, std::numeric_limits<real>::min());
  }

  /**
   *  compute the slip rate and the traction from the fault strength, the damping and fault stresses
   *  also updates the directional slip1 and slip2, and the strength to the one at the slip rate
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      calcSlipRateAndTraction(FrictionLawContext<Cfg, Type>& ctx,
                              const PorePressureT::template StepCoefficients<Type>& pressureStep,
                              uint32_t timeIndex) {
    // how long the slip rate counts
    const auto duration{CollocatesInTime ? ctx.args->timeWeights[timeIndex]
                                         : ctx.args->deltaT[timeIndex]};
    const auto ltsFace = ctx.ltsFace;
    FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = ctx.data->impAndEta[ltsFace];
    FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices =
        ctx.data->impedanceMatrices[ltsFace];

    // the damped solve iterates point by point
    forEachPoint<!DampingT::Active>(ctx, [&](std::uint32_t pointIndex) {
      PointSolution solution{};
      solvePoint(ctx,
                 impAndEta,
                 impedanceMatrices,
                 pressureStep,
                 pointIndex,
                 ctx.initialStress.traction1[pointIndex] + ctx.faultStresses.traction1[pointIndex],
                 ctx.initialStress.traction2[pointIndex] + ctx.faultStresses.traction2[pointIndex],
                 solution);
      ctx.strengthBuffer[pointIndex] = solution.strength;

      // calculate slip rates
      ctx.data->slipRateMagnitude[ltsFace][pointIndex] = solution.slipRate;
      ctx.data->slipRate1[ltsFace][pointIndex] =
          solution.slipRate * solution.traction1 / solution.divisor;
      ctx.data->slipRate2[ltsFace][pointIndex] =
          solution.slipRate * solution.traction2 / solution.divisor;

      const auto [tU1, tU2] = common::matmulEta<Cfg>(impAndEta,
                                                     impedanceMatrices,
                                                     ctx.data->slipRate1[ltsFace][pointIndex],
                                                     ctx.data->slipRate2[ltsFace][pointIndex]);

      const auto tUN = common::matmulEtaNormal<Cfg>(impAndEta,
                                                    impedanceMatrices,
                                                    ctx.data->slipRate1[ltsFace][pointIndex],
                                                    ctx.data->slipRate2[ltsFace][pointIndex]);

      // calculate traction
      // the normal stress written here is the *dynamic* normal traction, i.e. in the same space as
      // faultStresses/qInterpolated -- unlike the effective normal stress used for the strength,
      // it carries neither the initial stress nor the min(., 0) clamp.
      ctx.tractionResults.normalStress[pointIndex] =
          ctx.faultStresses.normalStress[pointIndex] - tUN;
      ctx.tractionResults.traction1[pointIndex] = ctx.faultStresses.traction1[pointIndex] - tU1;
      ctx.tractionResults.traction2[pointIndex] = ctx.faultStresses.traction2[pointIndex] - tU2;
      ctx.data->traction1[ltsFace][pointIndex] = ctx.tractionResults.traction1[pointIndex];
      ctx.data->traction2[ltsFace][pointIndex] = ctx.tractionResults.traction2[pointIndex];

      // update directional slip
      ctx.data->slip1[ltsFace][pointIndex] += ctx.data->slipRate1[ltsFace][pointIndex] * duration;
      ctx.data->slip2[ltsFace][pointIndex] += ctx.data->slipRate2[ltsFace][pointIndex] * duration;
    });
  }

  /// With the box rule: adds the slip of the sub-step, over which the slip rate is the one that the
  /// friction solve has found at its time point.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void integrateSlip(FrictionLawContext<Cfg, Type>& ctx,
                                               uint32_t timeIndex) {
    const auto deltaT{ctx.args->deltaT[timeIndex]};
    const auto ltsFace = ctx.ltsFace;

    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> resampledSlipRate{};
    SpecializationT::resampleSlipRate(ctx, ctx.data->slipRateMagnitude[ltsFace], resampledSlipRate);

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const auto update = resampledSlipRate[pointIndex] * deltaT;
      ctx.data->accumulatedSlipMagnitude[ltsFace][pointIndex] += update;
    });
  }

  /**
   * the state variable of the law: the slip `slip`, divided by the critical distance; the forced
   * rupture weakens the fault at the time `time` as well
   */
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void
      calcStateVariableHook(FrictionLawContext<Cfg, Type>& ctx, const ValuesT& slip, real time) {
    const auto riseTime{ctx.data->drParameters.forcedRuptureRiseTime};
    const auto tpProxyExponent{ctx.data->drParameters.tpProxyExponent};
    const auto ltsFace = ctx.ltsFace;

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      auto& stateVariable = ctx.stateVariableBuffer[pointIndex];
      const real forcedRuptureTime = ctx.data->forcedRuptureTime[ltsFace][pointIndex];

      // Actually slip is already the stateVariable for this FL, but to simplify the next equations
      // we divide it here by the critical distance.
      stateVariable = SpecializationT::stateVariableHook(
          slip[pointIndex], ctx.data->dC[ltsFace][pointIndex], tpProxyExponent);

      stateVariable =
          std::max(stateVariable, common::forcedRupture(time, forcedRuptureTime, riseTime));
    });
  }

  /**
   * evaluate friction law: updated mu -> friction law
   * for example see Carsten Uphoff's thesis: Eq. 2.45
   * The fault heals where the slip rate, `slipRate` at last, has fallen below the threshold.
   */
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void frictionFunctionHook(FrictionLawContext<Cfg, Type>& ctx,
                                                      const ValuesT& slipRate) {
    const auto healingThreshold{ctx.data->drParameters.healingThreshold};
    const auto ltsFace = ctx.ltsFace;

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real stateVariable = ctx.stateVariableBuffer[pointIndex];
      const real muS = ctx.data->muS[ltsFace][pointIndex];
      const real muD = ctx.data->muD[ltsFace][pointIndex];
      const real peakSlipRate = ctx.data->peakSlipRate[ltsFace][pointIndex];

      // instantaneous healing
      const bool healed =
          peakSlipRate > healingThreshold && slipRate[pointIndex] < healingThreshold;
      ctx.data->mu[ltsFace][pointIndex] = healed ? muS : muS - (muS - muD) * stateVariable;
      ctx.stateVariableBuffer[pointIndex] = healed ? static_cast<real>(0.0) : stateVariable;
    });
  }

  //! the slip, whose reaching d_c is the dynamic stress time; with the opening, if there is one
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static PointValues<Cfg, Type>
      dynamicStressQuantity(FrictionLawContext<Cfg, Type>& ctx) {
    PointValues<Cfg, Type> slip{};
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      slip[pointIndex] = ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][pointIndex];
    });
    if (ctx.data->opening != nullptr) {
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        slip[pointIndex] += ctx.data->opening[ctx.ltsFace][pointIndex];
      });
    }
    return slip;
  }

  /*
   * output time when shear stress is equal to the dynamic stress after rupture arrived: when the
   * slip reaches d_c, interpolated over the interval the sub-step integrates the slip over (see
   * common::crossingTime)
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void saveDynamicStressOutput(FrictionLawContext<Cfg, Type>& ctx,
                                                         const PointValues<Cfg, Type>& previousSlip,
                                                         const common::SubStepTimes<Cfg>& times) {
    const auto ltsFace = ctx.ltsFace;
    alignas(pointAlignment<Cfg, Type>()) const PointValues<Cfg, Type> currentSlip =
        dynamicStressQuantity(ctx);

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real slip = std::fabs(currentSlip[pointIndex]);
      const real dC = ctx.data->dC[ltsFace][pointIndex];
      if (ctx.data->dynStressTimePending[ltsFace][pointIndex] && slip >= dC) {
        ctx.data->dynStressTime[ltsFace][pointIndex] = common::crossingTime<Cfg>(
            std::fabs(previousSlip[pointIndex]), slip, dC, times.start, times.end);
        ctx.data->dynStressTimePending[ltsFace][pointIndex] = false;
      }
    });
  }
};

/**
 * The linear slip weakening law itself: the slip rate is resampled into the polynomial space of
 * the unknowns, so that the slip it integrates to lies there as well (unless the parameters turn
 * that off, see StateResampling).
 */
template <typename Cfg>
class NoSpecialization {
  public:
  using real = Real<Cfg>;

  /// whether the law takes the slip rate as a polynomial in time (see Collocation)
  static constexpr bool CollocatesInTime = false;

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}

  /**
   * Resamples the slip rate, such that the state increment (slip) lies in the same polynomial space
   * as the degrees of freedom: the resample matrix first projects the slip rate on the
   * two-dimensional basis on the reference triangle with degree less or equal than
   * ConvergenceOrder - 1, and then evaluates the polynomial at the quadrature points. With
   * stateresampling = 'none', the slip rate stays as it is.
   */
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void resampleSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                                                  const ValuesT& slipRateMagnitude,
                                                  PointValues<Cfg, Type>& resampledSlipRate) {
    if (ctx.data->drParameters.resampleState) {
      resample(ctx, slipRateMagnitude, resampledSlipRate);
    } else {
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        resampledSlipRate[pointIndex] = slipRateMagnitude[pointIndex];
      });
    }
  }

  SEISSOL_HOSTDEVICE static real
      stateVariableHook(real localAccumulatedSlip, real localDc, real /*tpProxyExponent*/) {
    return std::min(std::fabs(localAccumulatedSlip) / localDc, static_cast<real>(1.0));
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real strengthHook(FrictionLawContext<Cfg, Type>& /*ctx*/,
                                              real strength,
                                              real /*localSlipRate*/,
                                              real /*deltaT*/,
                                              real /*vStar*/,
                                              real /*prakashLength*/,
                                              std::uint32_t /*pointIndex*/) {
    return strength;
  }

  /// what the next sub-step needs of the strength at the slip rate of this one (ctx.strengthBuffer)
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void storeStrength(FrictionLawContext<Cfg, Type>& /*ctx*/) {}

  /**
   * d(strengthHook output) / d(its faultStrength argument).
   *
   * Only needed where the fault strength depends on the slip rate of the sub-step, through the
   * normal stress (the anisotropic normal/shear coupling) or the pressure of the pore fluid (the
   * thermal pressurization). Has to be evaluated with the same localSlipRate and deltaT as the
   * corresponding strengthHook call.
   */
  SEISSOL_HOSTDEVICE static real strengthHookSlope(real /*localSlipRate*/,
                                                   real /*deltaT*/,
                                                   real /*vStar*/,
                                                   real /*prakashLength*/) {
    return static_cast<real>(1.0);
  }
};

/**
 * The proxy of the thermal pressurization by slip weakening (Herrera et al., 2024): the friction
 * coefficient falls from \f$ \mu_s \f$ towards \f$ \mu_d \f$ with
 * \f$ (1 + S / D_c)^{-\alpha} \f$ for the slip S; \f$ \alpha \f$ is
 * DRParameters::tpProxyExponent.
 */
template <typename Cfg>
class TPApprox {
  public:
  using real = Real<Cfg>;

  static constexpr bool CollocatesInTime = false;

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}

  /**
   * The slip rate as it is, not resampled
   */
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void resampleSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                                                  const ValuesT& slipRateMagnitude,
                                                  PointValues<Cfg, Type>& resampledSlipRate) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      resampledSlipRate[pointIndex] = slipRateMagnitude[pointIndex];
    });
  }

  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      stateVariableHook(real localAccumulatedSlip, real localDc, real tpProxyExponent) {
    const real factor = (static_cast<real>(1.0) + std::fabs(localAccumulatedSlip) / localDc);
    // 1 - factor^(-tpProxyExponent)
    return -vmath::expm1(-tpProxyExponent * vmath::log(factor));
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static real strengthHook(FrictionLawContext<Cfg, Type>& /*ctx*/,
                                              real strength,
                                              real /*localSlipRate*/,
                                              real /*deltaT*/,
                                              real /*vStar*/,
                                              real /*prakashLength*/,
                                              std::uint32_t /*pointIndex*/) {
    return strength;
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void storeStrength(FrictionLawContext<Cfg, Type>& /*ctx*/) {}

  /**
   * See NoSpecialization::strengthHookSlope.
   */
  SEISSOL_HOSTDEVICE static real strengthHookSlope(real /*localSlipRate*/,
                                                   real /*deltaT*/,
                                                   real /*vStar*/,
                                                   real /*prakashLength*/) {
    return static_cast<real>(1.0);
  }
};

/**
 * The specialization `SpecializationT` with the regularization after Prakash and Clifton (see
 * prakash_clifton), for faults between two media. The regularized quantity is the strength, a state
 * of the fault: it relaxes towards the strength of the slip weakening law in the course of a
 * sub-step. The latter is the one under the normal stress and the pressure of the pore fluid that
 * the slip rate of the sub-step leaves, so the state is stored once that is known.
 */
template <typename Cfg, typename SpecializationT>
class PrakashClifton : public SpecializationT {
  public:
  using real = Real<Cfg>;

  static_assert(!SpecializationT::CollocatesInTime,
                "The regularized strength evolves from one sub-step to the next.");

  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    SpecializationT::copyStorageToLocal(data, layerData, place);
    data->regularizedStrength =
        layerData.var<LTSLinearSlipWeakeningBimaterial::RegularizedStrength>(Cfg(), place);
  }

  /*
   * Resampling of the sliprate introduces artificial oscillations into the solution, if we use it
   * together with Prakash-Clifton regularization, so for the regularized laws, we replace the
   * resampling with a simple copy.
   */
  template <common::RangeType Type, typename ValuesT>
  SEISSOL_HOSTDEVICE static void resampleSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                                                  const ValuesT& slipRateMagnitude,
                                                  PointValues<Cfg, Type>& resampledSlipRate) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      resampledSlipRate[pointIndex] = slipRateMagnitude[pointIndex];
    });
  }

  /// modify strength according to Prakash-Clifton
  /// see e.g.: Pelties - Verification of an ADER-DG method for complex dynamic rupture problems
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      strengthHook(FrictionLawContext<Cfg, Type>& ctx,
                   real faultStrength,
                   real localSlipRate,
                   real deltaT,
                   real vStar,
                   real prakashLength,
                   std::uint32_t pointIndex) {
    const real share = prakash_clifton::relaxedShare(localSlipRate, deltaT, vStar, prakashLength);
    return prakash_clifton::relax(
        ctx.data->regularizedStrength[ctx.ltsFace][pointIndex], faultStrength, share);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void storeStrength(FrictionLawContext<Cfg, Type>& ctx) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->regularizedStrength[ctx.ltsFace][pointIndex] = ctx.strengthBuffer[pointIndex];
    });
  }

  /**
   * See NoSpecialization::strengthHookSlope. The Prakash-Clifton regularization low-passes the
   * strength, so only a share of a change in faultStrength arrives instantaneously.
   * regularizedStrength carries the previous step and does not depend on the current normal
   * stress, hence it drops out of the derivative.
   */
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      strengthHookSlope(real localSlipRate, real deltaT, real vStar, real prakashLength) {
    return prakash_clifton::relaxedShare(localSlipRate, deltaT, vStar, prakashLength);
  }
};

/// linear slip weakening with a regularized strength
template <typename Cfg>
using BiMaterialFault = PrakashClifton<Cfg, NoSpecialization<Cfg>>;

/// the proxy of the thermal pressurization with a regularized strength
template <typename Cfg>
using RegularizedTPApprox = PrakashClifton<Cfg, TPApprox<Cfg>>;

/**
 * The specialization `SpecializationT` in a law that takes the slip rate of a time step as a
 * polynomial in time (FrictionTimeRule::Collocation; see LinearSlipWeakening). It is a type of its
 * own, so that the laws with the box rule do without all of it. The strength has to depend on the
 * slip alone: not with PrakashClifton, where it evolves from one sub-step to the next.
 */
template <typename SpecializationT>
class Collocation : public SpecializationT {
  public:
  static constexpr bool CollocatesInTime = true;
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_LINEARSLIPWEAKENING_H_
