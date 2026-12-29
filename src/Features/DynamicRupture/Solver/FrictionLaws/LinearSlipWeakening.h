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
 * state variable and the resampling of the slip rate (NoSpecialization, BiMaterialFault, TPApprox);
 * the thermal pressurization `TPMethod` supplies the pressure of the pore fluid (NoTP,
 * ThermalPressurization); the damping `DampingT` adds a traction that depends on the slip rate
 * (NonlinearDamping), or none (Undamped).
 */
template <typename Cfg, typename SpecializationT, typename TPMethod, typename DampingT>
class LinearSlipWeakening {
  public:
  using real = Real<Cfg>;

  // the slip rate of a sub-step is the one the friction solve finds at its time point
  static constexpr bool SlipRateAtIntervalEnds = false;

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
    TPMethod::copyStorageToLocal(data, layerData, place);
    DampingT::copyStorageToLocal(data, layerData, place);
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void preHook(FrictionLawContext<Cfg, Type>& /*ctx*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void postHook(FrictionLawContext<Cfg, Type>& /*ctx*/) {}

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void updateFrictionAndSlip(FrictionLawContext<Cfg, Type>& ctx,
                                                       uint32_t timeIndex) {
    // the pressurization of this step of this face
    alignas(pointAlignment<Cfg, Type>()) typename TPMethod::template StepCoefficients<Type>
        tpStep{};
    TPMethod::prepareFluidPressure(ctx, timeIndex, tpStep);

    // computes the normal stress that the fault strength takes
    calcNormalStress(ctx, tpStep);
    // computes fault strength, which is the critical value whether active slip exists.
    calcStrengthHook(ctx, timeIndex);
    // computes resulting slip rates, traction and slip dependent on current friction
    // coefficient and strength
    calcSlipRateAndTraction(ctx, tpStep, timeIndex);
    SpecializationT::storeStrength(ctx);
    // All of the strength heats the fault, the cohesion included, but not the damping, which stands
    // for the dissipation in the rock beside it.
    TPMethod::finalizeFluidPressure(
        ctx,
        [&](std::uint32_t pointIndex) {
          return ctx.strengthBuffer[pointIndex] *
                 ctx.data->slipRateMagnitude[ctx.ltsFace][pointIndex];
        },
        timeIndex,
        tpStep);
    // integrate state variable in time
    calcStateVariableHook(ctx, timeIndex);
    // compute friction coefficient based on state variable and slip
    frictionFunctionHook(ctx);
  }

  /**
   * Whether the strength takes what the waves change of the effective normal stress as its average
   * over the face (lsw_averageNormalStress) instead of the value at the point.
   *
   * On a fault in an unstructured mesh, the cells on the two sides of a face are no mirror images
   * of each other. Their polynomials represent the near field of the slip differently, so that the
   * normal stress on the fault has a spurious part on the scale of the faces, even where slip does
   * not change it in the continuum. A strength in proportion to the normal stress at the point
   * feeds that part back into the slip, and lets it grow with the slip if the friction is high
   * enough. The average over the face cuts this loop.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static bool averagesNormalStress(const FrictionLawContext<Cfg, Type>& ctx) {
    return CanAverageNormalStress<Cfg> && ctx.data->drParameters.isNormalStressAveraged;
  }

  /**
   * The effective normal stress that the strength takes, before the fault slips in the sub-step;
   * negative in compression. See averagesNormalStress for the part of it that the waves bring.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      calcNormalStress(FrictionLawContext<Cfg, Type>& ctx,
                       const TPMethod::template StepCoefficients<Type>& tpStep) {
    if (averagesNormalStress(ctx)) {
      alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> ofWaves{};
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        ofWaves[pointIndex] = ctx.faultStresses.normalStress[pointIndex] +
                              ctx.faultStresses.fluidPressure[pointIndex];
      });
      alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> average{};
      averageOverFace(ctx, ofWaves, average);
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        ctx.normalStressBuffer[pointIndex] = ctx.initialStress.normalStress[pointIndex] +
                                             ctx.initialStress.fluidPressure[pointIndex] +
                                             average[pointIndex] -
                                             TPMethod::fluidPressureOffset(tpStep, pointIndex);
      });
    } else {
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        ctx.normalStressBuffer[pointIndex] = ctx.initialStress.normalStress[pointIndex] +
                                             ctx.faultStresses.normalStress[pointIndex] +
                                             ctx.initialStress.fluidPressure[pointIndex] +
                                             ctx.faultStresses.fluidPressure[pointIndex] -
                                             TPMethod::fluidPressureOffset(tpStep, pointIndex);
      });
    }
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

      if constexpr (TPMethod::Active ||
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

  /**
   *  compute the slip rate and the traction from the fault strength, the damping and fault stresses
   *  also updates the directional slip1 and slip2, and the strength to the one at the slip rate
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      calcSlipRateAndTraction(FrictionLawContext<Cfg, Type>& ctx,
                              const TPMethod::template StepCoefficients<Type>& tpStep,
                              uint32_t timeIndex) {
    const auto deltaT{ctx.args->deltaT[timeIndex]};
    const auto ltsFace = ctx.ltsFace;
    FaceValue<Type, ImpedancesAndEta<Cfg>> impAndEta = ctx.data->impAndEta[ltsFace];
    FaceValue<Type, ImpedanceMatrices<Cfg>> impedanceMatrices =
        ctx.data->impedanceMatrices[ltsFace];

    // the damped solve iterates point by point
    forEachPoint<!DampingT::Active>(ctx, [&](std::uint32_t pointIndex) {
      // calculate absolute value of stress in Y and Z direction
      const real totalTraction1 =
          ctx.initialStress.traction1[pointIndex] + ctx.faultStresses.traction1[pointIndex];
      const real totalTraction2 =
          ctx.initialStress.traction2[pointIndex] + ctx.faultStresses.traction2[pointIndex];
      const real absoluteTraction = misc::magnitude(totalTraction1, totalTraction2);
      const real strength = ctx.strengthBuffer[pointIndex];

      // the slip rate, and the traction along the slip; `divisor` is its magnitude where the fault
      // slips, which the strength, the damping and the radiated waves take up together
      real slipRateMagnitude{};
      real dirTraction1{};
      real dirTraction2{};
      real divisor{};

      if constexpr (TPMethod::Active || DampingT::Active ||
                    model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
        std::conditional_t<TPMethod::Active, PressurizedStrength<real>, FaultStrength<real>>
            strength{};
        strength.atRest = ctx.strengthBuffer[pointIndex];
        strength.slope = ctx.strengthSlopeBuffer[pointIndex];
        if constexpr (TPMethod::Active) {
          strength.pressurization = -TPMethod::fluidPressureSlope(tpStep, pointIndex);
          strength.floor = strength.atRest + strength.slope * ctx.normalStressBuffer[pointIndex];
        }
        common::SlipRateSolution<Cfg> solution{};
        common::solveSlipRate<Cfg>(impAndEta,
                                   impedanceMatrices,
                                   totalTraction1,
                                   totalTraction2,
                                   absoluteTraction,
                                   strength,
                                   DampingT::at(ctx, pointIndex),
                                   solution);
        slipRateMagnitude = solution.slipRate;
        dirTraction1 = solution.direction1 * solution.projectedTraction;
        dirTraction2 = solution.direction2 * solution.projectedTraction;
        divisor = (TPMethod::Active || DampingT::Active)
                      ? solution.projectedTraction
                      : strength.atRest + solution.etaEff * slipRateMagnitude;
        ctx.strengthBuffer[pointIndex] = solution.strength;
      } else {
        const real strength = ctx.strengthBuffer[pointIndex];
        const real eta = common::projectEta<Cfg>(
            impAndEta, impedanceMatrices, totalTraction1, totalTraction2, absoluteTraction);
        const real invEta = common::projectInvEta<Cfg>(
            impAndEta, impedanceMatrices, totalTraction1, totalTraction2, absoluteTraction);
        slipRateMagnitude =
            std::max(static_cast<real>(0.0), (absoluteTraction - strength) * invEta);
        dirTraction1 = totalTraction1;
        dirTraction2 = totalTraction2;
        divisor = strength + eta * slipRateMagnitude;
      }
      // A fault without strength that carries no traction does not slip, and its divisor is zero.
      divisor = std::max(divisor, std::numeric_limits<real>::min());

      // calculate slip rates
      ctx.data->slipRateMagnitude[ltsFace][pointIndex] = slipRateMagnitude;
      ctx.data->slipRate1[ltsFace][pointIndex] = slipRateMagnitude * dirTraction1 / divisor;
      ctx.data->slipRate2[ltsFace][pointIndex] = slipRateMagnitude * dirTraction2 / divisor;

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
      ctx.data->slip1[ltsFace][pointIndex] += ctx.data->slipRate1[ltsFace][pointIndex] * deltaT;
      ctx.data->slip2[ltsFace][pointIndex] += ctx.data->slipRate2[ltsFace][pointIndex] * deltaT;
    });
  }

  /**
   * integrates the slip rate in time to the slip, which is the state variable of the law (divided
   * by the critical distance), and lets the forced rupture time weaken the fault as well
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void calcStateVariableHook(FrictionLawContext<Cfg, Type>& ctx,
                                                       uint32_t timeIndex) {
    const auto deltaT{ctx.args->deltaT[timeIndex]};
    const auto riseTime{ctx.data->drParameters.forcedRuptureRiseTime};
    const auto tpProxyExponent{ctx.data->drParameters.tpProxyExponent};
    const auto ltsFace = ctx.ltsFace;

    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> resampledSlipRate{};
    SpecializationT::resampleSlipRate(ctx, ctx.data->slipRateMagnitude[ltsFace], resampledSlipRate);

    real time = ctx.fullUpdateTime;
    for (uint32_t i = 0; i <= timeIndex; ++i) {
      time += ctx.args->deltaT[i];
    }

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      auto& stateVariable = ctx.stateVariableBuffer[pointIndex];
      const real forcedRuptureTime = ctx.data->forcedRuptureTime[ltsFace][pointIndex];

      // integrate slip rate to get slip = state variable
      const auto update = resampledSlipRate[pointIndex] * deltaT;
      ctx.data->accumulatedSlipMagnitude[ltsFace][pointIndex] += update;

      // Actually slip is already the stateVariable for this FL, but to simplify the next equations
      // we divide it here by the critical distance.
      stateVariable = SpecializationT::stateVariableHook(
          ctx.data->accumulatedSlipMagnitude[ltsFace][pointIndex],
          ctx.data->dC[ltsFace][pointIndex],
          tpProxyExponent);

      // Forced rupture time
      real f2 = 0.0;
      if (riseTime == 0) {
        // avoid branching
        // if time > forcedRuptureTime, then f2 = 1.0, else f2 = 0.0
        f2 = static_cast<real>(time >= forcedRuptureTime);
      } else {
        f2 = misc::clamp(
            (time - forcedRuptureTime) / riseTime, static_cast<real>(0.0), static_cast<real>(1.0));
      }
      stateVariable = std::max(stateVariable, f2);
    });
  }

  /**
   * evaluate friction law: updated mu -> friction law
   * for example see Carsten Uphoff's thesis: Eq. 2.45
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void frictionFunctionHook(FrictionLawContext<Cfg, Type>& ctx) {
    const auto healingThreshold{ctx.data->drParameters.healingThreshold};
    const auto ltsFace = ctx.ltsFace;

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real stateVariable = ctx.stateVariableBuffer[pointIndex];
      const real muS = ctx.data->muS[ltsFace][pointIndex];
      const real muD = ctx.data->muD[ltsFace][pointIndex];
      const real peakSlipRate = ctx.data->peakSlipRate[ltsFace][pointIndex];
      const real slipRateMagnitude = ctx.data->slipRateMagnitude[ltsFace][pointIndex];

      // instantaneous healing
      const bool healed = peakSlipRate > healingThreshold && slipRateMagnitude < healingThreshold;
      ctx.data->mu[ltsFace][pointIndex] = healed ? muS : muS - (muS - muD) * stateVariable;
      ctx.stateVariableBuffer[pointIndex] = healed ? static_cast<real>(0.0) : stateVariable;
    });
  }

  //! the slip, whose reaching d_c is the dynamic stress time
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static PointValues<Cfg, Type>
      dynamicStressQuantity(FrictionLawContext<Cfg, Type>& ctx) {
    PointValues<Cfg, Type> slip{};
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      slip[pointIndex] = ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][pointIndex];
    });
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

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real slip = std::fabs(ctx.data->accumulatedSlipMagnitude[ltsFace][pointIndex]);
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
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      resampleSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                       const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints<Cfg>],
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
 * Law for bimaterial faults, implements strength regularization (according to Prakash-Clifton)
 *
 * The regularized strength is a state of the fault: it relaxes towards the strength of the slip
 * weakening law in the course of a sub-step. The latter is the one under the normal stress and the
 * pressure of the pore fluid that the slip rate of the sub-step leaves, so the state is stored once
 * that is known.
 */
template <typename Cfg>
class BiMaterialFault {
  public:
  using real = Real<Cfg>;

  static void copyStorageToLocal(FrictionLawData<Cfg>* data,
                                 DynamicRupture::Layer& layerData,
                                 seissol::initializer::AllocationPlace place) {
    data->regularizedStrength =
        layerData.var<LTSLinearSlipWeakeningBimaterial::RegularizedStrength>(Cfg(), place);
  }

  /*
   * Resampling of the sliprate introduces artificial oscillations into the solution, if we use it
   * together with Prakash-Clifton regularization, so for the BiMaterialFault specialization, we
   * replace the resampling with a simple copy.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      resampleSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                       const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints<Cfg>],
                       PointValues<Cfg, Type>& resampledSlipRate) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      resampledSlipRate[pointIndex] = slipRateMagnitude[pointIndex];
    });
  }

  SEISSOL_HOSTDEVICE static real
      stateVariableHook(real localAccumulatedSlip, real localDc, real /*tpProxyExponent*/) {
    return std::min(std::fabs(localAccumulatedSlip) / localDc, static_cast<real>(1.0));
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
    const auto expval =
        -(std::max(static_cast<real>(0.0), localSlipRate) + vStar) * deltaT / prakashLength;
    const real exp1mterm = -vmath::expm1(expval);

    // the relaxation towards faultStrength with expm1 alone, which keeps faultStrength as its exact
    // fixed point in any precision (see FastVelocityWeakeningLaw::stateVariableAt)
    const real regularizedStrength = ctx.data->regularizedStrength[ctx.ltsFace][pointIndex];
    return regularizedStrength + (faultStrength - regularizedStrength) * exp1mterm;
  }

  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void storeStrength(FrictionLawContext<Cfg, Type>& ctx) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->regularizedStrength[ctx.ltsFace][pointIndex] = ctx.strengthBuffer[pointIndex];
    });
  }

  /**
   * See NoSpecialization::strengthHookSlope. The Prakash-Clifton regularization low-passes the
   * strength, so only the fraction exp1mterm of a change in faultStrength arrives instantaneously.
   * regularizedStrength carries the previous step and does not depend on the current normal
   * stress, hence it drops out of the derivative.
   */
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static real
      strengthHookSlope(real localSlipRate, real deltaT, real vStar, real prakashLength) {
    const auto expval =
        -(std::max(static_cast<real>(0.0), localSlipRate) + vStar) * deltaT / prakashLength;
    return -vmath::expm1(expval);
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

  static void copyStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                 DynamicRupture::Layer& /*layerData*/,
                                 seissol::initializer::AllocationPlace /*place*/) {}

  /**
   * The slip rate as it is, not resampled
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void
      resampleSlipRate(FrictionLawContext<Cfg, Type>& ctx,
                       const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints<Cfg>],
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

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_LINEARSLIPWEAKENING_H_
