// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_LINEARSLIPWEAKENING_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_LINEARSLIPWEAKENING_H_

#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/GpuImpl/BaseFrictionSolver.h"
#include "DynamicRupture/FrictionLaws/GpuImpl/FrictionSolverInterface.h"
#include "Memory/Descriptor/DynamicRupture.h"

#include <algorithm>
#include <limits>

namespace seissol::dr::friction_law::gpu {

/**
 * Abstract Class implementing the general structure of linear slip weakening friction laws.
 * specific implementation is done by overriding and implementing the hook functions (via CRTP).
 */
template <typename Cfg, typename Derived>
class LinearSlipWeakeningBase
    : public BaseFrictionSolver<Cfg, LinearSlipWeakeningBase<Cfg, Derived>> {
  private:
  // only the CRTP subclass `Derived` constructs this base
  explicit LinearSlipWeakeningBase(const FrictionLawParameters<Real<Cfg>>& drParameters)
      : BaseFrictionSolver<Cfg, LinearSlipWeakeningBase<Cfg, Derived>>(drParameters) {}
  friend Derived;

  public:
  using real = Real<Cfg>;

  // the slip rate of a sub-step is the one the friction solve finds at its time point
  static constexpr bool SlipRateAtIntervalEnds = false;

  static void copySpecificStorageDataToLocal(FrictionLawData<Cfg>* data,
                                             DynamicRupture::Layer& layerData) {
    Derived::copySpecificStorageDataToLocal(data, layerData);
  }

  SEISSOL_DEVICE static void updateFrictionAndSlip(FrictionLawContext<Cfg>& __restrict ctx,
                                                   uint32_t timeIndex) {
    // computes fault strength, which is the critical value whether active slip exists.
    Derived::calcStrengthHook(ctx, timeIndex);
    // computes resulting slip rates, traction and slip dependent on current friction
    // coefficient and strength
    calcSlipRateAndTraction(ctx, timeIndex);
    Derived::storeStrength(ctx);
    Derived::calcStateVariableHook(ctx, timeIndex);
    frictionFunctionHook(ctx);
  }

  /**
   *  compute the slip rate and the traction from the fault strength and fault stresses
   *  also updates the directional slip1 and slip2, and the strength to the one at the slip rate
   */
  SEISSOL_DEVICE static void calcSlipRateAndTraction(FrictionLawContext<Cfg>& __restrict ctx,
                                                     uint32_t timeIndex) {
    const auto deltaT{ctx.args->deltaT[timeIndex]};

    const auto& faultStresses = ctx.faultStresses;
    auto& tractionResults = ctx.tractionResults;
    const real strengthAtRest = ctx.strengthBuffer;

    // calculate absolute value of stress in Y and Z direction
    const real totalStress1 = ctx.initialStress.traction1 + faultStresses.traction1;
    const real totalStress2 = ctx.initialStress.traction2 + faultStresses.traction2;
    const real absoluteShearStress = misc::magnitude(totalStress1, totalStress2);

    const auto [eta, invEta] = common::projectEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                                       ctx.data->impedanceMatrices[ctx.ltsFace],
                                                       totalStress1,
                                                       totalStress2,
                                                       absoluteShearStress);

    // the direction along which the slip rate is decomposed further down; scaled such that
    // dividing by `divisor` yields the unit slip direction. Only the anisotropic branch below
    // changes them, which the check does not see in the other materials.
    // NOLINTBEGIN(misc-const-correctness)
    real dirStress1 = totalStress1;
    real dirStress2 = totalStress2;
    real etaEff = eta;
    // NOLINTEND(misc-const-correctness)
    real slipRateMagnitude{};

    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
      common::SlipRateSolution<Cfg> solution{};
      common::solveSlipRate<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                 ctx.data->impedanceMatrices[ctx.ltsFace],
                                 totalStress1,
                                 totalStress2,
                                 absoluteShearStress,
                                 strengthAtRest,
                                 ctx.strengthSlopeBuffer,
                                 solution);
      slipRateMagnitude = solution.slipRate;
      etaEff = solution.etaEff;
      ctx.strengthBuffer = solution.strength;

      // divisor below equals projectedStress, so this restores V * n
      dirStress1 = solution.direction1 * solution.projectedTraction;
      dirStress2 = solution.direction2 * solution.projectedTraction;
    } else {
      slipRateMagnitude =
          std::max(static_cast<real>(0.0), (absoluteShearStress - strengthAtRest) * invEta);
    }

    // calculate slip rates
    ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex] = slipRateMagnitude;
    // The magnitude of dirStress where the fault slips, and the strength where it does not. Both
    // are zero on a fault without strength that carries no traction, which does not slip either.
    const auto divisor =
        std::max(strengthAtRest + etaEff * slipRateMagnitude, std::numeric_limits<real>::min());
    ctx.data->slipRate1[ctx.ltsFace][ctx.pointIndex] = slipRateMagnitude * dirStress1 / divisor;
    ctx.data->slipRate2[ctx.ltsFace][ctx.pointIndex] = slipRateMagnitude * dirStress2 / divisor;

    const auto [tU1, tU2] =
        common::matmulEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                               ctx.data->impedanceMatrices[ctx.ltsFace],
                               ctx.data->slipRate1[ctx.ltsFace][ctx.pointIndex],
                               ctx.data->slipRate2[ctx.ltsFace][ctx.pointIndex]);

    const auto tUN = common::matmulEtaNormal<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                                  ctx.data->impedanceMatrices[ctx.ltsFace],
                                                  ctx.data->slipRate1[ctx.ltsFace][ctx.pointIndex],
                                                  ctx.data->slipRate2[ctx.ltsFace][ctx.pointIndex]);

    // calculate traction
    // the normal stress written here is the *dynamic* normal traction, using the slip rate just
    // solved for
    tractionResults.normalStress = faultStresses.normalStress - tUN;
    tractionResults.traction1 = faultStresses.traction1 - tU1;
    tractionResults.traction2 = faultStresses.traction2 - tU2;
    ctx.data->traction1[ctx.ltsFace][ctx.pointIndex] = tractionResults.traction1;
    ctx.data->traction2[ctx.ltsFace][ctx.pointIndex] = tractionResults.traction2;
    // update directional slip
    ctx.data->slip1[ctx.ltsFace][ctx.pointIndex] +=
        ctx.data->slipRate1[ctx.ltsFace][ctx.pointIndex] * deltaT;
    ctx.data->slip2[ctx.ltsFace][ctx.pointIndex] +=
        ctx.data->slipRate2[ctx.ltsFace][ctx.pointIndex] * deltaT;
  }

  /**
   * evaluate friction law: updated mu -> friction law
   * for example see Carsten Uphoff's thesis: Eq. 2.45
   */
  SEISSOL_DEVICE static void frictionFunctionHook(FrictionLawContext<Cfg>& __restrict ctx) {
    auto& stateVariable = ctx.stateVariableBuffer;
    ctx.data->mu[ctx.ltsFace][ctx.pointIndex] =
        ctx.data->muS[ctx.ltsFace][ctx.pointIndex] -
        (ctx.data->muS[ctx.ltsFace][ctx.pointIndex] - ctx.data->muD[ctx.ltsFace][ctx.pointIndex]) *
            stateVariable;
    // instantaneous healing
    if ((ctx.data->peakSlipRate[ctx.ltsFace][ctx.pointIndex] >
         ctx.data->drParameters.healingThreshold) &&
        (ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex] <
         ctx.data->drParameters.healingThreshold)) {
      ctx.data->mu[ctx.ltsFace][ctx.pointIndex] = ctx.data->muS[ctx.ltsFace][ctx.pointIndex];
      stateVariable = 0.0;
    }
  }

  //! the slip, whose reaching d_c is the dynamic stress time
  SEISSOL_DEVICE static real dynamicStressQuantity(FrictionLawContext<Cfg>& __restrict ctx) {
    return ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][ctx.pointIndex];
  }

  /*
   * output time when shear stress is equal to the dynamic stress after rupture arrived: when the
   * slip reaches d_c, interpolated over the interval the sub-step integrates the slip over (see
   * common::crossingTime)
   */
  SEISSOL_DEVICE static void saveDynamicStressOutput(FrictionLawContext<Cfg>& __restrict ctx,
                                                     real previousSlip,
                                                     const common::SubStepTimes<Cfg>& times) {
    const real slip = std::fabs(ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][ctx.pointIndex]);
    const real dC = ctx.data->dC[ctx.ltsFace][ctx.pointIndex];
    if (ctx.data->dynStressTimePending[ctx.ltsFace][ctx.pointIndex] && slip >= dC) {
      ctx.data->dynStressTime[ctx.ltsFace][ctx.pointIndex] =
          common::crossingTime<Cfg>(std::fabs(previousSlip), slip, dC, times.start, times.end);
      ctx.data->dynStressTimePending[ctx.ltsFace][ctx.pointIndex] = false;
    }
  }

  SEISSOL_DEVICE static void preHook(FrictionLawContext<Cfg>& __restrict ctx) {}
  SEISSOL_DEVICE static void postHook(FrictionLawContext<Cfg>& __restrict ctx) {}

  protected:
  static constexpr real U0 = 10e-14;
};

template <typename Cfg, class SpecializationT>
class LinearSlipWeakeningLaw
    : public LinearSlipWeakeningBase<Cfg, LinearSlipWeakeningLaw<Cfg, SpecializationT>> {
  public:
  using real = Real<Cfg>;

  explicit LinearSlipWeakeningLaw(const FrictionLawParameters<Real<Cfg>>& drParameters)
      : LinearSlipWeakeningBase<Cfg, LinearSlipWeakeningLaw<Cfg, SpecializationT>>(drParameters),
        specialization_(drParameters) {};

  static void copySpecificStorageDataToLocal(FrictionLawData<Cfg>* data,
                                             DynamicRupture::Layer& layerData) {
    data->dC = layerData.var<LTSLinearSlipWeakening::DC>(
        Cfg(), seissol::initializer::AllocationPlace::Device);
    data->muS = layerData.var<LTSLinearSlipWeakening::MuS>(
        Cfg(), seissol::initializer::AllocationPlace::Device);
    data->muD = layerData.var<LTSLinearSlipWeakening::MuD>(
        Cfg(), seissol::initializer::AllocationPlace::Device);
    data->cohesion = layerData.var<LTSLinearSlipWeakening::Cohesion>(
        Cfg(), seissol::initializer::AllocationPlace::Device);
    data->forcedRuptureTime = layerData.var<LTSLinearSlipWeakening::ForcedRuptureTime>(
        Cfg(), seissol::initializer::AllocationPlace::Device);
    SpecializationT::copyStorageToLocal(data, layerData);
  }

  SEISSOL_DEVICE static void calcStrengthHook(FrictionLawContext<Cfg>& __restrict ctx,
                                              uint32_t timeIndex) {

    const auto deltaT{ctx.args->deltaT[timeIndex]};

    const auto vStar{ctx.data->drParameters.vStar};
    const auto prakashLength{ctx.data->drParameters.prakashLength};

    auto& strength = ctx.strengthBuffer;

    // This is the strength at rest: how the slip rate of the sub-step changes the normal stress in
    // an anisotropic medium is resolved exactly in calcSlipRateAndTraction, using the slope filled
    // in below.
    const real totalNormalStress = ctx.initialStress.normalStress + ctx.faultStresses.normalStress +
                                   ctx.initialStress.fluidPressure +
                                   ctx.faultStresses.fluidPressure;
    strength = -ctx.data->cohesion[ctx.ltsFace][ctx.pointIndex] -
               ctx.data->mu[ctx.ltsFace][ctx.pointIndex] *
                   std::min(totalNormalStress, static_cast<real>(0.0));

    strength =
        SpecializationT::strengthHook(ctx,
                                      strength,
                                      ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex],
                                      deltaT,
                                      vStar,
                                      prakashLength);

    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
      // d(strength) / d(-sigma_eff). Zero while the normal stress is clamped; the clamp is
      // evaluated at the uncorrected normal stress, which is second order in the coupling.
      ctx.strengthSlopeBuffer = (totalNormalStress < 0 ? ctx.data->mu[ctx.ltsFace][ctx.pointIndex]
                                                       : static_cast<real>(0.0)) *
                                SpecializationT::strengthHookSlope(
                                    ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex],
                                    deltaT,
                                    vStar,
                                    prakashLength);
    }
  }

  SEISSOL_DEVICE static void calcStateVariableHook(FrictionLawContext<Cfg>& __restrict ctx,
                                                   uint32_t timeIndex) {
    const auto t0{ctx.data->drParameters.forcedRuptureRiseTime};
    const auto tpProxyExponent{ctx.data->drParameters.tpProxyExponent};

    real tn = ctx.fullUpdateTime;
    for (uint32_t i = 0; i <= timeIndex; ++i) {
      tn += ctx.args->deltaT[i];
    }

    const real resampledSlipRate =
        SpecializationT::resampleSlipRate(ctx, ctx.data->slipRateMagnitude[ctx.ltsFace]);

    // integrate slip rate to get slip = state variable
    ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][ctx.pointIndex] +=
        resampledSlipRate * ctx.args->deltaT[timeIndex];

    // Actually slip is already the stateVariable for this FL, but to simplify the next
    // equations we divide it here by the critical distance.
    const real localStateVariable = SpecializationT::stateVariableHook(
        ctx,
        ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][ctx.pointIndex],
        ctx.data->dC[ctx.ltsFace][ctx.pointIndex],
        tpProxyExponent);

    real f2 = 0.0;
    if (t0 == 0) {
      f2 = static_cast<real>(tn >= ctx.data->forcedRuptureTime[ctx.ltsFace][ctx.pointIndex]);
    } else {
      f2 = misc::clamp((tn - ctx.data->forcedRuptureTime[ctx.ltsFace][ctx.pointIndex]) / t0,
                       static_cast<real>(0.0),
                       static_cast<real>(1.0));
    }
    ctx.stateVariableBuffer = std::max(localStateVariable, f2);
  }

  SEISSOL_DEVICE static void storeStrength(FrictionLawContext<Cfg>& __restrict ctx) {
    SpecializationT::storeStrength(ctx);
  }

  protected:
  SpecializationT specialization_;
};

template <typename Cfg>
class NoSpecialization {
  public:
  using real = Real<Cfg>;

  explicit NoSpecialization(const FrictionLawParameters<Real<Cfg>>& parameters) {};

  static void copyStorageToLocal(FrictionLawData<Cfg>* data, DynamicRupture::Layer& layerData) {}

  SEISSOL_DEVICE static real
      resampleSlipRate(FrictionLawContext<Cfg>& __restrict ctx,
                       const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints<Cfg>]) {
    return resampleVariable(ctx, slipRateMagnitude[ctx.pointIndex]);
  };

  SEISSOL_DEVICE static real stateVariableHook(FrictionLawContext<Cfg>& /*ctx*/,
                                               real localAccumulatedSlip,
                                               real localDc,
                                               real /*tpProxyExponent*/) {
    return std::min(std::fabs(localAccumulatedSlip) / localDc, static_cast<real>(1.0));
  };

  SEISSOL_DEVICE static real strengthHook(FrictionLawContext<Cfg>& /*ctx*/,
                                          real strength,
                                          real /*localSlipRate*/,
                                          real /*deltaT*/,
                                          real /*vStar*/,
                                          real /*prakashLength*/) {
    return strength;
  };

  /// what the next sub-step needs of the strength at the slip rate of this one
  SEISSOL_DEVICE static void storeStrength(FrictionLawContext<Cfg>& /*ctx*/) {};

  /**
   * d(strengthHook output) / d(its faultStrength argument). Only needed for the anisotropic
   * normal/shear coupling, and evaluated with the same arguments as the corresponding strengthHook
   * call.
   */
  SEISSOL_DEVICE static real strengthHookSlope(real /*localSlipRate*/,
                                               real /*deltaT*/,
                                               real /*vStar*/,
                                               real /*prakashLength*/) {
    return static_cast<real>(1.0);
  };
};

/**
 * The Prakash-Clifton regularization. The regularized strength is a state of the fault: it relaxes
 * towards the strength of the slip weakening law in the course of a sub-step. The latter is the one
 * under the normal stress that the slip rate of the sub-step leaves, so the state is stored once
 * that is known.
 */
template <typename Cfg>
class BiMaterialFault {
  public:
  using real = Real<Cfg>;

  explicit BiMaterialFault(const FrictionLawParameters<Real<Cfg>>& parameters) {};

  static void copyStorageToLocal(FrictionLawData<Cfg>* data, DynamicRupture::Layer& layerData) {
    data->regularizedStrength =
        layerData.var<LTSLinearSlipWeakeningBimaterial::RegularizedStrength>(
            Cfg(), seissol::initializer::AllocationPlace::Device);
  }

  SEISSOL_DEVICE static real
      resampleSlipRate(FrictionLawContext<Cfg>& __restrict ctx,
                       const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints<Cfg>]) {
    return slipRateMagnitude[ctx.pointIndex];
  };

  SEISSOL_DEVICE static real stateVariableHook(FrictionLawContext<Cfg>& /*ctx*/,
                                               real localAccumulatedSlip,
                                               real localDc,
                                               real /*tpProxyExponent*/) {
    return std::min(std::fabs(localAccumulatedSlip) / localDc, static_cast<real>(1.0));
  };

  SEISSOL_DEVICE static real strengthHook(FrictionLawContext<Cfg>& __restrict ctx,
                                          real faultStrength,
                                          real localSlipRate,
                                          real deltaT,
                                          real vStar,
                                          real prakashLength) {
    const auto expval =
        -(std::max(static_cast<real>(0.0), localSlipRate) + vStar) * deltaT / prakashLength;
    const real exp1mterm = -std::expm1(expval);

    // the relaxation towards faultStrength with expm1 alone, which keeps faultStrength as its exact
    // fixed point in any precision (see FastVelocityWeakeningLaw::updateStateVariable)
    const real regularizedStrength = ctx.data->regularizedStrength[ctx.ltsFace][ctx.pointIndex];
    return regularizedStrength + (faultStrength - regularizedStrength) * exp1mterm;
  };

  SEISSOL_DEVICE static void storeStrength(FrictionLawContext<Cfg>& __restrict ctx) {
    ctx.data->regularizedStrength[ctx.ltsFace][ctx.pointIndex] = ctx.strengthBuffer;
  };

  /**
   * See NoSpecialization::strengthHookSlope. The Prakash-Clifton regularization low-passes the
   * strength, so only the fraction exp1mterm of a change in faultStrength arrives instantaneously;
   * regularizedStrength carries the previous step and drops out of the derivative.
   */
  SEISSOL_DEVICE static real
      strengthHookSlope(real localSlipRate, real deltaT, real vStar, real prakashLength) {
    const auto expval =
        -(std::max(static_cast<real>(0.0), localSlipRate) + vStar) * deltaT / prakashLength;
    return -std::expm1(expval);
  };
};

template <typename Cfg>
class TPApprox {
  public:
  using real = Real<Cfg>;

  explicit TPApprox(const FrictionLawParameters<Real<Cfg>>& parameters) {};

  static void copyStorageToLocal(FrictionLawData<Cfg>* data, DynamicRupture::Layer& layerData) {}

  SEISSOL_DEVICE static real
      resampleSlipRate(FrictionLawContext<Cfg>& __restrict ctx,
                       const real (&slipRateMagnitude)[dr::misc::NumPaddedPoints<Cfg>]) {
    return slipRateMagnitude[ctx.pointIndex];
  };

  SEISSOL_DEVICE static real stateVariableHook(FrictionLawContext<Cfg>& /*ctx*/,
                                               real localAccumulatedSlip,
                                               real localDc,
                                               real tpProxyExponent) {
    const real factor = (static_cast<real>(1.0) + std::fabs(localAccumulatedSlip) / localDc);
    return static_cast<real>(1.0) - std::pow(factor, -tpProxyExponent);
  };

  SEISSOL_DEVICE static real strengthHook(FrictionLawContext<Cfg>& /*ctx*/,
                                          real strength,
                                          real /*localSlipRate*/,
                                          real /*deltaT*/,
                                          real /*vStar*/,
                                          real /*prakashLength*/) {
    return strength;
  };

  /// see NoSpecialization::storeStrength
  SEISSOL_DEVICE static void storeStrength(FrictionLawContext<Cfg>& /*ctx*/) {};

  /// see NoSpecialization::strengthHookSlope
  SEISSOL_DEVICE static real strengthHookSlope(real /*localSlipRate*/,
                                               real /*deltaT*/,
                                               real /*vStar*/,
                                               real /*prakashLength*/) {
    return static_cast<real>(1.0);
  };
};

} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_LINEARSLIPWEAKENING_H_
