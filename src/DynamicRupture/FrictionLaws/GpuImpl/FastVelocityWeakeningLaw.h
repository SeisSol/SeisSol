// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_FASTVELOCITYWEAKENINGLAW_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_FASTVELOCITYWEAKENINGLAW_H_

#include "DynamicRupture/FrictionLaws/GpuImpl/BaseFrictionSolver.h"
#include "DynamicRupture/FrictionLaws/GpuImpl/FrictionSolverInterface.h"
#include "DynamicRupture/FrictionLaws/GpuImpl/RateAndState.h"
#include "DynamicRupture/FrictionLaws/RateAndStateCommon.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Kernels/Precision.h"

#include <cstdint>

namespace seissol::dr::friction_law::gpu {

template <typename TPMethod>
class FastVelocityWeakeningLaw
    : public RateAndStateBase<FastVelocityWeakeningLaw<TPMethod>, TPMethod> {
  public:
  using RateAndStateBase<FastVelocityWeakeningLaw, TPMethod>::RateAndStateBase;

  static void copyStorageToLocal(FrictionLawData* data, DynamicRupture::Layer& layerData) {}

  static void copySpecificStorageDataToLocal(FrictionLawData* data,
                                             DynamicRupture::Layer& layerData) {
    data->srW = layerData.var<LTSRateAndStateFastVelocityWeakening::RsSrW>(
        seissol::initializer::AllocationPlace::Device);
  }

  SEISSOL_DEVICE static void updateStateVariable(FrictionLawContext& __restrict ctx,
                                                 real timeIncrement) {
    const real localSl0 = ctx.data->sl0[ctx.ltsFace][ctx.pointIndex];
    const real localA = ctx.data->a[ctx.ltsFace][ctx.pointIndex];
    const real localSrW = ctx.data->srW[ctx.ltsFace][ctx.pointIndex];
    const real localSlipRate = ctx.initialVariables.localSlipRate;

    const auto localF0 = ctx.data->f0[ctx.ltsFace][ctx.pointIndex];
    const auto localB = ctx.data->b[ctx.ltsFace][ctx.pointIndex];
    const auto localMuW = ctx.data->muW[ctx.ltsFace][ctx.pointIndex];

    const real lowVelocityFriction = std::max(
        static_cast<real>(0),
        static_cast<real>(localF0 - (localB - localA) *
                                        std::log(localSlipRate / ctx.data->drParameters.rsSr0)));

    const real steadyStateFrictionCoefficient =
        localMuW + (lowVelocityFriction - localMuW) /
                       std::pow(static_cast<real>(1.0) + misc::power<8>(localSlipRate / localSrW),
                                static_cast<real>(1.0 / 8.0));

    const real steadyStateStateVariable =
        localA * rs::logsinh(ctx.data->drParameters.rsSr0 / localSlipRate * 2,
                             steadyStateFrictionCoefficient / localA);

    // Exact integration over the step with the slip rate held fixed. Written as psi0 + (psi_ss -
    // psi0) * (1 - exp(p)), it keeps psi_ss as its exact fixed point in any precision. The form
    // psi_ss * (1 - exp(p)) + psi0 * exp(p) rounds exp and expm1 independently, and their mismatch
    // moves the fixed point by L / (V dt) times as much, a few thousand here.
    const double preexp1 = -localSlipRate * (timeIncrement / localSl0);
    const double exp1m = -std::expm1(preexp1);
    const double stateVarReference = ctx.initialVariables.stateVarReference;
    const real localStateVariable =
        stateVarReference + (steadyStateStateVariable - stateVarReference) * exp1m;

    ctx.stateVariableBuffer = localStateVariable;
  }

  struct MuDetails {
    real a{};
    real cLin{};
    real cExpLog{};
    real cExp{};
    real acLin{};
  };

  SEISSOL_DEVICE static MuDetails getMuDetails(FrictionLawContext& __restrict ctx,
                                               double localStateVariable) {
    const real localA = ctx.data->a[ctx.ltsFace][ctx.pointIndex];
    const real cLin = static_cast<real>(0.5) / ctx.data->drParameters.rsSr0;
    const real cExpLog = localStateVariable / localA;
    const real cExp = rs::computeCExp(cExpLog);
    const real acLin = localA * cLin;
    return MuDetails{localA, cLin, cExpLog, cExp, acLin};
  }

  SEISSOL_DEVICE static real
      updateMu(FrictionLawContext& /*ctx*/, real localSlipRateMagnitude, const MuDetails& details) {
    const real lx = details.cLin * localSlipRateMagnitude;
    return details.a * rs::arsinhexp(lx, details.cExpLog, details.cExp);
  }

  SEISSOL_DEVICE static real updateMuDerivative(FrictionLawContext& /*ctx*/,
                                                real localSlipRateMagnitude,
                                                const MuDetails& details) {
    const real lx = details.cLin * localSlipRateMagnitude;
    return details.acLin * rs::arsinhexpDerivative(lx, details.cExpLog, details.cExp);
  }

  SEISSOL_DEVICE static void resampleStateVar(FrictionLawContext& __restrict ctx) {
    if (ctx.data->drParameters.stateResampling ==
        seissol::initializer::parameters::StateResampling::None) {
      ctx.data->stateVariable[ctx.ltsFace][ctx.pointIndex] = ctx.stateVariableBuffer;
      return;
    }

    constexpr auto Dim0 = misc::dimSize<init::resample, 0>();
    constexpr auto Dim1 = misc::dimSize<init::resample, 1>();
    static_assert(Dim0 == misc::NumPaddedPointsSingleSim);
    static_assert(Dim0 >= Dim1);

    const auto localStateVariable = ctx.data->stateVariable[ctx.ltsFace][ctx.pointIndex];
    ctx.sharedMemory[ctx.pointIndex] = ctx.stateVariableBuffer - localStateVariable;
    deviceBarrier(ctx);

    const auto simPointIndex = ctx.pointIndex / multisim::NumSimulations;
    const auto simId = ctx.pointIndex % multisim::NumSimulations;
    constexpr uint32_t SimPointStride = multisim::MultisimEnabled ? Dim1 : 1U;
    constexpr uint32_t DataPointStride = multisim::MultisimEnabled ? 1U : Dim0;

    real resampledDeltaStateVar{0.0};
    for (uint32_t i = 0; i < Dim1; ++i) {
      resampledDeltaStateVar +=
          ctx.args->resampleMatrix[simPointIndex * SimPointStride + i * DataPointStride] *
          ctx.sharedMemory[i * multisim::NumSimulations + simId];
    }

    ctx.data->stateVariable[ctx.ltsFace][ctx.pointIndex] =
        localStateVariable + resampledDeltaStateVar;
  }
};
} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_FASTVELOCITYWEAKENINGLAW_H_
