// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_BASEFRICTIONSOLVER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_BASEFRICTIONSOLVER_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Numerical/Functions.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/GpuImpl/FrictionSolverDetails.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/GpuImpl/FrictionSolverInterface.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "FrictionSolverInterface.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>

#ifdef SEISSOL_KERNELS_SYCL
#include <sycl/sycl.hpp>
#endif

namespace seissol::dr::friction_law::gpu {
struct InitialVariables {
  real absoluteShearTraction{};
  real localSlipRate{};
  real normalStress{};
  /// the same, before the slip rate dependent part and the clamp; the Newton solve needs it to
  /// evaluate sigma(V) itself
  real normalStressStick{};
  real stateVarReference{};
  real etaNormal{};
  /// unit slip direction; equals the normalized trial traction unless the impedance couples modes
  real slipDirection1{};
  real slipDirection2{};
};

struct FrictionLawArgs {
  const FrictionLawData* __restrict data{nullptr};
  const real* __restrict spaceWeights{nullptr};
  const real* __restrict resampleMatrix{nullptr};
  const real* __restrict tpInverseFourierCoefficients{nullptr};
  const real* __restrict tpGridPoints{nullptr};
  const real* __restrict heatSource{nullptr};

  real timeWeights[misc::TimeSteps]{};
  real deltaT[misc::TimeSteps]{};
  real fullUpdateTime{};
};

struct FrictionLawContext {
  std::size_t ltsFace{0};
  std::uint32_t pointIndex{0};
  const FrictionLawData* __restrict data{nullptr};
  const FrictionLawArgs* __restrict args{nullptr};

  real* __restrict sharedMemory{nullptr};
  void* item{nullptr};

  FaultStresses<Executor::Device> faultStresses{};
  FaultStresses<Executor::Device> initialStress{};
  TractionResults<Executor::Device> tractionResults{};
  real stateVariableBuffer{};
  real strengthBuffer{};
  /// d(strength)/d(-sigma_eff); only used where the impedance couples normal and shear
  real strengthSlopeBuffer{};
  InitialVariables initialVariables{};
};

#ifdef __CUDACC__
SEISSOL_DEVICE inline void deviceBarrier(FrictionLawContext& __restrict ctx) { __syncthreads(); }
SEISSOL_DEVICE inline void deviceWarpBarrier(FrictionLawContext& __restrict ctx) { __syncwarp(); }
SEISSOL_DEVICE inline bool deviceWarpAll(FrictionLawContext& __restrict ctx, bool value) {
  return __all_sync(0xffffffffU, static_cast<int>(value)) != 0;
}
#elif defined(__HIP__)
SEISSOL_DEVICE inline void deviceBarrier(FrictionLawContext& __restrict ctx) { __syncthreads(); }
SEISSOL_DEVICE inline void deviceWarpBarrier(FrictionLawContext& __restrict ctx) {
  // __syncwarp has no effect on current AMD GPUs (early 2026)
  // (nor does the HIP in our current CI support it)
}
SEISSOL_DEVICE inline bool deviceWarpAll(FrictionLawContext& __restrict ctx, bool value) {
  return __all(static_cast<int>(value)) != 0;
}
#elif defined(SEISSOL_KERNELS_SYCL)
inline void deviceBarrier(FrictionLawContext& __restrict ctx) {
  reinterpret_cast<sycl::nd_item<1>*>(ctx.item)->barrier(sycl::access::fence_space::local_space);
}
inline void deviceWarpBarrier(FrictionLawContext& __restrict ctx) {
  auto subgroup = reinterpret_cast<sycl::nd_item<1>*>(ctx.item)->get_sub_group();
  sycl::group_barrier(subgroup);
}
inline bool deviceWarpAll(FrictionLawContext& __restrict ctx, bool value) {
  auto subgroup = reinterpret_cast<sycl::nd_item<1>*>(ctx.item)->get_sub_group();
  return sycl::all_of_group(subgroup, value);
}
#else
inline void deviceBarrier(FrictionLawContext& __restrict /*ctx*/) {}
inline void deviceWarpBarrier(FrictionLawContext& __restrict /*ctx*/) {}
inline bool deviceWarpAll(FrictionLawContext& __restrict /*ctx*/, bool /*value*/) { return true; }
#endif

SEISSOL_DEVICE inline real resampleVariable(FrictionLawContext& __restrict ctx, real toResample) {
  constexpr auto Dim0 = misc::dimSize<init::resample, 0>();
  constexpr auto Dim1 = misc::dimSize<init::resample, 1>();
  static_assert(Dim0 == misc::NumPaddedPointsSingleSim);
  static_assert(Dim0 >= Dim1);

  ctx.sharedMemory[ctx.pointIndex] = toResample;
  deviceBarrier(ctx);

  const auto simPointIndex = ctx.pointIndex / multisim::NumSimulations;
  const auto simId = ctx.pointIndex % multisim::NumSimulations;
  constexpr uint32_t SimPointStride = multisim::MultisimEnabled ? Dim1 : 1U;
  constexpr uint32_t DataPointStride = multisim::MultisimEnabled ? 1U : Dim0;

  real result{0};
  for (uint32_t i = 0; i < Dim1; ++i) {
    result += ctx.args->resampleMatrix[simPointIndex * SimPointStride + i * DataPointStride] *
              ctx.sharedMemory[i * multisim::NumSimulations + simId];
  }
  deviceBarrier(ctx);

  return result;
}

template <typename Derived>
class BaseFrictionSolver : public FrictionSolverDetails {
  public:
  explicit BaseFrictionSolver(const FrictionLawParameters& drParameters)
      : FrictionSolverDetails(drParameters) {}
  ~BaseFrictionSolver() override = default;

  std::unique_ptr<FrictionSolver> clone() override {
    return std::make_unique<Derived>(*static_cast<Derived*>(this));
  }

  SEISSOL_DEVICE static void evaluatePoint(FrictionLawContext& __restrict ctx) {
    if constexpr (model::MaterialT::SupportsDR) {
      constexpr common::RangeType GpuRangeType{common::RangeType::GPU};

      const auto etaPDamp = ctx.data->drParameters.etaDampEnd > ctx.args->fullUpdateTime
                                ? ctx.data->drParameters.etaDamp
                                : static_cast<real>(1.0);

      const auto isFrictionEnergyRequired{ctx.data->drParameters.isFrictionEnergyRequired};
      const auto isCheckAbortCriteraEnabled{ctx.data->drParameters.isCheckAbortCriteraEnabled};
      const auto devTerminatorSlipRateThreshold{ctx.data->drParameters.terminatorSlipRateThreshold};

      ImposedState<Executor::Device> imposedState{};

      Derived::preHook(ctx);

      real startTime = 0;
      real updateTime = ctx.args->fullUpdateTime;

      for (uint32_t timeIndex = 0; timeIndex < misc::TimeSteps; ++timeIndex) {
        const real dt = ctx.args->deltaT[timeIndex];

        startTime = updateTime;
        updateTime += dt;

        common::precomputeStressFromQInterpolated<GpuRangeType>(
            ctx.faultStresses,
            ctx.data->impAndEta[ctx.ltsFace],
            ctx.data->impedanceMatrices[ctx.ltsFace],
            ctx.data->nodalImpedanceParams + ctx.ltsFace,
            ctx.data->qInterpolatedPlus[ctx.ltsFace],
            ctx.data->qInterpolatedMinus[ctx.ltsFace],
            etaPDamp,
            timeIndex,
            ctx.pointIndex);

        common::initializeTractionResults<GpuRangeType>(
            ctx.faultStresses, ctx.tractionResults, ctx.pointIndex);

        const auto sourceCount = ctx.data->drParameters.sourceCount;
        common::computeInitialStress<GpuRangeType>(
            ctx.initialStress,
            &ctx.data->stressSourceInFaultCS[ctx.ltsFace * sourceCount],
            &ctx.data->stressSourcePressure[ctx.ltsFace * sourceCount],
            &ctx.data->stressSourceOnset[ctx.ltsFace * sourceCount],
            &ctx.data->stressSourceRiseTime[ctx.ltsFace * sourceCount],
            sourceCount,
            updateTime,
            ctx.pointIndex);

        Derived::updateFrictionAndSlip(ctx, timeIndex);

        // time-dependent outputs
        common::saveRuptureFrontOutput<GpuRangeType>(ctx.data->ruptureTimePending[ctx.ltsFace],
                                                     ctx.data->ruptureTime[ctx.ltsFace],
                                                     ctx.data->slipRateMagnitude[ctx.ltsFace],
                                                     startTime,
                                                     ctx.pointIndex);

        Derived::saveDynamicStressOutput(ctx, startTime);

        common::savePeakSlipRateOutput<GpuRangeType>(ctx.data->slipRateMagnitude[ctx.ltsFace],
                                                     ctx.data->peakSlipRate[ctx.ltsFace],
                                                     ctx.pointIndex);

        if (isFrictionEnergyRequired && isCheckAbortCriteraEnabled) {
          common::updateTimeSinceSlipRateBelowThreshold<GpuRangeType>(
              ctx.data->slipRateMagnitude[ctx.ltsFace],
              ctx.data->ruptureTimePending[ctx.ltsFace],
              ctx.data->energyData[ctx.ltsFace],
              dt,
              devTerminatorSlipRateThreshold,
              ctx.pointIndex);
        }

        if (isFrictionEnergyRequired) {
          common::computeFrictionEnergy<GpuRangeType>(ctx.data->energyData[ctx.ltsFace],
                                                      ctx.faultStresses,
                                                      ctx.data->qInterpolatedPlus[ctx.ltsFace],
                                                      ctx.data->qInterpolatedMinus[ctx.ltsFace],
                                                      ctx.data->impAndEta[ctx.ltsFace],
                                                      ctx.args->timeWeights[timeIndex],
                                                      ctx.args->spaceWeights,
                                                      ctx.data->godunovData[ctx.ltsFace],
                                                      timeIndex,
                                                      ctx.pointIndex);
        }

        common::postcomputeImposedStateFromNewStress<GpuRangeType>(
            imposedState,
            ctx.faultStresses,
            ctx.tractionResults,
            ctx.data->impAndEta[ctx.ltsFace],
            ctx.data->impedanceMatrices[ctx.ltsFace],
            ctx.data->qInterpolatedPlus[ctx.ltsFace],
            ctx.data->qInterpolatedMinus[ctx.ltsFace],
            timeIndex,
            ctx.args->timeWeights[timeIndex],
            ctx.pointIndex);
      }

      Derived::postHook(ctx);

      common::finalizeImposedState<GpuRangeType>(imposedState,
                                                 ctx.data->imposedStatePlus[ctx.ltsFace],
                                                 ctx.data->imposedStateMinus[ctx.ltsFace],
                                                 ctx.pointIndex);

      if (isFrictionEnergyRequired) {
        const auto energiesFromAcrossFaultVelocities{
            ctx.data->drParameters.energiesFromAcrossFaultVelocities};

        common::accumulateSlip<GpuRangeType>(ctx.data->energyData[ctx.ltsFace],
                                             ctx.data->qInterpolatedPlus[ctx.ltsFace],
                                             ctx.data->qInterpolatedMinus[ctx.ltsFace],
                                             ctx.args->timeWeights,
                                             ctx.data->slipRateMagnitude[ctx.ltsFace],
                                             energiesFromAcrossFaultVelocities,
                                             ctx.pointIndex);
      }
    }
  }

  void setupLayer(DynamicRupture::Layer& layerData,
                  seissol::parallel::runtime::StreamRuntime& runtime) override {
    this->currLayerSize_ = layerData.size();
    FrictionSolverInterface::copyStorageToLocal(&dataHost_, layerData);
    Derived::copySpecificStorageDataToLocal(&dataHost_, layerData);
    dataHost_.drParameters = this->drParameters_;
    device::DeviceInstance::instance().api().copyToAsync(
        data_, &dataHost_, sizeof(FrictionLawData), runtime.stream());
  }

  void evaluateKernel(seissol::parallel::runtime::StreamRuntime& runtime,
                      double fullUpdateTime,
                      const double* timeWeights,
                      const FrictionTime& frictionTime);

  void evaluate(double fullUpdateTime,
                const FrictionTime& frictionTime,
                const double* timeWeights,
                seissol::parallel::runtime::StreamRuntime& runtime) override {
    if (this->currLayerSize_ == 0) {
      return;
    }

    if constexpr (model::MaterialT::SupportsDR) {
      evaluateKernel(runtime, fullUpdateTime, timeWeights, frictionTime);
    } else {
      logError() << "The material" << model::MaterialT::Text
                 << "does not support DR friction law computations.";
    }
  }
};
} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_GPUIMPL_BASEFRICTIONSOLVER_H_
