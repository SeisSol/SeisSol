// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "EquilibriumStage.h"

#include "Config.h"
#include "Core/Common/Marker.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Features/Equilibrium/Solver/Storage.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <cmath>
#include <cstddef>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/DeviceGraph.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

namespace seissol::equilibrium {

namespace {

/// Where the first time derivative of the unknowns starts among the derivatives of a cell.
template <typename Cfg>
constexpr std::size_t FirstDerivative = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, 1);

} // namespace

template <typename Cfg>
EquilibriumStage<Cfg>::EquilibriumStage(monitoring::FlopCounter& flopCounter,
                                        CompoundGlobalData<Cfg> globalData,
                                        LTS::Layer& layer,
                                        double gravitationalAcceleration,
                                        const double& damping)
    : flopCounter_(flopCounter), globalData_(globalData), layer_(layer),
      gravitationalAcceleration_(gravitationalAcceleration), damping_(damping),
      metric_(flopCounter.addMetric("equilibrium", "WP")) {}

template <typename Cfg>
double EquilibriumStage<Cfg>::integratedWeight(double timestep) const {
  return -gravitationalAcceleration_ * timestep * timestep / 2;
}

template <typename Cfg>
double EquilibriumStage<Cfg>::loss(double timestep) const {
  return -std::expm1(-damping_ * timestep);
}

template <typename Cfg>
void EquilibriumStage<Cfg>::beginPrediction(const solver::StepParams& params) {
  integratedWeight_ = integratedWeight(params.timeStepSize);
}

template <typename Cfg>
void EquilibriumStage<Cfg>::predictCell(std::size_t /*cell*/,
                                        LTS::Ref<Cfg>& /*data*/,
                                        real* integral,
                                        real* derivatives) {
  if constexpr (Available) {
    kernel::equilibriumWeightIntegral<Cfg> integralKrnl;
    integralKrnl.bindGlobals(*globalData_.onHost);
    integralKrnl.I = integral;
    integralKrnl.equilibriumWeight = integratedWeight_;
    integralKrnl.execute();
    if (derivatives != nullptr) {
      kernel::equilibriumWeightDerivative<Cfg> derivativeKrnl;
      derivativeKrnl.bindGlobals(*globalData_.onHost);
      derivativeKrnl.dQ(1) = derivatives + FirstDerivative<Cfg>;
      derivativeKrnl.equilibriumWeight = -gravitationalAcceleration_;
      derivativeKrnl.execute();
    }
  }
}

template <typename Cfg>
void EquilibriumStage<Cfg>::predictDevice(
    SEISSOL_GPU_PARAM const solver::StepParams& params,
    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  if constexpr (Available) {
    using namespace seissol::recording;
    auto& table = layer_.getConditionalTable();
    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    if (!table.contains(key)) {
      return;
    }
    auto& entry = table[key];
    const auto cells = entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getSize();

    // (so neither gets any)
    static_assert(kernel::gpu_equilibriumWeightIntegral<Cfg>::TmpMaxMemRequiredInBytes == 0);
    static_assert(kernel::gpu_equilibriumWeightDerivative<Cfg>::TmpMaxMemRequiredInBytes == 0);

    kernel::gpu_equilibriumWeightIntegral<Cfg> integralKrnl;
    integralKrnl.bindGlobals(*globalData_.onDevice);
    integralKrnl.numElements = cells;
    integralKrnl.I = entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr();
    integralKrnl.equilibriumWeight = integratedWeight(params.timeStepSize);
    integralKrnl.streamPtr = runtime.stream();
    integralKrnl.execute();

    kernel::gpu_equilibriumWeightDerivative<Cfg> derivativeKrnl;
    derivativeKrnl.bindGlobals(*globalData_.onDevice);
    derivativeKrnl.numElements = cells;
    derivativeKrnl.dQ(1) =
        entry.template get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr();
    derivativeKrnl.extraOffset_dQ(1) = FirstDerivative<Cfg>;
    derivativeKrnl.equilibriumWeight = -gravitationalAcceleration_;
    derivativeKrnl.streamPtr = runtime.stream();
    derivativeKrnl.execute();
  }
#endif
}

template <typename Cfg>
void EquilibriumStage<Cfg>::beginCorrection(const solver::StepParams& params) {
  timestep_ = params.timeStepSize;
  loss_ = loss(timestep_);
  rate_ = layer_.var<LTSEquilibrium::Rate>(Cfg());
}

template <typename Cfg>
std::size_t EquilibriumStage<Cfg>::correctCell(std::size_t cell, LTS::Ref<Cfg>& data) {
  if constexpr (Available) {
    kernel::equilibrium<Cfg> krnl;
    krnl.bindGlobals(*globalData_.onHost);
    krnl.Q = data.template get<LTS::Dofs>();
    krnl.equilibriumRate = rate_[cell];
    krnl.equilibriumTimestep = timestep_;
    krnl.equilibriumLoss = loss_;
    krnl.execute();
  }
  return 1;
}

template <typename Cfg>
void EquilibriumStage<Cfg>::correctDevice(
    SEISSOL_GPU_PARAM const solver::StepParams& params,
    bool /*recurring*/,
    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  if constexpr (Available) {
    using namespace seissol::recording;
    auto& table = layer_.getConditionalTable();
    const ConditionalKey key(*KernelNames::Equilibrium);
    if (!table.contains(key)) {
      return;
    }
    const auto timestep = params.timeStepSize;
    runtime.runGraph(
        initializer::GraphKey(ComputeGraphType::Equilibrium, timestep),
        layer_,
        [&](parallel::runtime::StreamRuntime& stream) {
          auto& entry = table[key];
          kernel::gpu_equilibrium<Cfg> krnl;
          krnl.bindGlobals(*globalData_.onDevice);
          krnl.numElements = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
          krnl.Q = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
          krnl.equilibriumRate = const_cast<const real**>(
              entry.template get<real*>(inner_keys::Wp::Id::EquilibriumRate)->getDeviceDataPtr());
          krnl.equilibriumTimestep = timestep;
          krnl.equilibriumLoss = loss(timestep);
          auto tmpMem = stream.memoryHandle<real>(
              (kernel::gpu_equilibrium<Cfg>::TmpMaxMemRequiredInBytes * krnl.numElements) /
              sizeof(real));
          krnl.linearAllocator.initialize(tmpMem.get());
          krnl.streamPtr = stream.stream();
          krnl.execute();
        },
        // (a recording would keep the damping, which may change)
        false);
  }
#endif
}

template <typename Cfg>
void EquilibriumStage<Cfg>::countCorrection() {
  // (with the work on the prediction of the step, which a cluster does not have counted)
  if constexpr (Available) {
    flopCounter_.incrementMetric(
        metric_,
        (SEISSOL_KERNEL_ESTIMATE(kernel::equilibriumWeightIntegral<Cfg>,
                                 kernel::gpu_equilibriumWeightIntegral<Cfg>)() +
         SEISSOL_KERNEL_ESTIMATE(kernel::equilibrium<Cfg>, kernel::gpu_equilibrium<Cfg>)()) *
            layer_.size());
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class EquilibriumStage<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::equilibrium
