// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_WEIGHTADJUSTMENT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_WEIGHTADJUSTMENT_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"

#include <Device/device.h>
#include <yateto.h>
#endif

namespace seissol::kernels {

/// Adds the inverse weight of the medium applied to the flux buffer of a weight-adjusted cell of
/// the configuration `Cfg` to the field its faces lift into otherwise (see WeightAdjustable). A
/// class of its own, so that a build without the kernels never instantiates what names their
/// operands.
///
/// On the device, the weight-adjusted cells of a layer form a batch of their own
/// (recording::KernelNames::WeightAdjust): the local integral clears their buffers before their
/// faces lift into them, and the neighbour integral applies the weight once all of them are in.
template <bool Enabled, typename Cfg>
class WeightAdjustment {
  public:
  using real = Real<Cfg>;
  using KernelT = kernel::weightAdjust<Cfg>;
#ifdef ACL_DEVICE
  using DeviceKernelT = kernel::gpu_weightAdjust<Cfg>;
#endif

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    prototype_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    devicePrototype_.bindGlobals(*global.onDevice);
#endif
  }

  /// `bindTarget` hands the kernel that field: the degrees of freedom, or the extended field of a
  /// solver that keeps the memory variables apart.
  template <typename BindT>
  void apply(LTS::Ref<Cfg>& data, const BindT& bindTarget) const {
    KernelT krnl = prototype_;
    bindTarget(krnl);
    krnl.fluxBuffer = data.template get<LTS::FluxBuffer>();
    kernels::bindWeightOperands(krnl, data.template get<LTS::LocalIntegration>());
    krnl.execute();
  }

  /// Clears the flux buffers of the weight-adjusted cells of a batch.
  static void clearBatched(SEISSOL_GPU_PARAM recording::ConditionalTable& table,
                           SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
    const recording::ConditionalKey key(*recording::KernelNames::WeightAdjust);
    if (table.contains(key)) {
      auto* buffers = table[key].template get<real*>(recording::inner_keys::Wp::Id::FluxBuffer);
      device::DeviceInstance::instance().algorithms().setToValue(
          buffers->getDeviceDataPtr(),
          static_cast<real>(0),
          kernels::size<tensor::fluxBuffer<Cfg>>(),
          buffers->getSize(),
          runtime.stream());
    }
#endif
  }

  /// The same as apply for the weight-adjusted cells of a batch; `bindTarget` hands the kernel the
  /// field from the entry of the batch.
  template <typename BindT>
  void applyBatched(SEISSOL_GPU_PARAM recording::ConditionalTable& table,
                    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime,
                    SEISSOL_GPU_PARAM const BindT& bindTarget) const {
#ifdef ACL_DEVICE
    using namespace seissol::recording;
    const ConditionalKey key(*KernelNames::WeightAdjust);
    if (table.contains(key)) {
      auto& entry = table[key];
      const auto numElements = entry.template get<real*>(inner_keys::Wp::Id::FluxBuffer)->getSize();
      DeviceKernelT krnl = devicePrototype_;
      krnl.numElements = numElements;
      bindTarget(krnl, entry);
      krnl.fluxBuffer = const_cast<const real**>(
          entry.template get<real*>(inner_keys::Wp::Id::FluxBuffer)->getDeviceDataPtr());
      kernels::bindWeightOperandsBatched<Cfg>(
          krnl,
          const_cast<const real**>(
              entry.template get<real*>(inner_keys::Wp::Id::LocalIntegrationData)
                  ->getDeviceDataPtr()));
      auto tmpMem = runtime.memoryHandle<real>((yateto::getMaxTmpMemRequired(krnl) * numElements) /
                                               sizeof(real));
      krnl.linearAllocator.initialize(tmpMem.get());
      krnl.streamPtr = runtime.stream();
      krnl.execute();
    }
#endif
  }

  [[nodiscard]] static PerformanceEstimate metrics() {
    return PerformanceEstimate::fromKernel<KernelT>();
  }

  private:
  KernelT prototype_;
#ifdef ACL_DEVICE
  DeviceKernelT devicePrototype_;
#endif
};

template <typename Cfg>
class WeightAdjustment<false, Cfg> {
  public:
  void setGlobalData(const CompoundGlobalData<Cfg>& /*global*/) {}
  template <typename BindT>
  void apply(LTS::Ref<Cfg>& /*data*/, const BindT& /*bindTarget*/) const {}
  static void clearBatched(recording::ConditionalTable& /*table*/,
                           parallel::runtime::StreamRuntime& /*runtime*/) {}
  template <typename BindT>
  void applyBatched(recording::ConditionalTable& /*table*/,
                    parallel::runtime::StreamRuntime& /*runtime*/,
                    const BindT& /*bindTarget*/) const {}
  [[nodiscard]] static PerformanceEstimate metrics() { return {}; }
};

/// The one of the configuration `Cfg` in this build.
template <typename Cfg>
using WeightAdjustmentT = WeightAdjustment<WeightAdjustable<Cfg>, Cfg>;

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_WEIGHTADJUSTMENT_H_
