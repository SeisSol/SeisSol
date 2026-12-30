// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "DynamicRupture.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Offset.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"

#include <cassert>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <vector>
#include <yateto.h>
#include <yateto/InitTools.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/TraceConversion.h"

#include <Device/device.h>
#include <cstddef>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(faceTraceNeighbor)

namespace seissol::kernels {

namespace {

/// where the trace of the time derivative `derivative` is among those that a side writes on a face
/// (see bindFaceDerivatives)
template <typename Cfg>
constexpr std::size_t faceDerivativeOffset(std::size_t derivative) {
  return yateto::computeFamilySize<tensor::faceDerivatives<Cfg>>(1, derivative);
}

/// Hands a kernel that evaluates the time derivatives at the points in time of a friction law the
/// coefficients of all of them, `coeffs`.
template <typename Cfg, typename KernelT>
void bindTimePoints(KernelT& krnl, const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs) {
  for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
    for (std::size_t p = 0; p < Cfg::ConvergenceOrder; ++p) {
      krnl.coeffDR(s * Cfg::ConvergenceOrder + p) = coeffs[s].state[p];
    }
  }
}

} // namespace

#ifdef ACL_DEVICE
static_assert(*seissol::recording::DrFaceRelations::Count ==
              Cell::NumFaces * dr::misc::NumFaceRelations);
#endif

template <typename Cfg>
void DynamicRupture<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);
  gpuCombinedKrnlPrototype_.bindGlobals(*global.onDevice);
#endif

  timeKernel_.setGlobalData(global);
}

template <typename Cfg>
void DynamicRupture<Cfg>::spaceTimeInterpolation(
    const DRGodunovData<Cfg>* godunovData,
    const real* timeDerivativePlus,
    const real* timeDerivativeMinus,
    real faultLoad[dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::Load],
    real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::State],
    real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::State],
    const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs) {
  assert(timeDerivativePlus != nullptr);
  assert(timeDerivativeMinus != nullptr);

  auto krnl = krnlPrototype_;
  if constexpr (FaultHandsTraction<Cfg>) {
    assert((reinterpret_cast<uintptr_t>(&faultLoad[0])) % Vectorsize == 0);

    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
      krnl.faceDerivativesPlus(i) = timeDerivativePlus + faceDerivativeOffset<Cfg>(i);
      krnl.faceDerivativesMinus(i) = timeDerivativeMinus + faceDerivativeOffset<Cfg>(i);
    }
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      krnl.faultLoadMatrix(side) = godunovData->loadMatrices[side];
    }
    bindTimePoints<Cfg>(krnl, coeffs);
    for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
      krnl.faultLoadDR(s) = faultLoad[s];
    }
    krnl.execute();
  } else {
    // The lift of the fault into a cell is indexed by the side and the face relation. Relation 0
    // addresses the plus side, relation 1 the minus side at a zero face orientation index, which
    // the canonical vertex numbering guarantees on every interior face.
    static_assert(std::size(dynamicRupture::kernel::nodalFlux<Cfg>::ExecutePtrs) ==
                  Cell::NumFaces * dr::misc::NumFaceRelations);
    static_assert(std::size(tensor::V3mTo2nTWDivM<Cfg>::Size) ==
                  Cell::NumFaces * dr::misc::NumFaceRelations);
    assert((reinterpret_cast<uintptr_t>(&qInterpolatedPlus[0])) % Vectorsize == 0);
    assert((reinterpret_cast<uintptr_t>(&qInterpolatedMinus[0])) % Vectorsize == 0);

    // the trace of a side at one point in time, in its own parametrisation of the face: the member
    // of the evaluation is the side, which reads the minus side through the reflection of the face
    alignas(PagesizeStack) real tracePlus[tensor::faceTraceNeighbor<Cfg>::size()];
    alignas(PagesizeStack) real traceMinus[tensor::faceTraceNeighbor<Cfg>::size()];

    kernels::bindFaultRotation<Cfg>(krnl, godunovData->dataTinvT);
    for (std::size_t timeInterval = 0; timeInterval < dr::misc::TimeSteps<Cfg>; ++timeInterval) {
      timeKernel_.evaluateTrace(coeffs[timeInterval], timeDerivativePlus, tracePlus);
      timeKernel_.evaluateTrace(coeffs[timeInterval], timeDerivativeMinus, traceMinus);

      krnl.QInterpolated = &qInterpolatedPlus[timeInterval][0];
      krnl.faceTraceNeighbor = tracePlus;
      krnl.execute(0);

      krnl.QInterpolated = &qInterpolatedMinus[timeInterval][0];
      krnl.faceTraceNeighbor = traceMinus;
      krnl.execute(1);
    }
  }
}

template <typename Cfg>
void DynamicRupture<Cfg>::batchedSpaceTimeInterpolation(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  if constexpr (FaultHandsTraction<Cfg>) {
    // both sides and all points in time of every face in one kernel
    const auto found = table.find(ConditionalKey(*KernelNames::DrSpaceMap));
    if (found == table.end()) {
      return;
    }
    auto& entry = found->second;
    const auto pointers = [&](const auto& name) {
      return entry.template get<real*>(name)->getDeviceDataPtr();
    };

    auto krnl = gpuCombinedKrnlPrototype_;
    auto** derivativesPlus =
        const_cast<const real**>(pointers(inner_keys::Dr::Id::DerivativesPlus));
    auto** derivativesMinus =
        const_cast<const real**>(pointers(inner_keys::Dr::Id::DerivativesMinus));
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::faceDerivatives<Cfg>>(); ++i) {
      krnl.faceDerivativesPlus(i) = derivativesPlus;
      krnl.extraOffset_faceDerivativesPlus(i) = faceDerivativeOffset<Cfg>(i);
      krnl.faceDerivativesMinus(i) = derivativesMinus;
      krnl.extraOffset_faceDerivativesMinus(i) = faceDerivativeOffset<Cfg>(i);
    }
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      krnl.faultLoadMatrix(side) =
          const_cast<const real**>(pointers(inner_keys::Dr::Id::LoadMatrices));
      krnl.extraOffset_faultLoadMatrix(side) = side * dr::FaultLoadLayout<Cfg>::Matrix;
    }
    bindTimePoints<Cfg>(krnl, coeffs);
    for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
      krnl.faultLoadDR(s) = pointers(inner_keys::Dr::Id::FaultLoad);
      krnl.extraOffset_faultLoadDR(s) = s * dr::FaultLoadLayout<Cfg>::Load;
    }
    kernels::executeBatched(
        krnl, entry.template get<real*>(inner_keys::Dr::Id::FaultLoad)->getSize(), runtime);
  } else {
    // all points in time of a side of every face in one kernel, a batch per side: a side writes its
    // traces in its own parametrisation of the face, and the member of the kernel is the side,
    // which reads the minus side through the reflection of the face. The two batches write apart,
    // so they run as branches of their own, side by side.
    const auto keyOf = [](std::size_t side) {
      return ConditionalKey(*KernelNames::DrSpaceMap, *ComputationKind::None, side);
    };
    runtime.envMany(
        dr::misc::NumFaceRelations,
        [&](void* stream, std::size_t side) {
          const ConditionalKey key = keyOf(side);
          auto& entry = table[key];
          const auto numElements =
              entry.template get<real*>(inner_keys::Dr::Id::QInterpolated)->getSize();

          auto krnl = gpuCombinedKrnlPrototype_;
          auto* tmpMem =
              reinterpret_cast<real*>(device::DeviceInstance::instance().api().allocMemAsync(
                  krnl.TmpMaxMemRequiredInBytes * numElements, stream));
          krnl.linearAllocator.initialize(tmpMem);
          krnl.streamPtr = stream;
          krnl.numElements = numElements;

          std::size_t offsetQDR = 0;
          for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
            krnl.QDR(s) =
                entry.template get<real*>(inner_keys::Dr::Id::QInterpolated)->getDeviceDataPtr();
            krnl.extraOffset_QDR(s) = offsetQDR;
            offsetQDR += tensor::QDR<Cfg>::size(s);
          }

          kernels::bindFaceDerivativesBatched<Cfg>(
              krnl,
              const_cast<const real**>(
                  entry.template get<real*>(inner_keys::Dr::Id::FaceDerivatives)
                      ->getDeviceDataPtr()));
          bindTimePoints<Cfg>(krnl, coeffs);

          // where the kernel forms the trace at a point in time apart
          set_faceTraceNeighbor(
              krnl, entry.template get<real*>(inner_keys::Dr::Id::Trace)->getDeviceDataPtr());

          kernels::bindFaultRotation<Cfg>(
              krnl,
              const_cast<const real**>(
                  entry.template get<real*>(inner_keys::Dr::Id::TinvT)->getDeviceDataPtr()));
          krnl.execute(side);
          device::DeviceInstance::instance().api().freeMemAsync(reinterpret_cast<void*>(tmpMem),
                                                                stream);
        },
        [&](std::size_t side) { return table.contains(keyOf(side)); });
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate DynamicRupture<Cfg>::metrics() const {
  if constexpr (FaultHandsTraction<Cfg>) {
    auto estimate = SEISSOL_KERNEL_ESTIMATE(dynamicRupture::kernel::projectFaultLoad<Cfg>,
                                            dynamicRupture::kernel::gpu_projectFaultLoad<Cfg>)();
    if (!isDeviceOn()) {
      // what the kernel reads and writes on the host
      estimate.bytes = (dr::FaultLoadLayout<Cfg>::Matrix * dr::misc::NumFaceRelations +
                        dr::FaultLoadLayout<Cfg>::Load * dr::misc::TimeSteps<Cfg> +
                        kernels::SolverOf<Cfg>::FaceDerivativesSize * 2) *
                       sizeof(real);
    }
    return estimate;
  } else if (isDeviceOn()) {
    return PerformanceEstimate::fromKernel<dynamicRupture::kernel::projectTracesToDR<Cfg>>(0) +
           PerformanceEstimate::fromKernel<dynamicRupture::kernel::projectTracesToDR<Cfg>>(1);
  } else {
    auto estimate = PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<Cfg>>();
    // both sides cost the same
    estimate += PerformanceEstimate::fromKernel<
        dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg>>(0);

    // both sides, every point in time
    estimate *= 2 * dr::misc::TimeSteps<Cfg>;

    // legacy CPU memory estimate
    estimate.bytes = (sizeof(DRGodunovData<Cfg>::dataTinvT) / sizeof(real) +
                      tensor::QInterpolated<Cfg>::size() * 2 * dr::misc::TimeSteps<Cfg> +
                      kernels::SolverOf<Cfg>::FaceDerivativesSize * 2) *
                     sizeof(real);

    return estimate;
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class DynamicRupture<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
