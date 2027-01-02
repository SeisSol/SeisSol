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
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <utils/logger.h>
#include <yateto.h>
#include <yateto/InitTools.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <Device/device.h>
#include <vector>
#endif

GENERATE_HAS_MEMBER(I)

namespace seissol::kernels {

#ifdef ACL_DEVICE
static_assert(*seissol::recording::DrFaceRelations::Count ==
              Cell::NumFaces * dr::misc::NumFaceRelations);
#endif

template <typename Cfg>
void DynamicRupture<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    tractionKrnlPrototype_.bindGlobals(*global.onHost);
  }
#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);
  gpuKrnlPrototype_.bindGlobals(*global.onDevice);
  gpuCombinedKrnlPrototype_.bindGlobals(*global.onDevice);
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    gpuTractionKrnlPrototype_.bindGlobals(*global.onDevice);
  }
#endif

  timeKernel_.setGlobalData(global);
}

template <typename Cfg>
void DynamicRupture<Cfg>::spaceTimeInterpolation(
    const DRFaceInformation& faceInfo,
    const DRGodunovData<Cfg>* godunovData,
    const real* timeDerivativePlus,
    const real* timeDerivativeMinus,
    real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
    real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
    const real* timeDerivativePlusPrefetch,
    const real* timeDerivativeMinusPrefetch,
    const real* coeffs) {
  // The dynamic rupture families are indexed by the side and the face relation. Relation 0
  // addresses the plus side, relation 1 the minus side at a zero face orientation index, which the
  // canonical vertex numbering guarantees on every interior face.
  static_assert(std::size(dynamicRupture::kernel::nodalFlux<Cfg>::ExecutePtrs) ==
                Cell::NumFaces * dr::misc::NumFaceRelations);
  static_assert(
      std::size(
          dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints<Cfg>::ExecutePtrs) ==
      Cell::NumFaces * dr::misc::NumFaceRelations);
  static_assert(std::size(tensor::V3mTo2n<Cfg>::Size) ==
                Cell::NumFaces * dr::misc::NumFaceRelations);
  static_assert(std::size(tensor::V3mTo2nTWDivM<Cfg>::Size) ==
                Cell::NumFaces * dr::misc::NumFaceRelations);

  // assert alignments
  assert(timeDerivativePlus != nullptr);
  assert(timeDerivativeMinus != nullptr);
  assert((reinterpret_cast<uintptr_t>(timeDerivativePlus)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeDerivativeMinus)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(&qInterpolatedPlus[0])) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(&qInterpolatedMinus[0])) % Vectorsize == 0);
  static_assert(tensor::Q<Cfg>::size() == tensor::I<Cfg>::size(),
                "The tensors Q and I need to match in size");

  alignas(PagesizeStack) real degreesOfFreedomPlus[tensor::Q<Cfg>::size()];
  alignas(PagesizeStack) real degreesOfFreedomMinus[tensor::Q<Cfg>::size()];

  dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints<Cfg> krnl = krnlPrototype_;
  for (std::size_t timeInterval = 0; timeInterval < dr::misc::TimeSteps<Cfg>; ++timeInterval) {
    timeKernel_.evaluate(
        &coeffs[timeInterval * Cfg::ConvergenceOrder], timeDerivativePlus, degreesOfFreedomPlus);
    timeKernel_.evaluate(
        &coeffs[timeInterval * Cfg::ConvergenceOrder], timeDerivativeMinus, degreesOfFreedomMinus);

    const real* plusPrefetch = (timeInterval + 1 < dr::misc::TimeSteps<Cfg>)
                                   ? &qInterpolatedPlus[timeInterval + 1][0]
                                   : timeDerivativePlusPrefetch;
    const real* minusPrefetch = (timeInterval + 1 < dr::misc::TimeSteps<Cfg>)
                                    ? &qInterpolatedMinus[timeInterval + 1][0]
                                    : timeDerivativeMinusPrefetch;

    krnl.QInterpolated = &qInterpolatedPlus[timeInterval][0];
    krnl.Q = degreesOfFreedomPlus;
    krnl.TinvT = godunovData->dataTinvT;
    krnl._prefetch.QInterpolated = plusPrefetch;
    krnl.execute(faceInfo.plusSide, 0);

    krnl.QInterpolated = &qInterpolatedMinus[timeInterval][0];
    krnl.Q = degreesOfFreedomMinus;
    krnl.TinvT = godunovData->dataTinvT;
    krnl._prefetch.QInterpolated = minusPrefetch;
    krnl.execute(faceInfo.minusSide, faceInfo.faceRelation);
  }
}

template <typename Cfg>
void DynamicRupture<Cfg>::addTractionOfFields(
    const DRFaceInformation& faceInfo,
    const real* timeDerivativePlus,
    const real* timeDerivativeMinus,
    const real* tractionOfFieldsPlus,
    const real* tractionOfFieldsMinus,
    real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
    real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()])
    const {
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    // the amplitudes of the fields stand still during the step
    auto krnl = tractionKrnlPrototype_;
    krnl.amplitude = LTSWeakSymmetry::amplitudesBehind<Cfg>(timeDerivativePlus);
    krnl.tractionOfFields = tractionOfFieldsPlus;
    for (std::size_t step = 0; step < dr::misc::TimeSteps<Cfg>; ++step) {
      krnl.ofFault(step) = &qInterpolatedPlus[step][0];
    }
    krnl.execute(faceInfo.plusSide, 0);

    krnl.amplitude = LTSWeakSymmetry::amplitudesBehind<Cfg>(timeDerivativeMinus);
    krnl.tractionOfFields = tractionOfFieldsMinus;
    for (std::size_t step = 0; step < dr::misc::TimeSteps<Cfg>; ++step) {
      krnl.ofFault(step) = &qInterpolatedMinus[step][0];
    }
    krnl.execute(faceInfo.minusSide, faceInfo.faceRelation);
  } else {
    logError() << "The cells of this configuration have no further stress fields.";
  }
}

template <typename Cfg>
void DynamicRupture<Cfg>::batchedSpaceTimeInterpolation(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM const real* coeffs,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  // interpolate all timesteps in a single kernel

  // only the face relations with faces get a branch, and so a node in a graph
  std::vector<std::size_t> branches;
  for (std::size_t i = 0; i < Cell::NumFaces * dr::misc::NumFaceRelations; ++i) {
    const ConditionalKey key(
        *KernelNames::DrSpaceMap, i / dr::misc::NumFaceRelations, i % dr::misc::NumFaceRelations);
    if (table.contains(key)) {
      branches.push_back(i);
    }
  }

  runtime.envMany(branches.size(), [&](void* stream, size_t branch) {
    const auto i = branches[branch];
    const auto side = i / dr::misc::NumFaceRelations;
    const auto faceRelation = i % dr::misc::NumFaceRelations;

    const ConditionalKey minusSideKey(*KernelNames::DrSpaceMap, side, faceRelation);
    if (table.contains(minusSideKey)) {
      auto& entry = table[minusSideKey];
      const size_t numElements = entry.get<real*>(inner_keys::Dr::Id::IdofsMinus)->getSize();

      auto krnl = gpuCombinedKrnlPrototype_;
      real* tmpMem = reinterpret_cast<real*>(
          device_.api().allocMemAsync(krnl.TmpMaxMemRequiredInBytes * numElements, stream));
      krnl.linearAllocator.initialize(tmpMem);
      krnl.streamPtr = stream;
      krnl.numElements = numElements;

      std::size_t offsetQDR = 0;
      for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
        krnl.QDR(s) = entry.get<real*>(inner_keys::Dr::Id::QInterpolatedMinus)->getDeviceDataPtr();
        krnl.extraOffset_QDR(s) = offsetQDR;
        offsetQDR += tensor::QDR<Cfg>::size(s);
      }

      std::size_t offsetDQ = 0;
      for (std::size_t p = 0; p < Cfg::ConvergenceOrder; ++p) {
        krnl.dQ(p) = const_cast<const real**>(
            entry.get<real*>(inner_keys::Dr::Id::DerivativesMinus)->getDeviceDataPtr());
        krnl.extraOffset_dQ(p) = offsetDQ;
        offsetDQ += tensor::dQ<Cfg>::size(p);
      }

      for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
        for (std::size_t p = 0; p < Cfg::ConvergenceOrder; ++p) {
          krnl.coeffDR(s * Cfg::ConvergenceOrder + p) = coeffs[s * Cfg::ConvergenceOrder + p];
        }
      }

      set_I(krnl, entry.get<real*>(inner_keys::Dr::Id::IdofsMinus)->getDeviceDataPtr());

      krnl.TinvT =
          const_cast<const real**>(entry.get<real*>(inner_keys::Dr::Id::TinvT)->getDeviceDataPtr());
      krnl.execute(side, faceRelation);

      device_.api().freeMemAsync(reinterpret_cast<void*>(tmpMem), stream);

      if constexpr (LTSWeakSymmetry::Available<Cfg>) {
        auto* tractionOfFields = entry.get<real*>(inner_keys::Dr::Id::TractionOfFields);
        if (tractionOfFields != nullptr) {
          auto tractionKrnl = gpuTractionKrnlPrototype_;
          auto* tractionMem = reinterpret_cast<real*>(device_.api().allocMemAsync(
              tractionKrnl.TmpMaxMemRequiredInBytes * numElements, stream));
          tractionKrnl.linearAllocator.initialize(tractionMem);
          tractionKrnl.streamPtr = stream;
          tractionKrnl.numElements = numElements;
          tractionKrnl.amplitude = const_cast<const real**>(
              entry.get<real*>(inner_keys::Dr::Id::DerivativesMinus)->getDeviceDataPtr());
          tractionKrnl.extraOffset_amplitude = SolverOf<Cfg>::DerivativesSize;
          tractionKrnl.tractionOfFields =
              const_cast<const real**>(tractionOfFields->getDeviceDataPtr());
          std::size_t offset = 0;
          for (std::size_t s = 0; s < dr::misc::TimeSteps<Cfg>; ++s) {
            tractionKrnl.ofFault(s) =
                entry.get<real*>(inner_keys::Dr::Id::QInterpolatedMinus)->getDeviceDataPtr();
            tractionKrnl.extraOffset_ofFault(s) = offset;
            offset += tensor::QDR<Cfg>::size(s);
          }
          tractionKrnl.execute(side, faceRelation);
          device_.api().freeMemAsync(reinterpret_cast<void*>(tractionMem), stream);
        }
      }
    }
  });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate DynamicRupture<Cfg>::metrics(const DRFaceInformation& faceInfo,
                                                 bool withFields) const {
  PerformanceEstimate ofFields{}; // NOLINT(misc-const-correctness)
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    if (withFields) {
      ofFields +=
          SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::addTraction<Cfg>,
                                  weakSymmetry::kernel::gpu_addTraction<Cfg>)(faceInfo.plusSide, 0);
      ofFields += SEISSOL_KERNEL_ESTIMATE(weakSymmetry::kernel::addTraction<Cfg>,
                                          weakSymmetry::kernel::gpu_addTraction<Cfg>)(
          faceInfo.minusSide, faceInfo.faceRelation);
    }
  }
  if (isDeviceOn()) {
    return ofFields +
           SEISSOL_KERNEL_ESTIMATE(dynamicRupture::kernel::projectToDR<Cfg>,
                                   dynamicRupture::kernel::gpu_projectToDR<Cfg>)(faceInfo.plusSide,
                                                                                 0) +
           SEISSOL_KERNEL_ESTIMATE(dynamicRupture::kernel::projectToDR<Cfg>,
                                   dynamicRupture::kernel::gpu_projectToDR<Cfg>)(
               faceInfo.minusSide, faceInfo.faceRelation);
  } else {
    auto estimate = timeKernel_.metrics();

    // 2x evaluateTaylorExpansion
    estimate *= 2;

    estimate += PerformanceEstimate::fromKernel<
        dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints<Cfg>>(faceInfo.plusSide, 0);

    estimate += PerformanceEstimate::fromKernel<
        dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints<Cfg>>(
        faceInfo.minusSide, faceInfo.faceRelation);

    estimate *= dr::misc::TimeSteps<Cfg>;

    // legacy CPU memory estimate
    estimate.bytes = (tensor::TinvT<Cfg>::size() +
                      tensor::QInterpolated<Cfg>::size() * 2 * dr::misc::TimeSteps<Cfg> +
                      yateto::computeFamilySize<tensor::dQ<Cfg>>() * 2) *
                     sizeof(real);

    return estimate + ofFields;
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class DynamicRupture<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
