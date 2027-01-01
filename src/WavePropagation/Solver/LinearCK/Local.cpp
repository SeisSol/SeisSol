// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#include "WavePropagation/Solver/LinearCK/Local.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/LocalBoundary.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "WavePropagation/Solver/CellData.h"

#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(ET)
GENERATE_HAS_MEMBER(extraOffset_ET)
GENERATE_HAS_MEMBER(sourceMatrix)

namespace seissol::kernels::solver::linearck {

template <typename Cfg>
void Local<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  volumeKernelPrototype_.bindGlobals(*global.onHost);
  localFluxKernelPrototype_.bindGlobals(*global.onHost);
  boundary_.setGlobalData(global);

#ifdef ACL_DEVICE
  deviceVolumeKernelPrototype_.bindGlobals(*global.onDevice);
  deviceLocalFluxKernelPrototype_.bindGlobals(*global.onDevice);
  deviceLocalFluxAllKernelPrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Local<Cfg>::computeIntegral(real* timeIntegratedDoFs,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 double time,
                                 double timeStepWidth) {
  assert(reinterpret_cast<uintptr_t>(timeIntegratedDoFs) % Vectorsize == 0);
  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);

  // the kernels add their products into Q term by term; into the DOFs, every one of these
  // additions would round at the size of the DOFs rather than of the update, so that the rounding
  // error of a step grows with the number of terms. So they go into a buffer, which is added once.
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};

  kernel::volume<Cfg> volKrnl = volumeKernelPrototype_;
  volKrnl.Q = update;
  volKrnl.I = timeIntegratedDoFs;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
    volKrnl.star(i) = data.template get<LTS::LocalIntegration>().starMatrices[i];
  }

  // Optional source term
  set_ET(volKrnl, get_ptr_sourceMatrix(data.template get<LTS::LocalIntegration>().specific));

  kernel::localFlux<Cfg> lfKrnl = localFluxKernelPrototype_;
  lfKrnl.Q = update;
  lfKrnl.I = timeIntegratedDoFs;
  lfKrnl._prefetch.I = timeIntegratedDoFs + tensor::I<Cfg>::size();
  lfKrnl._prefetch.Q = data.template get<LTS::Dofs>() + tensor::Q<Cfg>::size();

  volKrnl.execute();

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // no element local contribution in the case of dynamic rupture boundary conditions
    if (data.template get<LTS::CellInformation>().faceTypes[face] != FaceType::DynamicRupture) {
      lfKrnl.AplusT = data.template get<LTS::LocalIntegration>().nApNm1[face];
      lfKrnl.execute(face);
    }

    // the boundary condition of the face, if the local integral computes it
    boundary_.apply(face,
                    update,
                    timeIntegratedDoFs,
                    data,
                    tmp,
                    time,
                    timeStepWidth,
                    this->gravitationalAcceleration_,
                    this->initConds_);
  }

  real* dofs = data.template get<LTS::Dofs>();
#pragma omp simd
  for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
    dofs[i] += update[i];
  }
}

template <typename Cfg>
void Local<Cfg>::computeBatchedIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;
  // Volume integral
  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
  kernel::gpu_volume<Cfg> volKrnl = deviceVolumeKernelPrototype_;

  // the boundary kernels below run on the same temporary memory
  const auto maxTmpMem =
      std::max(yateto::getMaxTmpMemRequired(volKrnl, deviceLocalFluxKernelPrototype_),
               boundary_.batchedTmpMemRequired());

  // volume kernel always contains more elements than any local one
  const auto maxNumElements =
      dataTable.contains(key) ? dataTable[key].get<real*>(inner_keys::Wp::Id::Dofs)->getSize() : 0;
  auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * maxNumElements) / sizeof(real));
  if (dataTable.contains(key)) {
    auto& entry = dataTable[key];

    volKrnl.numElements = maxNumElements;

    volKrnl.Q = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
    volKrnl.I =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());

    const auto** localIntegrationPtrs = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());

    SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, starMatrices);
    for (size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
      volKrnl.star(i) = localIntegrationPtrs;
      volKrnl.extraOffset_star(i) =
          SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, starMatrices, i);
    }

    constexpr auto SourceMatrixOffset =
        offsetof(LocalIntegrationData<Cfg>, specific) +
        get_offset_sourceMatrix<decltype(LocalIntegrationData<Cfg>::specific)>();
    static_assert(SourceMatrixOffset % sizeof(real) == 0,
                  "SourceMatrixOffset is not dividable by the real size.");

    set_ET(volKrnl, localIntegrationPtrs);
    set_extraOffset_ET(volKrnl, SourceMatrixOffset / sizeof(real));

    volKrnl.linearAllocator.initialize(tmpMem.get());
    volKrnl.streamPtr = runtime.stream();
    volKrnl.execute();

#ifdef SEISSOL_DEVICE_COMBINE_LOCAL_FLUX
    kernel::gpu_localFluxAll<Cfg> localFluxKrnl = deviceLocalFluxAllKernelPrototype_;
    localFluxKrnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    localFluxKrnl.Q = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
    localFluxKrnl.I =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());

    SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, nApNm1);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      localFluxKrnl.AplusTAll(face) = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
      localFluxKrnl.extraOffset_AplusTAll(face) =
          SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, nApNm1, face);
    }
    localFluxKrnl.linearAllocator.initialize(tmpMem.get());
    localFluxKrnl.streamPtr = runtime.stream();
    localFluxKrnl.execute();
#endif
  }

  // Local Flux Integral
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // deprecated code; kept for comparison reasons
#ifndef SEISSOL_DEVICE_COMBINE_LOCAL_FLUX
    const auto key = ConditionalKey(*KernelNames::LocalFlux, !FaceKinds::DynamicRupture, face);

    if (dataTable.find(key) != dataTable.end()) {
      auto& entry = dataTable[key];
      kernel::gpu_localFlux<Cfg> localFluxKrnl = deviceLocalFluxKernelPrototype_;
      localFluxKrnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
      localFluxKrnl.Q = (entry.get<real*>(inner_keys::Wp::Id::Dofs))->getDeviceDataPtr();
      localFluxKrnl.I = const_cast<const real**>(
          (entry.get<real*>(inner_keys::Wp::Id::Idofs))->getDeviceDataPtr());
      localFluxKrnl.AplusT = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());

      SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, nApNm1);
      localFluxKrnl.extraOffset_AplusT =
          SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, nApNm1, face);
      localFluxKrnl.linearAllocator.initialize(tmpMem.get());
      localFluxKrnl.streamPtr = runtime.stream();
      localFluxKrnl.execute(face);
    }
#endif

    // the boundary conditions of the face that the local integral computes
    boundary_.applyBatched(
        face, dataTable, timeStepWidth, this->gravitationalAcceleration_, tmpMem.get(), runtime);
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void Local<Cfg>::evaluateBatchedTimeDependentBc(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    SEISSOL_GPU_PARAM const double* time,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {

#ifdef ACL_DEVICE
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    recording::BatchTable* entry = LocalBoundary<Cfg>::analyticalEntry(dataTable, face);
    if (entry != nullptr) {
      const auto numElements = boundary_.evaluateAnalyticalStates(
          face, *entry, layer, time, timeStepWidth, this->initConds_, runtime);

      // as for the other device kernels of the local integral
      auto auxTmpMem = runtime.memoryHandle<real>(
          (boundary_.analyticalTmpMemRequired() * numElements) / sizeof(real));
      boundary_.applyAnalyticalFlux(face, *entry, numElements, auxTmpMem.get(), runtime);
    }
  }
#else
  logError() << "No GPU implementation provided";
#endif // ACL_DEVICE
}

template <typename Cfg>
PerformanceEstimate
    Local<Cfg>::metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const {
  PerformanceEstimate estimate;
  estimate +=
      SEISSOL_KERNEL_ESTIMATE(seissol::kernel::volume<Cfg>, seissol::kernel::gpu_volume<Cfg>)();

#if defined(ACL_DEVICE) && defined(SEISSOL_DEVICE_COMBINE_LOCAL_FLUX)
  constexpr bool CombineLocalFlux = true;
#else
  constexpr bool CombineLocalFlux = false;
#endif

  if constexpr (CombineLocalFlux) {
    estimate += SEISSOL_KERNEL_ESTIMATE(seissol::kernel::localFluxAll<Cfg>,
                                        seissol::kernel::gpu_localFluxAll<Cfg>)();
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // Local flux is executed for all faces that are not dynamic rupture.
    // For those cells, the flux is taken into account during the neighbor kernel.
    if (faceTypes[face] != FaceType::DynamicRupture && !CombineLocalFlux) {
      estimate += SEISSOL_KERNEL_ESTIMATE(seissol::kernel::localFlux<Cfg>,
                                          seissol::kernel::gpu_localFlux<Cfg>)(face);
    }

    // the FLOPs of the kernels of the boundary condition of the face
    estimate += LocalBoundary<Cfg>::estimate(faceTypes[face], face);
  }

  // legacy memory estimate
  std::uint64_t reals = 0;

  // star matrices load
  reals += yateto::computeFamilySize<tensor::star<Cfg>>();
  // flux solvers
  reals += static_cast<std::uint64_t>(4 * tensor::AplusT<Cfg>::size());

  // DOFs write
  reals += tensor::Q<Cfg>::size();

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg) template class Local<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCK(SEISSOL_INSTANTIATE)
SEISSOL_FOR_EACH_CONFIG_STP(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearck
