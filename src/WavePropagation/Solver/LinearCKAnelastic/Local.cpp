// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#include "Local.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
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

#include <Device/device.h>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels::solver::linearckanelastic {

template <typename Cfg>
void Local<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  volumeKernelPrototype_.bindGlobals(*global.onHost);
  localFluxKernelPrototype_.bindGlobals(*global.onHost);

  boundary_.setGlobalData(global);

#ifdef ACL_DEVICE
  deviceVolumeKernelPrototype_.bindGlobals(*global.onDevice);
  deviceLocalFluxKernelPrototype_.bindGlobals(*global.onDevice);
  deviceFluxLocalAllKernelPrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Local<Cfg>::computeIntegral(real* timeIntegratedDoFs,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 double time,
                                 double timeStepWidth) {
  // assert alignments
#ifndef NDEBUG
  assert((reinterpret_cast<uintptr_t>(timeIntegratedDoFs)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(tmp.timeIntegratedAne)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>())) % Vectorsize == 0);
#endif

  alignas(Alignment) real qext[tensor::Qext<Cfg>::size()];

  kernel::volumeExt<Cfg> volKrnl = volumeKernelPrototype_;
  volKrnl.Qext = qext;
  volKrnl.I = timeIntegratedDoFs;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
    volKrnl.star(i) = data.template get<LTS::LocalIntegration>().starMatrices[i];
  }

  kernel::localFluxExt<Cfg> lfKrnl = localFluxKernelPrototype_;
  lfKrnl.Qext = qext;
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
                    qext,
                    timeIntegratedDoFs,
                    data,
                    tmp,
                    time,
                    timeStepWidth,
                    this->gravitationalAcceleration_,
                    this->initConds_);
  }

  kernel::local<Cfg> lKrnl = localKernelPrototype_;
  lKrnl.E = data.template get<LTS::LocalIntegration>().specific.E;
  lKrnl.Iane = tmp.timeIntegratedAne;
  lKrnl.Q = data.template get<LTS::Dofs>();
  lKrnl.Qane = data.template get<LTS::DofsAne>();
  lKrnl.Qext = qext;
  lKrnl.W = data.template get<LTS::LocalIntegration>().specific.W;
  lKrnl.w = data.template get<LTS::LocalIntegration>().specific.w;

  lKrnl.execute();
}

template <typename Cfg>
PerformanceEstimate
    Local<Cfg>::metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const {
  auto estimate = SEISSOL_KERNEL_ESTIMATE(seissol::kernel::volumeExt<Cfg>,
                                          seissol::kernel::gpu_volumeExt<Cfg>)();

#if defined(ACL_DEVICE) && defined(SEISSOL_DEVICE_COMBINE_LOCAL_FLUX)
  constexpr bool CombineLocalFlux = true;
#else
  constexpr bool CombineLocalFlux = false;
#endif

  if constexpr (CombineLocalFlux) {
    estimate += SEISSOL_KERNEL_ESTIMATE(seissol::kernel::fluxLocalAll<Cfg>,
                                        seissol::kernel::gpu_fluxLocalAll<Cfg>)();
  } else {
    estimate +=
        SEISSOL_KERNEL_ESTIMATE(seissol::kernel::local<Cfg>, seissol::kernel::gpu_local<Cfg>)();
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (faceTypes[face] != FaceType::DynamicRupture && !CombineLocalFlux) {
      estimate += SEISSOL_KERNEL_ESTIMATE(seissol::kernel::localFluxExt<Cfg>,
                                          seissol::kernel::gpu_localFluxExt<Cfg>)(face);
    }
    // the FLOPs of the kernels of the boundary condition of the face
    estimate += LocalBoundary<Cfg>::estimate(faceTypes[face], face);
  }

  // legacy memory estimate
  std::uint64_t reals = 0;

  // star matrices load
  reals += yateto::computeFamilySize<tensor::star<Cfg>>() + tensor::w<Cfg>::size() +
           tensor::W<Cfg>::size() + tensor::E<Cfg>::size();
  // flux solvers
  reals += 4 * tensor::AplusT<Cfg>::size();

  // DOFs write
  reals += tensor::Q<Cfg>::size() + tensor::Qane<Cfg>::size();

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

template <typename Cfg>
void Local<Cfg>::computeBatchedIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;
  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);

  // the kernels below run one after the other, on the same temporary memory
  const auto maxTmpMem = std::max(yateto::getMaxTmpMemRequired(deviceVolumeKernelPrototype_,
                                                               deviceLocalFluxKernelPrototype_,
                                                               deviceLocalKernelPrototype_,
                                                               deviceFluxLocalAllKernelPrototype_),
                                  boundary_.batchedTmpMemRequired());

  // the volume kernel runs for all cells, the others for some of them
  const auto maxNumElements =
      dataTable.contains(key) ? dataTable[key].get<real*>(inner_keys::Wp::Id::Dofs)->getSize() : 0;
  auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * maxNumElements) / sizeof(real));

  // Volume integral, into the extended DOFs
  if (dataTable.contains(key)) {
    auto& entry = dataTable[key];
    kernel::gpu_volumeExt<Cfg> volKrnl = deviceVolumeKernelPrototype_;

    volKrnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();

    volKrnl.I =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());
    volKrnl.Qext = entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr();

    SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, starMatrices);
    for (size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
      volKrnl.star(i) = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
      volKrnl.extraOffset_star(i) =
          SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, starMatrices, i);
    }
    volKrnl.linearAllocator.initialize(tmpMem.get());
    volKrnl.streamPtr = runtime.stream();
    volKrnl.execute();
  }

  // The boundary conditions with a nodal flux add it to the extended DOFs as well, which the local
  // integral folds into the DOFs and the memory variables below.
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    boundary_.applyBatched(
        face, dataTable, timeStepWidth, this->gravitationalAcceleration_, tmpMem.get(), runtime);
  }

#ifdef SEISSOL_DEVICE_COMBINE_LOCAL_FLUX
  // the local fluxes of all faces and the fold, in one kernel
  if (dataTable.contains(key)) {
    auto& entry = dataTable[key];
    auto krnl = deviceFluxLocalAllKernelPrototype_;

    krnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    krnl.Q = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
    krnl.Qane = entry.get<real*>(inner_keys::Wp::Id::DofsAne)->getDeviceDataPtr();
    krnl.Qext = entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr();
    krnl.Iane = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::IdofsAne)->getDeviceDataPtr());
    krnl.W = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_W = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.W);
    krnl.w = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_w = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.w);
    krnl.E = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_E = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.E);

    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.W);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.w);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.E);

    krnl.I =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());

    SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, nApNm1);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      krnl.AplusTAll(face) = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
      krnl.extraOffset_AplusTAll(face) =
          SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, nApNm1, face);
    }

    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  }
#else
  // deprecated code; kept for comparison reasons
  kernel::gpu_localFluxExt<Cfg> localFluxKrnl = deviceLocalFluxKernelPrototype_;
  kernel::gpu_local<Cfg> localKrnl = deviceLocalKernelPrototype_;

  // Local Flux Integral
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const ConditionalKey fluxKey(*KernelNames::LocalFlux, !FaceKinds::DynamicRupture, face);

    if (dataTable.contains(fluxKey)) {
      auto& entry = dataTable[fluxKey];
      localFluxKrnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
      localFluxKrnl.Qext = (entry.get<real*>(inner_keys::Wp::Id::DofsExt))->getDeviceDataPtr();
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
  }

  if (dataTable.contains(key)) {
    auto& entry = dataTable[key];

    localKrnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    localKrnl.Q = (entry.get<real*>(inner_keys::Wp::Id::Dofs))->getDeviceDataPtr();
    localKrnl.Qane = (entry.get<real*>(inner_keys::Wp::Id::DofsAne))->getDeviceDataPtr();
    localKrnl.Qext = const_cast<const real**>(
        (entry.get<real*>(inner_keys::Wp::Id::DofsExt))->getDeviceDataPtr());
    localKrnl.Iane = const_cast<const real**>(
        (entry.get<real*>(inner_keys::Wp::Id::IdofsAne))->getDeviceDataPtr());
    localKrnl.W = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    localKrnl.extraOffset_W = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.W);
    localKrnl.w = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    localKrnl.extraOffset_w = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.w);
    localKrnl.E = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    localKrnl.extraOffset_E = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.E);
    localKrnl.linearAllocator.initialize(tmpMem.get());
    localKrnl.streamPtr = runtime.stream();

    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.W);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.w);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.E);

    localKrnl.execute();
  }
#endif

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
  using namespace seissol::recording;

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    BatchTable* boundaryEntry = LocalBoundary<Cfg>::analyticalEntry(dataTable, face);
    if (boundaryEntry != nullptr) {
      auto& entry = *boundaryEntry;
      const auto numElements = boundary_.evaluateAnalyticalStates(
          face, entry, layer, time, timeStepWidth, this->initConds_, runtime);

      // The local integral has folded the extended DOFs already, so they take the nodal flux alone,
      // which is folded on its own, as the neighbor integral folds its fluxes; that one sets them
      // to zero before it adds to them.
      device::DeviceInstance::instance().algorithms().setToValue(
          entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr(),
          static_cast<real>(0.0),
          tensor::Qext<Cfg>::Size,
          numElements,
          runtime.stream());

      // as for the other device kernels of the local integral
      const auto auxTmpMemSize = std::max(boundary_.analyticalTmpMemRequired(),
                                          yateto::getMaxTmpMemRequired(deviceFoldKrnlPrototype_));
      auto auxTmpMem = runtime.memoryHandle<real>((auxTmpMemSize * numElements) / sizeof(real));

      boundary_.applyAnalyticalFlux(face, entry, numElements, auxTmpMem.get(), runtime);

      auto foldKrnl = deviceFoldKrnlPrototype_;
      foldKrnl.Qext = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr());
      foldKrnl.Q = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
      foldKrnl.Qane = entry.get<real*>(inner_keys::Wp::Id::DofsAne)->getDeviceDataPtr();
      foldKrnl.w = const_cast<const real**>(
          entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
      foldKrnl.extraOffset_w = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.w);
      SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.w);
      foldKrnl.linearAllocator.initialize(auxTmpMem.get());
      foldKrnl.streamPtr = runtime.stream();
      foldKrnl.numElements = numElements;
      foldKrnl.execute();
    }
  }
#else
  logError() << "No GPU implementation provided";
#endif // ACL_DEVICE
}

#define SEISSOL_INSTANTIATE(Cfg) template class Local<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCKANELASTIC(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearckanelastic
