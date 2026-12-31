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
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CurvedSplit.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/LocalBoundary.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/Substeps.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/WeightAdjustment.h"

#include <Device/device.h>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(E)

namespace seissol::kernels::solver::linearckanelastic {

template <typename Cfg>
void Local<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  volumeKernelPrototype_.bindGlobals(*global.onHost);
  faceTraceKernelPrototype_.bindGlobals(*global.onHost);
  // the relaxation reads constants too where it is formed at the samples
  localKernelPrototype_.bindGlobals(*global.onHost);
  curvedSplit_.setGlobalData(global);

  boundary_.setGlobalData(global);

#ifdef ACL_DEVICE
  faceOutputs_.setGlobalData(*global.onDevice);
  deviceLocalKernelPrototype_.bindGlobals(*global.onDevice);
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

  const auto& cellInformation = data.template get<LTS::CellInformation>();

  alignas(Alignment) real qext[tensor::Qext<Cfg>::size()];

  // A weight-adjusted cell lifts its face terms without material into its flux buffer, which
  // starts empty here and which the neighbour integral finishes and hands to the field and the
  // memory variables (WeightAdjustable); the volume term goes there through the extended field,
  // except where the cells may be curved: they form theirs through their weight too (CurvedSplit).
  real* fluxTarget = qext;
  if constexpr (WeightAdjustable<Cfg>) {
    static_assert(kernels::size<tensor::fluxBuffer<Cfg>>() == tensor::Qext<Cfg>::size(),
                  "the faces of a weight-adjusted cell lift into its flux buffer as into the "
                  "extended field");
    if (cellInformation.weightAdjusted) {
      fluxTarget = data.template get<LTS::FluxBuffer>();
      std::fill_n(fluxTarget, kernels::size<tensor::fluxBuffer<Cfg>>(), static_cast<real>(0));
    }
  }
  assert(!AlwaysWeightAdjusted<Cfg> || cellInformation.weightAdjusted);

  if constexpr (Curvilinear<Cfg>) {
    curvedSplit_.apply(timeIntegratedDoFs, data, data.template get<LTS::Dofs>());
  } else {
    kernel::volumeExt<Cfg> volKrnl = volumeKernelPrototype_;
    volKrnl.Qext = qext;
    volKrnl.I = timeIntegratedDoFs;
    kernels::bindStarOperands<Cfg>(volKrnl, data.template get<LTS::LocalIntegration>());
    volKrnl.execute();
  }

  // the trace of the time integral on every face, which the corrector of the cell reads together
  // with the one its neighbor writes there
  kernels::writeFaceTraces<Cfg>(faceTraceKernelPrototype_, timeIntegratedDoFs, data);

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // the boundary condition of the face, if the local integral computes it
    boundary_.apply(face,
                    fluxTarget,
                    timeIntegratedDoFs,
                    data,
                    tmp,
                    time,
                    timeStepWidth,
                    this->gravitationalAcceleration_,
                    this->initConds_,
                    this->boundaryFaces_);
  }

  kernel::local<Cfg> lKrnl = localKernelPrototype_;
  // where the material varies inside the cell, the relaxation is formed from what it says at the
  // sample points and the kernel takes no matrix at all
  set_E(lKrnl, data.template get<LTS::LocalIntegration>().specific.E);
  kernels::bindSourceOperands(lKrnl, data.template get<LTS::LocalIntegration>());
  lKrnl.Iane = tmp.timeIntegratedAne;
  lKrnl.Q = data.template get<LTS::Dofs>();
  lKrnl.Qane = data.template get<LTS::DofsAne>();
  lKrnl.W = data.template get<LTS::LocalIntegration>().specific.W;
  // a cell that may be curved has nothing in the extended field, and adds its relaxation alone here
  if constexpr (!Curvilinear<Cfg>) {
    lKrnl.Qext = qext;
    lKrnl.w = data.template get<LTS::LocalIntegration>().specific.w;
  }

  lKrnl.execute();
}

template <typename Cfg>
PerformanceEstimate
    Local<Cfg>::metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const {
  PerformanceEstimate estimate;
  if constexpr (Curvilinear<Cfg>) {
    estimate += decltype(curvedSplit_)::metrics();
  } else {
    // the device has no volume kernel: the predictor applies the volume term there
    estimate += PerformanceEstimate::fromKernel<seissol::kernel::volumeExt<Cfg>>();
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // the trace on every face; both sides of a face cost the same
    estimate += PerformanceEstimate::fromKernel<seissol::kernel::faceTrace<Cfg>>(face);
    // the FLOPs of the kernels of the boundary condition of the face
    estimate += LocalBoundary<Cfg>::estimate(faceTypes[face], face);
  }

  estimate +=
      SEISSOL_KERNEL_ESTIMATE(seissol::kernel::local<Cfg>, seissol::kernel::gpu_local<Cfg>)();

  // legacy memory estimate
  std::uint64_t reals = 0;

  // star matrices load
  reals += yateto::computeFamilySize<tensor::star<Cfg>>() + tensor::w<Cfg>::size() +
           tensor::W<Cfg>::size() + tensor::E<Cfg>::size();

  // DOFs write, traces write
  reals += tensor::Q<Cfg>::size() + tensor::Qane<Cfg>::size() +
           Cell::NumFaces * tensor::faceTrace<Cfg>::size();

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

template <typename Cfg>
void Local<Cfg>::computeBatchedIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM bool resetBuffers,
    SEISSOL_GPU_PARAM const Substeps<Cfg>& substeps,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;

  // A weight-adjusted cell lifts its face terms into its flux buffer, which starts empty here and
  // which the neighbour integral finishes (WeightAdjustable); the volume term goes to the field
  // and the memory variables through the extended field either way.
  WeightAdjustmentT<Cfg>::clearBatched(dataTable, runtime);

  // The predictor has written the volume term to the extended field already
  // (Spacetime::computeBatchedAder), except where the cells may be curved: these form theirs below,
  // through their weight (CurvedSplit).
  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
  if (dataTable.contains(key)) {
    auto& entry = dataTable[key];
    const auto numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();

    kernel::gpu_local<Cfg> localKrnl = deviceLocalKernelPrototype_;
    // the kernels below run one after the other, on the same temporary memory
    auto tmpMem = runtime.memoryHandle<real>(
        (std::max(yateto::getMaxTmpMemRequired(localKrnl), boundary_.batchedTmpMemRequired()) *
         numElements) /
        sizeof(real));

    // the trace of the time integral on every face, which the corrector of the cell reads together
    // with the one its neighbor writes there, and what else the cells leave on their faces
    faceOutputs_.writeBatched(dataTable, resetBuffers, substeps, runtime);
    boundary_.moveSurfaceBatched(dataTable, timeStepWidth, runtime);

    curvedSplit_.applyBatched(dataTable, runtime);

    // The boundary conditions with a nodal flux go where the faces of a cell lift into -- the
    // extended field, which the local kernel below hands on to the field and the memory variables,
    // or the flux buffer of a weight-adjusted cell.
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      boundary_.applyBatched(
          face, dataTable, timeStepWidth, this->gravitationalAcceleration_, tmpMem.get(), runtime);
    }

    localKrnl.numElements = numElements;
    const auto data = [&](auto id) { return entry.template get<real*>(id)->getBatchData(); };
    SEISSOL_BIND_BATCH(localKrnl, Q, data(inner_keys::Wp::Id::Dofs), 0);
    SEISSOL_BIND_BATCH(localKrnl, Qane, data(inner_keys::Wp::Id::DofsAne), 0);
    SEISSOL_BIND_BATCH(localKrnl, Iane, data(inner_keys::Wp::Id::IdofsAne), 0);

    const auto localIntegration = data(inner_keys::Wp::Id::LocalIntegrationData);
    SEISSOL_BIND_BATCH(
        localKrnl, W, localIntegration, SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.W));
    if constexpr (!Curvilinear<Cfg>) {
      SEISSOL_BIND_BATCH(localKrnl, Qext, data(inner_keys::Wp::Id::DofsExt), 0);
      SEISSOL_BIND_BATCH(
          localKrnl, w, localIntegration, SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.w));
    }
    // where the material varies inside the cell, the relaxation is formed from what it says at
    // the sample points and the kernel takes no matrix at all
    if constexpr (requires { localKrnl.E; }) {
      SEISSOL_BIND_BATCH(
          localKrnl, E, localIntegration, SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.E));
    }
    kernels::bindSourceOperandsBatched<Cfg>(localKrnl, localIntegration);
    localKrnl.linearAllocator.initialize(tmpMem.get());
    localKrnl.streamPtr = runtime.stream();

    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.W);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.w);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.E);

    localKrnl.execute();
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
  using namespace seissol::recording;

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    BatchTable* boundaryEntry = LocalBoundary<Cfg>::analyticalEntry(dataTable, face);
    if (boundaryEntry != nullptr) {
      auto& entry = *boundaryEntry;
      const auto numElements = boundary_.evaluateAnalyticalStates(
          face, entry, layer, time, timeStepWidth, this->initConds_, this->boundaryFaces_, runtime);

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
