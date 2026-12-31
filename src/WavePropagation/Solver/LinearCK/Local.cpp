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
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "WavePropagation/Solver/WeightAdjustment.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(ET)
GENERATE_HAS_MEMBER(sourceMatrix)
GENERATE_HAS_MEMBER(volumeFused)

namespace seissol::kernels::solver::linearck {

namespace {
/// Hands the volume kernel what it reads: the volume term the predictor of the cell formed
/// already, where the build forms it there (LocalTmp::volumeFused), or else the time integral
/// and the operator of the cell.
template <typename Cfg, typename KernelT>
void bindVolumeOperands(KernelT& krnl,
                        const Real<Cfg>* timeIntegratedDoFs,
                        LTS::Ref<Cfg>& data,
                        LocalTmp<Cfg>& tmp) {
  if constexpr (has_volumeFused<KernelT>::value) {
    krnl.volumeFused = tmp.volumeFused;
  } else {
    krnl.I = timeIntegratedDoFs;
    kernels::bindStarOperands<Cfg>(krnl, data.template get<LTS::LocalIntegration>());

    // Optional source term
    set_ET(krnl, get_ptr_sourceMatrix(data.template get<LTS::LocalIntegration>().specific));
    kernels::bindSourceOperands(krnl, data.template get<LTS::LocalIntegration>());
  }
}
} // namespace

template <typename Cfg>
void Local<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  volumeKernelPrototype_.bindGlobals(*global.onHost);
  faceTraceKernelPrototype_.bindGlobals(*global.onHost);
  curvedSplit_.setGlobalData(global);
  boundary_.setGlobalData(global);

#ifdef ACL_DEVICE
  faceOutputs_.setGlobalData(*global.onDevice);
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

  const auto& cellInformation = data.template get<LTS::CellInformation>();

  // the kernels add their products into Q term by term; into the DOFs, every one of these
  // additions would round at the size of the DOFs rather than of the update, so that the rounding
  // error of a step grows with the number of terms. So they go into a buffer, which is added once.
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};

  // A weight-adjusted cell lifts its face terms without material into its flux buffer, which
  // starts empty here and which the neighbour integral finishes (WeightAdjustable); the volume
  // term goes to the field, except where the cells may be curved: they form theirs through their
  // weight too (CurvedSplit).
  real* fluxTarget = update;
  if constexpr (WeightAdjustable<Cfg>) {
    static_assert(
        kernels::size<tensor::fluxBuffer<Cfg>>() == tensor::Q<Cfg>::size(),
        "the faces of a weight-adjusted cell lift into its flux buffer as into its field");
    if (cellInformation.weightAdjusted) {
      fluxTarget = data.template get<LTS::FluxBuffer>();
      std::fill_n(fluxTarget, kernels::size<tensor::fluxBuffer<Cfg>>(), static_cast<real>(0));
    }
  }
  assert(!AlwaysWeightAdjusted<Cfg> || cellInformation.weightAdjusted);

  if constexpr (!Curvilinear<Cfg>) {
    kernel::volume<Cfg> volKrnl = volumeKernelPrototype_;
    volKrnl.Q = update;
    bindVolumeOperands<Cfg>(volKrnl, timeIntegratedDoFs, data, tmp);
    volKrnl.execute();
  }

  // the trace of the time integral on every face, which the corrector of the cell reads together
  // with the one its neighbor writes there
  kernels::writeFaceTraces<Cfg>(faceTraceKernelPrototype_, timeIntegratedDoFs, data);

  if constexpr (Curvilinear<Cfg>) {
    curvedSplit_.apply(timeIntegratedDoFs, data, update);
  }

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
    SEISSOL_GPU_PARAM bool resetBuffers,
    SEISSOL_GPU_PARAM const Substeps<Cfg>& substeps,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;
  // The predictor has added the volume term to the field already (Spacetime::computeBatchedAder),
  // except where the cells may be curved: these form theirs below, through their weight
  // (CurvedSplit).
  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);

  // the boundary kernels below run on the same temporary memory
  const auto maxTmpMem = boundary_.batchedTmpMemRequired();

  // the batch of the predictor has every cell, so at least as many as any batch of faces
  const auto maxNumElements =
      dataTable.contains(key) ? dataTable[key].get<real*>(inner_keys::Wp::Id::Dofs)->getSize() : 0;
  auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * maxNumElements) / sizeof(real));

  // a weight-adjusted cell lifts its face terms into its flux buffer, which starts empty here and
  // which the neighbour integral finishes (WeightAdjustable); the flux kernels below write where
  // the batch says the faces of a cell lift into (inner_keys::Wp::Id::FluxTarget)
  WeightAdjustmentT<Cfg>::clearBatched(dataTable, runtime);

  // the trace of the time integral on every face, which the corrector of the cell reads together
  // with the one its neighbor writes there, and what else the cells leave on their faces
  faceOutputs_.writeBatched(dataTable, resetBuffers, substeps, runtime);
  boundary_.moveSurfaceBatched(dataTable, timeStepWidth, runtime);

  curvedSplit_.applyBatched(dataTable, runtime);

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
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
      const auto numElements = boundary_.evaluateAnalyticalStates(face,
                                                                  *entry,
                                                                  layer,
                                                                  time,
                                                                  timeStepWidth,
                                                                  this->initConds_,
                                                                  this->boundaryFaces_,
                                                                  runtime);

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
  if constexpr (Curvilinear<Cfg>) {
    estimate += decltype(curvedSplit_)::metrics();
  } else {
    // the device has no volume kernel: the predictor applies the volume term there
    estimate += PerformanceEstimate::fromKernel<seissol::kernel::volume<Cfg>>();
  }

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // the trace on every face; both sides of a face cost the same
    estimate += PerformanceEstimate::fromKernel<seissol::kernel::faceTrace<Cfg>>(face);

    // the FLOPs of the kernels of the boundary condition of the face
    estimate += LocalBoundary<Cfg>::estimate(faceTypes[face], face);
  }

  // legacy memory estimate
  std::uint64_t reals = 0;

  // star matrices load
  reals += yateto::computeFamilySize<tensor::star<Cfg>>();

  // DOFs write, traces write
  reals += tensor::Q<Cfg>::size() + Cell::NumFaces * tensor::faceTrace<Cfg>::size();

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg) template class Local<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCK(SEISSOL_INSTANTIATE)
SEISSOL_FOR_EACH_CONFIG_STP(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearck
