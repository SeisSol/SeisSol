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
#include "Core/Kernels/Operands.h"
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
#include "WavePropagation/Solver/Storage.h"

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
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/WeightAdjustment.h"

#include <Device/device.h>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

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
  deviceFaceTracesKernelPrototype_.bindGlobals(*global.onDevice);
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
    kernels::bindOperands<Cfg>(volKrnl,
                               kernels::operand<tensor::Qext>(qext),
                               kernels::operand<tensor::I>(timeIntegratedDoFs),
                               kernels::heldBy(data.template get<LTS::LocalIntegration>()));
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

  // (a cell that may be curved has nothing in the extended field, and adds its relaxation alone)
  kernel::local<Cfg> lKrnl = localKernelPrototype_;
  kernels::bindOperands<Cfg>(lKrnl,
                             kernels::operand<tensor::Q>(data.template get<LTS::Dofs>()),
                             kernels::operand<tensor::Qane>(data.template get<LTS::DofsAne>()),
                             kernels::operand<tensor::Qext>(qext),
                             kernels::operand<tensor::Iane>(tmp.timeIntegratedAne),
                             kernels::heldBy(data.template get<LTS::LocalIntegration>()));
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
    // the trace of the time integral on every face, which the corrector of the cell reads together
    // with the one its neighbor writes there
    kernels::writeFaceTracesBatched<Cfg>(deviceFaceTracesKernelPrototype_, dataTable, runtime);

    curvedSplit_.applyBatched(dataTable, runtime);

    // The boundary conditions with a nodal flux go where the faces of a cell lift into -- the
    // extended field, which the local kernel below hands on to the field and the memory variables,
    // or the flux buffer of a weight-adjusted cell.
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      boundary_.applyBatched(
          face, dataTable, timeStepWidth, this->gravitationalAcceleration_, runtime);
    }

    kernel::gpu_local<Cfg> localKrnl = deviceLocalKernelPrototype_;
    kernels::bindOperandsBatched<Cfg>(
        localKrnl,
        dataTable[key],
        kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
        kernels::operand<tensor::Qane>(inner_keys::Wp::Id::DofsAne),
        kernels::operand<tensor::Qext>(inner_keys::Wp::Id::DofsExt),
        kernels::operand<tensor::Iane>(inner_keys::Wp::Id::IdofsAne),
        kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData));
    kernels::runBatched<Cfg>(localKrnl, runtime);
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

      boundary_.applyAnalyticalFlux(face, entry, runtime);

      auto foldKrnl = deviceFoldKrnlPrototype_;
      kernels::bindOperandsBatched<Cfg>(
          foldKrnl,
          entry,
          kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
          kernels::operand<tensor::Qane>(inner_keys::Wp::Id::DofsAne),
          kernels::operand<tensor::Qext>(inner_keys::Wp::Id::DofsExt),
          kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData));
      kernels::runBatched<Cfg>(foldKrnl, runtime);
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
