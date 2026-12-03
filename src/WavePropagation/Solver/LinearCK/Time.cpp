// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#include "WavePropagation/Solver/LinearCK/Time.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/MemoryOps.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "GravitationalFreeSurfaceBC.h"
#include "Kernels/FaceTraces.h"
#include "Kernels/Precision.h"
#include "Kernels/StarOperands.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/LinearCK/Solver.h"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <stdint.h>
#include <utils/logger.h>
#include <yateto.h>
#include <yateto/InitTools.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

GENERATE_HAS_MEMBER(ET)
GENERATE_HAS_MEMBER(extraOffset_ET)
GENERATE_HAS_MEMBER(sourceMatrix)
GENERATE_HAS_MEMBER(volumeFused)

namespace seissol::kernels::solver::linearck {
void Spacetime::setGlobalData(const CompoundGlobalData& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  faceDerivativesKrnlPrototype_.bindGlobals(*global.onHost);
  fsgKernelPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);

  deviceKrnlPrototype_.bindGlobals(*global.onDevice);
  deviceFaceDerivativesKrnlPrototype_.bindGlobals(*global.onDevice);
  deviceFsgKernelPrototype_.bindGlobals(*global.onDevice);
#endif
}

void Spacetime::computeAder(const real* coeffs,
                            double timeStepWidth,
                            LTS::Ref& data,
                            LocalTmp& tmp,
                            real* timeIntegrated,
                            real* timeDerivatives,
                            bool updateDisplacement) {

  assert(reinterpret_cast<uintptr_t>(data.get<LTS::Dofs>()) % Vectorsize == 0);
  assert(reinterpret_cast<uintptr_t>(timeIntegrated) % Vectorsize == 0);
  assert(timeDerivatives == nullptr ||
         reinterpret_cast<uintptr_t>(timeDerivatives) % Vectorsize == 0);

  // Only a small fraction of cells has the gravitational free surface boundary condition
  updateDisplacement &= [&]() {
    bool anyOfResult = false;
    for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
      anyOfResult |= data.get<LTS::CellInformation>().faceTypes[i] == FaceType::FreeSurfaceGravity;
    }
    return anyOfResult;
  }();

  alignas(PagesizeStack) real temporaryBuffer[Solver::DerivativesSize];
  auto* derivativesBuffer = (timeDerivatives != nullptr) ? timeDerivatives : temporaryBuffer;

  kernel::derivative krnl = krnlPrototype_;
  kernels::bindStarOperands(krnl, data.get<LTS::LocalIntegration>());

  // Optional source term
  set_ET(krnl, get_ptr_sourceMatrix(data.get<LTS::LocalIntegration>().specific));
  kernels::bindSourceOperands(krnl, data.get<LTS::LocalIntegration>());

  krnl.dQ(0) = const_cast<real*>(data.get<LTS::Dofs>());
  for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
    krnl.dQ(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ>(1, i);
  }

  krnl.I = timeIntegrated;
  // powers in the taylor-series expansion
  for (std::size_t der = 0; der < ConvergenceOrder; ++der) {
    krnl.power(der) = coeffs[der];
  }
  // Where the build forms the volume term of the corrector in the chain, for the time integral it
  // forms, the chain hands it on; the corrector of the cell reads it from there.
  set_volumeFused(krnl, tmp.volumeFused);

  if (updateDisplacement) {
    // First derivative if needed later in kernel
    std::copy_n(data.get<LTS::Dofs>(), tensor::dQ::size(0), derivativesBuffer);
  } else if (timeDerivatives != nullptr) {
    // First derivative is not needed here but later
    // Hence stream it out
    streamstore(tensor::dQ::size(0), data.get<LTS::Dofs>(), derivativesBuffer);
  }

  krnl.execute();

  // Do not compute it like this if at interface
  // Compute integrated displacement over time step if needed.
  if (updateDisplacement) {
    auto& bc = tmp.gravitationalFreeSurfaceBc;
    for (std::size_t face = 0; face < 4; ++face) {
      if (data.get<LTS::FaceDisplacements>()[face] != nullptr &&
          data.get<LTS::CellInformation>().faceTypes[face] == FaceType::FreeSurfaceGravity) {
        bc.evaluate(face,
                    fsgKernelPrototype_,
                    data.get<LTS::BoundaryMapping>()[face],
                    data.get<LTS::FaceDisplacements>()[face],
                    tmp.nodalAvgDisplacements[face].data(),
                    derivativesBuffer,
                    coeffs,
                    timeStepWidth,
                    data.get<LTS::Material>());
      }
    }
  }
}

void Spacetime::computeBatchedAder(
    SEISSOL_GPU_PARAM const real* coeffs,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    SEISSOL_GPU_PARAM LocalTmp& tmp,
    SEISSOL_GPU_PARAM recording::ConditionalPointersToRealsTable& dataTable,
    SEISSOL_GPU_PARAM bool updateDisplacement,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernel::gpu_derivative derivativesKrnl = deviceKrnlPrototype_;

  const ConditionalKey timeVolumeKernelKey(KernelNames::Time || KernelNames::Volume);
  if (dataTable.find(timeVolumeKernelKey) != dataTable.end()) {
    auto& entry = dataTable[timeVolumeKernelKey];

    const auto numElements = (entry.get(inner_keys::Wp::Id::Dofs))->getSize();
    derivativesKrnl.numElements = numElements;
    derivativesKrnl.I = (entry.get(inner_keys::Wp::Id::Idofs))->getDeviceDataPtr();

    const auto** localIntegrationPtrs = const_cast<const real**>(
        (entry.get(inner_keys::Wp::Id::LocalIntegrationData))->getDeviceDataPtr());

    kernels::bindStarOperandsBatched(derivativesKrnl, localIntegrationPtrs);

    constexpr auto SourceMatrixOffset =
        offsetof(LocalIntegrationData, specific) +
        get_offset_sourceMatrix<decltype(LocalIntegrationData::specific)>();
    static_assert(SourceMatrixOffset % sizeof(real) == 0,
                  "SourceMatrixOffset is not dividable by the real size.");

    set_ET(derivativesKrnl, localIntegrationPtrs);
    set_extraOffset_ET(derivativesKrnl, SourceMatrixOffset / sizeof(real));
    kernels::bindSourceOperandsBatched(derivativesKrnl, localIntegrationPtrs);

    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
      derivativesKrnl.dQ(i) = (entry.get(inner_keys::Wp::Id::Derivatives))->getDeviceDataPtr();
      derivativesKrnl.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ>(1, i);
    }

    // the field at the start of the step, to which the kernel adds the volume term of the corrector
    // once it has formed the time integral; the device has no volume kernel
    derivativesKrnl.Q = (entry.get(inner_keys::Wp::Id::Dofs))->getDeviceDataPtr();

    const auto maxTmpMem = yateto::getMaxTmpMemRequired(derivativesKrnl);
    auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * numElements) / sizeof(real));

    for (std::size_t der = 0; der < ConvergenceOrder; ++der) {
      derivativesKrnl.power(der) = coeffs[der];
    }
    derivativesKrnl.linearAllocator.initialize(tmpMem.get());
    derivativesKrnl.streamPtr = runtime.stream();
    derivativesKrnl.execute();
  }

  if (updateDisplacement) {
    auto& bc = tmp.gravitationalFreeSurfaceBc;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      bc.evaluateOnDevice(
          face, deviceFsgKernelPrototype_, dataTable, timeStepWidth, device_, runtime);
    }
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

void Spacetime::computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                       std::size_t face,
                                       std::size_t side,
                                       real* faceDerivatives) {
  kernel::faceDerivatives krnl = faceDerivativesKrnlPrototype_;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
    krnl.dQ(i) = timeDerivativesOrSTP + yateto::computeFamilySize<tensor::dQ>(1, i);
  }
  kernels::bindFaceDerivatives(krnl, faceDerivatives);
  krnl.execute(face, side);
}

void Spacetime::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalPointersToRealsTable& dataTable,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernels::internal::runFaceBatches(
      deviceFaceDerivativesKrnlPrototype_,
      *KernelNames::FaceTrace,
      *ComputationKind::WithDerivatives,
      inner_keys::Wp::Id::FaceBuffer,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        auto** derivatives = const_cast<const real**>(
            entry.get(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr());
        for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
          krnl.dQ(i) = derivatives;
          krnl.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ>(1, i);
        }
        kernels::bindFaceDerivativesBatched(
            krnl, entry.get(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr());
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

PerformanceEstimate Spacetime::faceDerivativesMetrics() const {
  return PerformanceEstimate::fromKernel<kernel::faceDerivatives>(0, 0);
}

PerformanceEstimate Spacetime::metrics() const {
  auto estimate = PerformanceEstimate::fromKernel<kernel::derivative>();

  // legacy memory estimate
  std::uint64_t reals = 0;

  // DOFs load, tDOFs load, tDOFs write
  reals += tensor::Q::size() + 2 * tensor::I::size();
  // star matrices, source matrix
  reals += yateto::computeFamilySize<tensor::star>();

  /// \todo incorporate derivatives

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

void Time::evaluate(const real* coeffs,
                    const real* timeDerivatives,
                    real timeEvaluated[tensor::Q::size()]) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(timeDerivatives)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeEvaluated)) % Vectorsize == 0);

  static_assert(tensor::I::size() == tensor::Q::size(), "Sizes of tensors I and Q must match");

  kernel::derivativeTaylorExpansion krnl = evaluateKrnlPrototype_;
  krnl.I = timeEvaluated;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
    krnl.dQ(i) = timeDerivatives + yateto::computeFamilySize<tensor::dQ>(1, i);
    krnl.power(i) = coeffs[i];
  }
  krnl.execute();
}

void Time::evaluateTrace(const real* coeffs, const real* faceDerivatives, real* faceTrace) {
  kernel::faceDerivativesAtTime krnl;
  krnl.faceTraceNeighbor = faceTrace;
  kernels::bindFaceDerivatives(krnl, faceDerivatives);
  for (std::size_t i = 0; i < ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs[i];
  }
  krnl.execute();
}

void Time::evaluateTraceBatched(
    SEISSOL_GPU_PARAM const real* coeffs,
    SEISSOL_GPU_PARAM const real** faceDerivatives,
    SEISSOL_GPU_PARAM real** faceTraces,
    SEISSOL_GPU_PARAM std::size_t numElements,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime krnl;
  krnl.numElements = numElements;
  krnl.faceTraceNeighbor = faceTraces;
  kernels::bindFaceDerivativesBatched(krnl, faceDerivatives);
  for (std::size_t i = 0; i < ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs[i];
  }
  krnl.streamPtr = runtime.stream();
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

PerformanceEstimate Time::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::derivativeTaylorExpansion>();
}

void Time::setGlobalData(const CompoundGlobalData& global) {
  evaluateKrnlPrototype_.bindGlobals(*global.onHost);
}

} // namespace seissol::kernels::solver::linearck
