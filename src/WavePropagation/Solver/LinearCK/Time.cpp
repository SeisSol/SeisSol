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
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/MemoryOps.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/LinearCK/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <yateto.h>
#include <yateto/InitTools.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "WavePropagation/Solver/CellData.h"

#include <array>
#include <cstddef>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(ET)
GENERATE_HAS_MEMBER(sourceMatrix)
GENERATE_HAS_MEMBER(volumeFused)

namespace seissol::kernels::solver::linearck {
template <typename Cfg>
void Spacetime<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  faceDerivativesKrnlPrototype_.bindGlobals(*global.onHost);
  fsgKernelPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);

  deviceKrnlPrototype_.bindGlobals(*global.onDevice);
  if constexpr (JoinsStepsOnDevice) {
    deviceJoinedStepKrnlPrototype_.bindGlobals(*global.onDevice);
  }
  deviceFaceDerivativesKrnlPrototype_.bindGlobals(*global.onDevice);
  deviceFsgKernelPrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Spacetime<Cfg>::computeAder(const StepCoefficients<Cfg>& coeffs,
                                 double timeStepWidth,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 real* timeIntegrated,
                                 real* timeDerivatives,
                                 bool updateDisplacement) {

  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);
  assert(reinterpret_cast<uintptr_t>(timeIntegrated) % Vectorsize == 0);
  assert(timeDerivatives == nullptr ||
         reinterpret_cast<uintptr_t>(timeDerivatives) % Vectorsize == 0);

  // Only a small fraction of cells has the gravitational free surface boundary condition
  updateDisplacement &= [&] {
    bool anyOfResult = false;
    for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
      anyOfResult |=
          data.template get<LTS::CellInformation>().faceTypes[i] == FaceType::FreeSurfaceGravity;
    }
    return anyOfResult;
  }();

  // The derivatives leave the kernel only where somebody reads them: what the caller writes on the
  // faces from timeDerivatives, or the condition of the free surface with gravity below.
  alignas(PagesizeStack) real temporaryBuffer[Solver<Cfg>::DerivativesSize];
  real* derivativesBuffer = timeDerivatives;
  if (derivativesBuffer == nullptr && updateDisplacement) {
    derivativesBuffer = temporaryBuffer;
  }

  kernel::derivative<Cfg> krnl = krnlPrototype_;
  kernels::bindStarOperands<Cfg>(krnl, data.template get<LTS::LocalIntegration>());

  // Optional source term
  set_ET(krnl, get_ptr_sourceMatrix(data.template get<LTS::LocalIntegration>().specific));
  kernels::bindSourceOperands(krnl, data.template get<LTS::LocalIntegration>());

  krnl.dQ(0) = const_cast<real*>(data.template get<LTS::Dofs>());
  if (derivativesBuffer != nullptr) {
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      krnl.dQ(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
  }

  krnl.I = timeIntegrated;
  // powers in the taylor-series expansion
  for (std::size_t der = 0; der < Cfg::ConvergenceOrder; ++der) {
    krnl.power(der) = coeffs.state[der];
  }
  // Where the build forms the volume term of the corrector in the chain, for the time integral it
  // forms, the chain hands it on; the corrector of the cell reads it from there.
  set_volumeFused(krnl, tmp.volumeFused);

  if (updateDisplacement) {
    // First derivative if needed later in kernel
    std::copy_n(data.template get<LTS::Dofs>(), tensor::dQ<Cfg>::size(0), derivativesBuffer);
  } else if (timeDerivatives != nullptr) {
    // First derivative is not needed here but later
    // Hence stream it out
    streamstore(tensor::dQ<Cfg>::size(0), data.template get<LTS::Dofs>(), derivativesBuffer);
  }

  // the second member keeps the derivatives in the kernel
  krnl.execute(derivativesBuffer != nullptr ? 0 : 1);

  // Do not compute it like this if at interface
  // Compute integrated displacement over time step if needed.
  if (updateDisplacement) {
    auto& bc = tmp.gravitationalFreeSurfaceBc;
    for (std::size_t face = 0; face < 4; ++face) {
      // a face of the free surface with gravity keeps its displacement in the storage of the
      // surface, and the data of its condition in the one of its type
      const auto surfaceSlot = data.template get<LTS::SurfaceSlots>()[face];
      if (surfaceSlot != LTS::NoSurfaceSlot &&
          data.template get<LTS::CellInformation>().faceTypes[face] ==
              FaceType::FreeSurfaceGravity) {
        assert(this->boundaryFaces_.displacements != nullptr);
        bc.evaluate(face,
                    fsgKernelPrototype_,
                    this->boundaryFaces_.gravity[data.template get<LTS::BoundarySlots>()[face]],
                    this->boundaryFaces_.displacements[surfaceSlot],
                    tmp.nodalAvgDisplacements[face].data(),
                    derivativesBuffer,
                    coeffs.data(),
                    timeStepWidth,
                    data.template get<LTS::Material>());
      }
    }
  }
}

#ifdef ACL_DEVICE
template <typename Cfg>
template <typename KernelT, typename BindT>
void Spacetime<Cfg>::predictCells(const KernelT& prototype,
                                  const StepCoefficients<Cfg>& coeffs,
                                  recording::ConditionalTable& dataTable,
                                  recording::ConditionalTable& table,
                                  seissol::parallel::runtime::StreamRuntime& runtime,
                                  const BindT& bind) {
  using namespace seissol::recording;

  const ConditionalKey timeVolumeKernelKey(KernelNames::Time || KernelNames::Volume);
  if (!dataTable.contains(timeVolumeKernelKey)) {
    return;
  }

  // the cells of `batch`, or without a list of them all of the layer
  const auto predict = [&](void* stream, std::size_t member, BatchTable& batch) {
    auto& layer = dataTable[timeVolumeKernelKey];
    KernelT krnl = prototype;
    if constexpr (requires { krnl.elementIndices; }) {
      auto* cells = batch.get<unsigned>(inner_keys::Indices::Id::Cells);
      krnl.elementIndices = cells->getDeviceDataPtr();
      krnl.numElements = cells->getSize();
    } else {
      krnl.numElements = batch.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    }
    SEISSOL_BIND_BATCH(krnl, I, layer.get<real*>(inner_keys::Wp::Id::Idofs)->getBatchData(), 0);

    const auto localIntegration =
        layer.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getBatchData();

    kernels::bindStarOperandsBatched<Cfg>(krnl, localIntegration);

    constexpr auto SourceMatrixOffset =
        offsetof(LocalIntegrationData<Cfg>, specific) +
        get_offset_sourceMatrix<decltype(LocalIntegrationData<Cfg>::specific)>();
    static_assert(SourceMatrixOffset % sizeof(real) == 0,
                  "SourceMatrixOffset is not dividable by the real size.");

    if constexpr (requires { krnl.ET; }) {
      SEISSOL_BIND_BATCH(krnl, ET, localIntegration, SourceMatrixOffset / sizeof(real));
    }
    kernels::bindSourceOperandsBatched<Cfg>(krnl, localIntegration);

    if (member == 0) {
      // a table with one pointer for each of these cells
      const auto derivatives = batch.get<real*>(inner_keys::Wp::Id::Derivatives)->getBatchData();
      for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
        SEISSOL_BIND_BATCH(
            krnl, dQ, derivatives, yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i), i);
      }
    }

    // the field at the start of the step, to which the kernel adds the volume term of the corrector
    // once it has formed the time integral; the device has no volume kernel
    SEISSOL_BIND_BATCH(krnl, Q, layer.get<real*>(inner_keys::Wp::Id::Dofs)->getBatchData(), 0);

    for (std::size_t der = 0; der < Cfg::ConvergenceOrder; ++der) {
      krnl.power(der) = coeffs.state[der];
    }
    bind(krnl, layer, batch);

    auto* tmpMem =
        device_.api().allocMemAsync(yateto::getMaxTmpMemRequired(krnl) * krnl.numElements, stream);
    krnl.linearAllocator.initialize(static_cast<real*>(tmpMem));
    krnl.streamPtr = stream;
    krnl.execute(member);
    device_.api().freeMemAsync(tmpMem, stream);
  };

  if constexpr (Spacetime<Cfg>::KeepsDerivativesOnDevice) {
    // the cells of the two members are different ones, so the two run side by side
    const std::array<ConditionalKey, 2> keys{
        ConditionalKey(*KernelNames::Time, *ComputationKind::WithDerivatives),
        ConditionalKey(*KernelNames::Time, *ComputationKind::WithoutDerivatives)};
    runtime.envMany(
        keys.size(),
        [&](void* stream, std::size_t member) { predict(stream, member, table[keys[member]]); },
        [&](std::size_t member) { return table.contains(keys[member]); });
  } else {
    runtime.env([&](void* stream) { predict(stream, 0, table[timeVolumeKernelKey]); });
  }
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedJoinedStep(const StepCoefficients<Cfg>& coeffs,
                                              recording::ConditionalTable& dataTable,
                                              recording::ConditionalTable& joined,
                                              seissol::parallel::runtime::StreamRuntime& runtime)
  requires JoinsStepsOnDevice
{
  using namespace seissol::recording;
  predictCells(
      deviceJoinedStepKrnlPrototype_,
      coeffs,
      dataTable,
      joined,
      runtime,
      [](auto& krnl, BatchTable& layer, BatchTable& batch) {
        kernels::bindTracesBatched<Cfg>(krnl, batch);
        const auto localIntegration =
            layer.template get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getBatchData();
        if constexpr (FactoredFlux<Cfg>) {
          kernels::bindFluxNumbersBatched<Cfg>(krnl, localIntegration);
        } else {
          kernels::bindFaceCorrectorOperandsBatched<Cfg>(krnl, localIntegration);
        }
      });
}
#endif

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedAder(
    SEISSOL_GPU_PARAM const StepCoefficients<Cfg>& coeffs,
    SEISSOL_GPU_PARAM double timeStepWidth,
    LTS::Layer& /*layer*/,
    SEISSOL_GPU_PARAM LocalTmp<Cfg>& tmp,
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM bool updateDisplacement,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  predictCells(deviceKrnlPrototype_,
               coeffs,
               dataTable,
               dataTable,
               runtime,
               [](auto& /*krnl*/, auto& /*layer*/, auto& /*batch*/) {});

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

template <typename Cfg>
void Spacetime<Cfg>::computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                            std::size_t face,
                                            real* faceDerivatives) {
  kernel::faceDerivatives<Cfg> krnl = faceDerivativesKrnlPrototype_;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    krnl.dQ(i) = timeDerivativesOrSTP + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
  }
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
  krnl.execute(face);
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM std::size_t face,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernels::internal::runFaceBatch<Cfg>(
      deviceFaceDerivativesKrnlPrototype_,
      kernels::faceDerivativesKey(face),
      face,
      inner_keys::Wp::Id::FaceBuffer,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry) {
        auto** derivatives = const_cast<const real**>(
            entry.template get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr());
        for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
          krnl.dQ(i) = derivatives;
          krnl.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
        }
        kernels::bindFaceDerivativesBatched<Cfg>(
            krnl, entry.template get<real*>(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr());
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate Spacetime<Cfg>::faceDerivativesMetrics() const {
  // every face costs the same
  return PerformanceEstimate::fromKernel<kernel::faceDerivatives<Cfg>>(0);
}

template <typename Cfg>
PerformanceEstimate Spacetime<Cfg>::metrics() const {
  // (both members do the same operations)
  auto estimate = SEISSOL_KERNEL_ESTIMATE(kernel::derivative<Cfg>, kernel::gpu_derivative<Cfg>)(0);

  // legacy memory estimate
  std::uint64_t reals = 0;

  // DOFs load, tDOFs load, tDOFs write
  reals += tensor::Q<Cfg>::size() + 2 * tensor::I<Cfg>::size();
  // star matrices, source matrix
  reals += yateto::computeFamilySize<tensor::star<Cfg>>();

  /// \todo incorporate derivatives

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

template <typename Cfg>
void Time<Cfg>::evaluate(const TimeCoefficients<Cfg>& coeffs,
                         const real* timeDerivatives,
                         real timeEvaluated[tensor::I<Cfg>::size()]) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(timeDerivatives)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeEvaluated)) % Vectorsize == 0);

  static_assert(tensor::I<Cfg>::size() == tensor::Q<Cfg>::size(),
                "Sizes of tensors I and Q must match");

  kernel::derivativeTaylorExpansion<Cfg> krnl = evaluateKrnlPrototype_;
  krnl.I = timeEvaluated;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    krnl.dQ(i) = timeDerivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    krnl.power(i) = coeffs.state[i];
  }
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                              const real* faceDerivatives,
                              real* faceTrace) {
  kernel::faceDerivativesAtTime<Cfg> krnl;
  krnl.faceTraceNeighbor = faceTrace;
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
  }
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTraceBatched(SEISSOL_GPU_PARAM const TimeCoefficients<Cfg>& coeffs,
                                     SEISSOL_GPU_PARAM const real** faceDerivatives,
                                     SEISSOL_GPU_PARAM real** faceTraces,
                                     SEISSOL_GPU_PARAM std::size_t numElements,
                                     SEISSOL_GPU_PARAM void* stream) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime<Cfg>::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime<Cfg> krnl;
  krnl.numElements = numElements;
  krnl.faceTraceNeighbor = faceTraces;
  kernels::bindFaceDerivativesBatched<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
  }
  krnl.streamPtr = stream;
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate Time<Cfg>::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::derivativeTaylorExpansion<Cfg>>();
}

template <typename Cfg>
void Time<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  evaluateKrnlPrototype_.bindGlobals(*global.onHost);
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class Spacetime<Cfg>;                                                                   \
  template class Time<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCK(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearck
