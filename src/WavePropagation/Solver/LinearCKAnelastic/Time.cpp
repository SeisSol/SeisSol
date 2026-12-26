// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#include "Time.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/MemoryOps.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaceTraces.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels::solver::linearckanelastic {

template <typename Cfg>
void Time<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {}

template <typename Cfg>
void Spacetime<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  faceDerivativesKrnlPrototype_.bindGlobals(*global.onHost);
  fsgKernelPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  deviceKrnlPrototype_.bindGlobals(*global.onDevice);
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
                                 real* timeDerivativesOrSTP,
                                 bool updateDisplacement) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>())) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeIntegrated)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeDerivativesOrSTP)) % Vectorsize == 0 ||
         timeDerivativesOrSTP == nullptr);

  /*
   * compute ADER scheme.
   */
  // temporary result
  // TODO(David): move these temporary buffers into the Yateto kernel, maybe
  alignas(PagesizeStack) real temporaryBuffer[2][tensor::dQ<Cfg>::size(0)];

  // Only a small fraction of cells has the gravitational free surface boundary condition
  updateDisplacement &= [&] {
    bool anyOfResult = false;
    for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
      anyOfResult |=
          data.template get<LTS::CellInformation>().faceTypes[i] == FaceType::FreeSurfaceGravity;
    }
    return anyOfResult;
  }();

  // the gravitational free surface boundary condition reads every derivative, so
  // they have to stay around for the whole timestep
  alignas(PagesizeStack) real derivativesScratch[Solver<Cfg>::DerivativesSize];
  real* derivativesBuffer = timeDerivativesOrSTP;
  if (derivativesBuffer == nullptr && updateDisplacement) {
    derivativesBuffer = derivativesScratch;
  }

  real* dofs = data.template get<LTS::Dofs>();
  if (derivativesBuffer != nullptr) {
    if (updateDisplacement) {
      std::copy_n(dofs, tensor::dQ<Cfg>::size(0), derivativesBuffer);
    } else {
      streamstore(tensor::dQ<Cfg>::size(0), dofs, derivativesBuffer);
    }
  }

  kernel::derivative<Cfg> krnl = krnlPrototype_;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::heldBy(data.template get<LTS::LocalIntegration>()),
                             // the unknowns are the derivative of the order zero
                             kernels::operand<tensor::dQ>([&](std::size_t der) -> real* {
                               if (der == 0) {
                                 return dofs;
                               }
                               return derivativesBuffer != nullptr
                                          ? derivativesBuffer +
                                                yateto::computeFamilySize<tensor::dQ<Cfg>>(1, der)
                                          : temporaryBuffer[der % 2];
                             }),
                             kernels::operand<tensor::dQane>(data.template get<LTS::DofsAne>()),
                             kernels::operand<tensor::I>(timeIntegrated),
                             kernels::operand<tensor::Iane>(tmp.timeIntegratedAne),
                             // powers in the taylor-series expansion
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.execute();

  // Compute integrated displacement over time step if needed.
  if (updateDisplacement) {
    auto& bc = tmp.gravitationalFreeSurfaceBc;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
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

template <typename Cfg>
void Spacetime<Cfg>::computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                            std::size_t face,
                                            real* faceDerivatives) {
  kernel::faceDerivatives<Cfg> krnl = faceDerivativesKrnlPrototype_;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::dQ>(timeDerivativesOrSTP),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives));
  krnl.execute(face);
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernels::internal::runFaceBatches<Cfg>(
      deviceFaceDerivativesKrnlPrototype_,
      *KernelNames::FaceTrace,
      *ComputationKind::WithDerivatives,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        kernels::bindOperandsBatched<Cfg>(
            krnl,
            entry,
            kernels::operand<tensor::dQ>(inner_keys::Wp::Id::Derivatives),
            kernels::operand<tensor::faceDerivatives>(inner_keys::Wp::Id::FaceBuffer));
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
  auto estimate = SEISSOL_KERNEL_ESTIMATE(kernel::derivative<Cfg>, kernel::gpu_derivative<Cfg>)();

  // legacy memory estimate
  std::uint64_t reals = 0;

  // DOFs load, tDOFs load, tDOFs write
  reals += tensor::Q<Cfg>::size() + tensor::Qane<Cfg>::size() + 2 * tensor::I<Cfg>::size() +
           2 * tensor::Iane<Cfg>::size();
  // star matrices, source matrix
  reals += yateto::computeFamilySize<tensor::star<Cfg>>() + tensor::w<Cfg>::size() +
           tensor::W<Cfg>::size() + tensor::E<Cfg>::size();

  /// \todo incorporate derivatives

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

template <typename Cfg>
void Time<Cfg>::evaluate(const TimeCoefficients<Cfg>& coeffs,
                         const real* timeDerivativesOrSTP,
                         real timeEvaluated[tensor::I<Cfg>::size()]) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(timeDerivativesOrSTP)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeEvaluated)) % Vectorsize == 0);

  static_assert(tensor::I<Cfg>::size() == tensor::Q<Cfg>::size(),
                "Sizes of tensors I and Q must match");

  kernel::derivativeTaylorExpansionEla<Cfg> krnl;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::I>(timeEvaluated),
                             kernels::operand<tensor::dQ>(timeDerivativesOrSTP),
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                              const real* faceDerivatives,
                              real* faceTrace) {
  kernel::faceDerivativesAtTime<Cfg> krnl;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceNeighbor>(faceTrace),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives),
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.execute();
}

template <typename Cfg>
PerformanceEstimate Time<Cfg>::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::derivativeTaylorExpansionEla<Cfg>>();
}

template <typename Cfg>
void Time<Cfg>::evaluateTraceBatched(
    SEISSOL_GPU_PARAM const TimeCoefficients<Cfg>& coeffs,
    SEISSOL_GPU_PARAM const real** faceDerivatives,
    SEISSOL_GPU_PARAM real** faceTraces,
    SEISSOL_GPU_PARAM std::size_t numElements,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime<Cfg>::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime<Cfg> krnl;
  krnl.numElements = numElements;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceNeighbor>(faceTraces),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives),
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.streamPtr = runtime.stream();
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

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

  using namespace seissol::recording;
  /*
   * compute ADER scheme.
   */
  const ConditionalKey timeVolumeKernelKey(KernelNames::Time || KernelNames::Volume);
  if (dataTable.contains(timeVolumeKernelKey)) {
    kernel::gpu_derivative<Cfg> krnl = deviceKrnlPrototype_;
    kernels::bindOperandsBatched<Cfg>(
        krnl,
        dataTable[timeVolumeKernelKey],
        kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData),
        // TODO: compress
        kernels::operand<tensor::dQ>(inner_keys::Wp::Id::Derivatives),
        kernels::operand<tensor::dQane>(inner_keys::Wp::Id::DofsAne),
        kernels::operand<tensor::I>(inner_keys::Wp::Id::Idofs),
        kernels::operand<tensor::Iane>(inner_keys::Wp::Id::IdofsAne),
        kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
        // once it has formed the time integral, the kernel writes the volume term of the corrector
        // to the extended field, which the local kernel hands on to the field and the memory
        // variables together with the fluxes of the faces; the device has no volume kernel, but for
        // the cells that may be curved (CurvedSplit)
        kernels::operand<tensor::Qext>(inner_keys::Wp::Id::DofsExt),
        kernels::operand<tensor::power>(coeffs.state));
    kernels::runBatched<Cfg>(krnl, runtime);
  }

  // the displacement of the faces with the free surface with gravity, from the derivatives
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

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class Spacetime<Cfg>;                                                                   \
  template class Time<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCKANELASTIC(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearckanelastic
