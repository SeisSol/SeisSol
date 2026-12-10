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
#include "WavePropagation/Solver/LinearCKAnelastic/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/CellData.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(E)
GENERATE_HAS_MEMBER(extraOffset_E)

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

  kernel::derivative<Cfg> krnl = krnlPrototype_;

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

  krnl.dQ(0) = const_cast<real*>(data.template get<LTS::Dofs>());
  if (derivativesBuffer != nullptr) {
    if (updateDisplacement) {
      std::copy_n(data.template get<LTS::Dofs>(), tensor::dQ<Cfg>::size(0), derivativesBuffer);
    } else {
      streamstore(tensor::dQ<Cfg>::size(0), data.template get<LTS::Dofs>(), derivativesBuffer);
    }
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      krnl.dQ(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
  } else {
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      krnl.dQ(i) = temporaryBuffer[i % 2];
    }
  }

  krnl.dQane(0) = const_cast<real*>(data.template get<LTS::DofsAne>());

  krnl.I = timeIntegrated;
  krnl.Iane = tmp.timeIntegratedAne;

  kernels::bindStarOperands<Cfg>(krnl, data.template get<LTS::LocalIntegration>());
  krnl.w = data.template get<LTS::LocalIntegration>().specific.w;
  krnl.W = data.template get<LTS::LocalIntegration>().specific.W;
  // where the material varies inside the cell, the relaxation is formed from what it says at the
  // sample points and the kernel takes no matrix at all
  set_E(krnl, data.template get<LTS::LocalIntegration>().specific.E);
  kernels::bindSourceOperands(krnl, data.template get<LTS::LocalIntegration>());

  // powers in the taylor-series expansion
  for (std::size_t der = 0; der < Cfg::ConvergenceOrder; ++der) {
    krnl.power(der) = coeffs.state[der];
  }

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
                                            std::size_t side,
                                            real* faceDerivatives) {
  kernel::faceDerivatives<Cfg> krnl = faceDerivativesKrnlPrototype_;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    krnl.dQ(i) = timeDerivativesOrSTP + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
  }
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
  krnl.execute(face, side);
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
      inner_keys::Wp::Id::FaceBuffer,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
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
  // both sides of a face cost the same
  return PerformanceEstimate::fromKernel<kernel::faceDerivatives<Cfg>>(0, 0);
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
  krnl.I = timeEvaluated;
  const real* der = timeDerivativesOrSTP;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    krnl.dQ(i) = der;
    der += tensor::dQ<Cfg>::size(i);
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
  krnl.faceTraceNeighbor = faceTraces;
  kernels::bindFaceDerivativesBatched<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
  }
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
    auto& entry = dataTable[timeVolumeKernelKey];

    const auto numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    krnl.numElements = numElements;
    krnl.I = entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr();
    krnl.Iane = entry.get<real*>(inner_keys::Wp::Id::IdofsAne)->getDeviceDataPtr();

    std::size_t derivativesOffset = tensor::dQ<Cfg>::size(0);
    krnl.dQ(0) = entry.get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr();
    krnl.dQane(0) =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::DofsAne)->getDeviceDataPtr());
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      krnl.dQ(i) = entry.get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr();
      krnl.extraOffset_dQ(i) = derivativesOffset;
      // TODO: compress
      derivativesOffset += tensor::dQ<Cfg>::size(i);
    }
    krnl.Q =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr());
    // once it has formed the time integral, the kernel writes the volume term of the corrector to
    // the extended field, which the local kernel hands on to the field and the memory variables
    // together with the fluxes of the faces; the device has no volume kernel
    krnl.Qext = entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr();

    kernels::bindStarOperandsBatched<Cfg>(
        krnl,
        const_cast<const real**>(
            entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr()));

    krnl.W = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_W = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.W);
    krnl.w = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_w = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.w);
    // the relaxation in whichever shape the cells carry it, see computeAder
    set_E(krnl,
          const_cast<const real**>(
              entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr()));
    set_extraOffset_E(krnl, SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.E));
    kernels::bindSourceOperandsBatched<Cfg>(
        krnl,
        const_cast<const real**>(
            entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr()));

    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.W);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.w);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.E);

    for (std::size_t der = 0; der < Cfg::ConvergenceOrder; ++der) {
      // update scalar for this derivative
      krnl.power(der) = coeffs.state[der];
    }

    krnl.streamPtr = runtime.stream();
    krnl.execute();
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
