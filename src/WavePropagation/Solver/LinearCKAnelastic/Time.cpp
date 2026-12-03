// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#include "Time.h"

#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/MemoryOps.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/init.h"
#include "Kernels/FaceTraces.h"
#include "Kernels/StarOperands.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <stdint.h>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#endif

#ifndef NDEBUG
extern long long libxsmm_num_total_flops;
#endif

GENERATE_HAS_MEMBER(E)
GENERATE_HAS_MEMBER(extraOffset_E)

namespace seissol::kernels::solver::linearckanelastic {

void Time::setGlobalData(const CompoundGlobalData& global) {}

void Spacetime::setGlobalData(const CompoundGlobalData& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  faceDerivativesKrnlPrototype_.bindGlobals(*global.onHost);
  fsgKernelPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  deviceKrnlPrototype_.bindGlobals(*global.onDevice);
  deviceFaceDerivativesKrnlPrototype_.bindGlobals(*global.onDevice);
#endif
}

void Spacetime::computeAder(const real* coeffs,
                            double timeStepWidth,
                            LTS::Ref& data,
                            LocalTmp& tmp,
                            real* timeIntegrated,
                            real* timeDerivativesOrSTP,
                            bool updateDisplacement) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(data.get<LTS::Dofs>())) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeIntegrated)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeDerivativesOrSTP)) % Vectorsize == 0 ||
         timeDerivativesOrSTP == nullptr);

  /*
   * compute ADER scheme.
   */
  // temporary result
  // TODO(David): move these temporary buffers into the Yateto kernel, maybe
  alignas(PagesizeStack) real temporaryBuffer[2][tensor::dQ::size(0)];
  alignas(PagesizeStack) real temporaryBufferExt[2][tensor::dQext::size(1)];
  alignas(PagesizeStack) real temporaryBufferAne[2][tensor::dQane::size(0)];

  kernel::derivative krnl = krnlPrototype_;

  // Only a small fraction of cells has the gravitational free surface boundary condition
  updateDisplacement &= [&]() {
    bool anyOfResult = false;
    for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
      anyOfResult |= data.get<LTS::CellInformation>().faceTypes[i] == FaceType::FreeSurfaceGravity;
    }
    return anyOfResult;
  }();

  // the gravitational free surface boundary condition reads every derivative, so
  // they have to stay around for the whole timestep
  alignas(PagesizeStack) real derivativesScratch[Solver::DerivativesSize];
  real* derivativesBuffer = timeDerivativesOrSTP;
  if (derivativesBuffer == nullptr && updateDisplacement) {
    derivativesBuffer = derivativesScratch;
  }

  krnl.dQ(0) = const_cast<real*>(data.get<LTS::Dofs>());
  if (derivativesBuffer != nullptr) {
    if (updateDisplacement) {
      std::copy_n(data.get<LTS::Dofs>(), tensor::dQ::size(0), derivativesBuffer);
    } else {
      streamstore(tensor::dQ::size(0), data.get<LTS::Dofs>(), derivativesBuffer);
    }
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
      krnl.dQ(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ>(1, i);
    }
  } else {
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
      krnl.dQ(i) = temporaryBuffer[i % 2];
    }
  }

  krnl.dQane(0) = const_cast<real*>(data.get<LTS::DofsAne>());
  for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
    krnl.dQane(i) = temporaryBufferAne[i % 2];
    krnl.dQext(i) = temporaryBufferExt[i % 2];
  }

  krnl.I = timeIntegrated;
  krnl.Iane = tmp.timeIntegratedAne;

  kernels::bindStarOperands(krnl, data.get<LTS::LocalIntegration>());
  krnl.w = data.get<LTS::LocalIntegration>().specific.w;
  krnl.W = data.get<LTS::LocalIntegration>().specific.W;
  // where the material varies inside the cell, the relaxation is formed
  // from what it says at the sample points and the kernel takes no
  // matrix at all
  set_E(krnl, data.get<LTS::LocalIntegration>().specific.E);
  kernels::bindSourceOperands(krnl, data.get<LTS::LocalIntegration>());

  // powers in the taylor-series expansion
  for (std::size_t der = 0; der < ConvergenceOrder; ++der) {
    krnl.power(der) = coeffs[der];
  }

  krnl.execute();

  // Compute integrated displacement over time step if needed.
  if (updateDisplacement) {
    auto& bc = tmp.gravitationalFreeSurfaceBc;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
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
  reals +=
      tensor::Q::size() + tensor::Qane::size() + 2 * tensor::I::size() + 2 * tensor::Iane::size();
  // star matrices, source matrix
  reals += yateto::computeFamilySize<tensor::star>() + tensor::w::size() + tensor::W::size() +
           tensor::E::size();

  /// \todo incorporate derivatives

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

void Time::evaluate(const real* coeffs,
                    const real* timeDerivativesOrSTP,
                    real timeEvaluated[tensor::Q::size()]) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(timeDerivativesOrSTP)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeEvaluated)) % Vectorsize == 0);

  static_assert(tensor::I::size() == tensor::Q::size(), "Sizes of tensors I and Q must match");

  kernel::derivativeTaylorExpansionEla krnl;
  krnl.I = timeEvaluated;
  const real* der = timeDerivativesOrSTP;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
    krnl.dQ(i) = der;
    der += tensor::dQ::size(i);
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

PerformanceEstimate Time::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::derivativeTaylorExpansionEla>();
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
  /*
   * compute ADER scheme.
   */
  ConditionalKey timeVolumeKernelKey(KernelNames::Time || KernelNames::Volume);
  if (dataTable.find(timeVolumeKernelKey) != dataTable.end()) {
    kernel::gpu_derivative krnl = deviceKrnlPrototype_;
    auto& entry = dataTable[timeVolumeKernelKey];

    const auto numElements = (entry.get(inner_keys::Wp::Id::Dofs))->getSize();
    krnl.numElements = numElements;
    krnl.I = (entry.get(inner_keys::Wp::Id::Idofs))->getDeviceDataPtr();
    krnl.Iane = (entry.get(inner_keys::Wp::Id::IdofsAne))->getDeviceDataPtr();

    std::size_t derivativesOffset = tensor::dQ::size(0);
    krnl.dQ(0) = (entry.get(inner_keys::Wp::Id::Derivatives))->getDeviceDataPtr();
    krnl.dQane(0) = (entry.get(inner_keys::Wp::Id::DofsAne))->getDeviceDataPtr();
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ>(); ++i) {
      krnl.dQ(i) = (entry.get(inner_keys::Wp::Id::Derivatives))->getDeviceDataPtr();
      krnl.extraOffset_dQ(i) = derivativesOffset;
      krnl.dQane(i) = (entry.get(inner_keys::Wp::Id::DerivativesAne))->getDeviceDataPtr();
      krnl.extraOffset_dQane(i) = i % 2 == 1 ? 0 : tensor::dQane::size(1);
      krnl.dQext(i) = (entry.get(inner_keys::Wp::Id::DerivativesExt))->getDeviceDataPtr();
      krnl.extraOffset_dQext(i) = i % 2 == 1 ? 0 : tensor::dQext::size(1);

      // TODO: compress
      derivativesOffset += tensor::dQ::size(i);
    }
    krnl.Q = const_cast<const real**>((entry.get(inner_keys::Wp::Id::Dofs))->getDeviceDataPtr());
    // once it has formed the time integral, the kernel writes the volume term of the corrector to
    // the extended field, which the local kernel hands on to the field and the memory variables
    // together with the fluxes of the faces; the device has no volume kernel
    krnl.Qext = (entry.get(inner_keys::Wp::Id::DofsExt))->getDeviceDataPtr();

    kernels::bindStarOperandsBatched(
        krnl,
        const_cast<const real**>(
            (entry.get(inner_keys::Wp::Id::LocalIntegrationData))->getDeviceDataPtr()));

    krnl.W = const_cast<const real**>(
        entry.get(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_W = SEISSOL_OFFSET(LocalIntegrationData, specific.W);
    krnl.w = const_cast<const real**>(
        entry.get(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    krnl.extraOffset_w = SEISSOL_OFFSET(LocalIntegrationData, specific.w);
    // the relaxation in whichever shape the cells carry it, see computeAder
    set_E(krnl,
          const_cast<const real**>(
              entry.get(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr()));
    set_extraOffset_E(krnl, SEISSOL_OFFSET(LocalIntegrationData, specific.E));
    kernels::bindSourceOperandsBatched(
        krnl,
        const_cast<const real**>(
            entry.get(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr()));

    SEISSOL_OFFSET_ASSERT(LocalIntegrationData, specific.W);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData, specific.w);
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData, specific.E);

    for (std::size_t der = 0; der < ConvergenceOrder; ++der) {
      // update scalar for this derivative
      krnl.power(der) = coeffs[der];
    }

    const auto maxTmpMem = yateto::getMaxTmpMemRequired(krnl);
    auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * numElements) / sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

} // namespace seissol::kernels::solver::linearckanelastic
