// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Solver/NonLinearCK/Local.h"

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
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/NonLinearCK/Solver.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "WavePropagation/Solver/NonLinearCK/Data.h"

#include <Device/device.h>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels::solver::nonlinearck {

template <typename Cfg>
void Local<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  cellIntegralPrototype_.bindGlobals(*global.onHost);
  faceTracePrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);
  deviceCellIntegralPrototype_.bindGlobals(*global.onDevice);
  deviceFaceTracePrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Local<Cfg>::computeIntegral(real* timeIntegratedDoFs,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 double /*time*/,
                                 double /*timeStepWidth*/) {
  assert(reinterpret_cast<uintptr_t>(timeIntegratedDoFs) % Vectorsize == 0);
  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);

  // as the linear solvers do: the terms go into a buffer, which is added to the field once
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};

  const auto& localIntegration = data.template get<LTS::LocalIntegration>();
  kernel::damageCellIntegral<Cfg> krnl = cellIntegralPrototype_;
  krnl.I = timeIntegratedDoFs;
  krnl.Q = update;
  krnl.sourceI = tmp.sourceIntegral;
  krnl.materialParameters = localIntegration.specific.parameters;
  // The reference direction a derivative is taken along is not a physical one: which physical
  // direction it is, is the geometry the cell was meshed with, and the volume term needs it as
  // much as the recursion does.
  if constexpr (requires { krnl.star; }) {
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
      krnl.star(i) = localIntegration.starMatrices[i];
    }
  }
  // where the cell may be curved, at the points: the cofactor of its map, and 1 / J for the
  // inverse of its mass matrix weighed with J (CurvedParameters)
  if constexpr (requires { krnl.curvedCofactor; }) {
    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      krnl.curvedCofactor(i) = localIntegration.specific.curvedCofactor[i];
    }
    krnl.curvedWeight = localIntegration.specific.curvedWeight;
  }
  krnl.execute();

  // the trace of what the cell transports on every face, which the corrector of the cell reads
  // together with the one its neighbor writes there
  kernels::writeFaceTraces<Cfg>(faceTracePrototype_, timeIntegratedDoFs, data);

  real* dofs = data.template get<LTS::Dofs>();
#pragma omp simd
  for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
    dofs[i] += update[i];
  }

  // and what the nodes gain beyond the polynomials, where each of them stops on its own
  if (localIntegration.specific.stopsAtPoints) {
    real* deviation = data.template get<LTS::InternalDeviation>();
#pragma omp simd
    for (std::size_t i = 0; i < tensor::internalDeviation<Cfg>::size(); ++i) {
      deviation[i] += tmp.deviationIntegral[i];
    }
  }
}

template <typename Cfg>
void Local<Cfg>::computeBatchedIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
  if (dataTable.contains(key)) {
    auto& entry = dataTable[key];
    const auto pointers = [&](auto id) { return entry.get<real*>(id)->getDeviceDataPtr(); };
    const auto constPointers = [&](auto id) { return const_cast<const real**>(pointers(id)); };
    const auto** localIntegrationPtrs = constPointers(inner_keys::Wp::Id::LocalIntegrationData);

    // The parameters of a cell sit in the part of its local integration data the solver keeps for
    // itself (see Spacetime::computeBatchedAder).
    constexpr auto ParametersOffset = offsetof(LocalIntegrationData<Cfg>, specific) +
                                      offsetof(NonLinearLocalData<Cfg>, parameters);
    static_assert(ParametersOffset % sizeof(real) == 0,
                  "The parameters of a cell are not aligned to the real size.");
    SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, starMatrices);

    // The kernel adds the volume term and the sources to the state, which the host collects in a
    // buffer first.
    kernel::gpu_damageCellIntegral<Cfg> krnl = deviceCellIntegralPrototype_;
    krnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    krnl.I = constPointers(inner_keys::Wp::Id::Idofs);
    krnl.Q = pointers(inner_keys::Wp::Id::Dofs);
    krnl.sourceI = constPointers(inner_keys::Wp::Id::SourceIntegral);
    krnl.materialParameters = localIntegrationPtrs;
    krnl.extraOffset_materialParameters = ParametersOffset / sizeof(real);
    if constexpr (requires { krnl.star; }) {
      for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
        krnl.star(i) = localIntegrationPtrs;
        krnl.extraOffset_star(i) = SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, starMatrices, i);
      }
    }
    // where the cell may be curved, its geometry at the points, as on the host
    if constexpr (requires { krnl.curvedCofactor; }) {
      SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific);
      SEISSOL_ARRAY_OFFSET_ASSERT(NonLinearLocalData<Cfg>, curvedCofactor);
      SEISSOL_OFFSET_ASSERT(NonLinearLocalData<Cfg>, curvedWeight);
      const auto specific = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific);
      for (std::size_t i = 0; i < Cell::Dim; ++i) {
        krnl.curvedCofactor(i) = localIntegrationPtrs;
        krnl.extraOffset_curvedCofactor(i) =
            specific + SEISSOL_ARRAY_OFFSET(NonLinearLocalData<Cfg>, curvedCofactor, i);
      }
      krnl.curvedWeight = localIntegrationPtrs;
      krnl.extraOffset_curvedWeight =
          specific + SEISSOL_OFFSET(NonLinearLocalData<Cfg>, curvedWeight);
    }
    auto tmpMem = runtime.memoryHandle<real>(
        (kernel::gpu_damageCellIntegral<Cfg>::TmpMaxMemRequiredInBytes * krnl.numElements) /
        sizeof(real));
    krnl.linearAllocator.initialize(tmpMem.get());
    krnl.streamPtr = runtime.stream();
    krnl.execute();

    // and what the nodes gain beyond the polynomials, where each of them stops on its own
    if (auto* deviation = entry.get<real*>(inner_keys::Wp::Id::InternalDeviation);
        deviation != nullptr) {
      static_assert(tensor::deviationI<Cfg>::size() == tensor::internalDeviation<Cfg>::size());
      ::device::DeviceInstance::instance().algorithms().accumulateBatchedData(
          constPointers(inner_keys::Wp::Id::DeviationIntegral),
          deviation->getDeviceDataPtr(),
          tensor::internalDeviation<Cfg>::size(),
          deviation->getSize(),
          runtime.stream());
    }
  }

  // the trace of what the cell transports on every face, a batch per face (kernels::FusesFaces)
  kernels::internal::runFaceBatches<Cfg>(
      deviceFaceTracePrototype_,
      *KernelNames::FaceTrace,
      *ComputationKind::None,
      inner_keys::Wp::Id::FaceTrace,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        krnl.I = const_cast<const real**>(
            entry.template get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr());
        krnl.faceTrace =
            entry.template get<real*>(inner_keys::Wp::Id::FaceTrace)->getDeviceDataPtr();
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void Local<Cfg>::evaluateBatchedTimeDependentBc(
    recording::ConditionalTable& /*dataTable*/,
    LTS::Layer& /*layer*/,
    const double* /*time*/,
    double /*timeStepWidth*/,
    seissol::parallel::runtime::StreamRuntime& /*runtime*/) {
  // Nothing to do, as on the host: this material evaluates no time-dependent boundary condition.
}

template <typename Cfg>
PerformanceEstimate
    Local<Cfg>::metrics(const std::array<FaceType, Cell::NumFaces>& /*faceTypes*/) const {
  auto estimate = PerformanceEstimate::fromKernel<kernel::damageCellIntegral<Cfg>>();
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    estimate += PerformanceEstimate::fromKernel<kernel::faceTrace<Cfg>>(face);
  }

  std::uint64_t reals = 0;
  // the transported tensor and the source integral in, the state in and out, the traces out (not
  // what the nodes keep, which few runs do)
  reals += tensor::I<Cfg>::size() + tensor::sourceI<Cfg>::size() + 2 * tensor::Q<Cfg>::size();
  reals += Cell::NumFaces * Solver<Cfg>::FaceTraceSize;

  estimate.bytes = reals * sizeof(real);
  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg) template class Local<Cfg>;
SEISSOL_FOR_EACH_CONFIG_NONLINEARCK(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::nonlinearck
