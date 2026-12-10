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
#include <utils/logger.h>
#include <yateto.h>

namespace seissol::kernels::solver::nonlinearck {

template <typename Cfg>
void Local<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  cellIntegralPrototype_.bindGlobals(*global.onHost);
  faceTracePrototype_.bindGlobals(*global.onHost);
}

template <typename Cfg>
void Local<Cfg>::computeIntegral(real* timeIntegratedDoFs,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 double /*time*/,
                                 double /*timeStepWidth*/) {
  assert(reinterpret_cast<uintptr_t>(timeIntegratedDoFs) % Alignment == 0);
  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Alignment == 0);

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
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
    krnl.star(i) = localIntegration.starMatrices[i];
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
}

template <typename Cfg>
void Local<Cfg>::computeBatchedIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
  logError() << "The local integral of a damaged material has no device path on the face traces "
                "yet.";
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
    estimate += PerformanceEstimate::fromKernel<kernel::faceTrace<Cfg>>(face, 0);
  }

  std::uint64_t reals = 0;
  // the transported tensor and the source integral in, the state in and out, the traces out
  reals += tensor::I<Cfg>::size() + tensor::sourceI<Cfg>::size() + 2 * tensor::Q<Cfg>::size();
  reals += Cell::NumFaces * Solver<Cfg>::FaceTraceSize;

  estimate.bytes = reals * sizeof(real);
  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg) template class Local<Cfg>;
SEISSOL_FOR_EACH_CONFIG_NONLINEARCK(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::nonlinearck
