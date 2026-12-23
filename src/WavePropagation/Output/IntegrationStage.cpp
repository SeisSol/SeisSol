// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "IntegrationStage.h"

#include "Config.h"
#include "Core/Common/Marker.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>

#ifdef ACL_DEVICE
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "GeneratedCode/kernel.h"
#endif

namespace seissol::kernels {

template <typename Cfg>
void IntegrationStage<Cfg>::beginCorrection(const seissol::solver::StepParams& params) {
  timestep_ = params.timeStepSize;
}

template <typename Cfg>
seissol::solver::CellCounts IntegrationStage<Cfg>::correctCell(std::size_t /*cell*/,
                                                               LTS::Ref<Cfg>& data) {
  auto* __restrict integral = data.template get<LTS::Integrals>();
  const auto* __restrict dofs = data.template get<LTS::Dofs>();
  const auto timestep = timestep_;

// only first-order time integration for the output here
#pragma omp simd
  for (std::size_t dof = 0; dof < tensor::Q<Cfg>::size(); ++dof) {
    integral[dof] += timestep * dofs[dof];
  }
  return {};
}

template <typename Cfg>
void IntegrationStage<Cfg>::correctDevice(
    SEISSOL_GPU_PARAM const seissol::solver::StepParams& params,
    bool /*recurring*/,
    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  using real = Real<Cfg>;
  static_assert(tensor::QIntegral<Cfg>::Size == tensor::Q<Cfg>::Size,
                "The integrals are stored as the unknowns are.");
  auto& table = layer_.getConditionalTable();
  // the batch of all cells of the layer (see LocalIntegrationRecorder)
  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
  if (table.contains(key)) {
    auto& entry = table.at(key);

    // Note: this kernel doesn't require tmp. memory
    kernel::gpu_integrateDofs<Cfg> krnl;
    krnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    krnl.timestep = params.timeStepSize;
    krnl.Q =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr());
    krnl.QIntegral = entry.get<real*>(inner_keys::Wp::Id::Integrals)->getDeviceDataPtr();
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  }
#endif
}

#define SEISSOL_INSTANTIATE(Cfg) template class IntegrationStage<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
