// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityStage.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Batch/DeviceGraph.h"
#endif

namespace seissol::kernels {

template <typename Cfg>
PlasticityStage<Cfg>::PlasticityStage(monitoring::FlopCounter& flopCounter,
                                      double tv,
                                      CompoundGlobalData<Cfg> globalData,
                                      LTS::Layer& layer)
    : flopCounter_(flopCounter), tv_(tv), globalData_(globalData), layer_(layer),
      estimateHost_(Plasticity<Cfg>::metrics(Executor::Host)),
      estimateDevice_(Plasticity<Cfg>::metrics(Executor::Device)),
      yieldedHost_(1, seissol::memory::Memkind::Standard),
      yieldedDevice_(1,
                     isDeviceOn() ? seissol::memory::Memkind::DeviceGlobalMemory
                                  : seissol::memory::Memkind::Standard) {
  const auto* cellInformation = layer_.var<LTS::CellInformation>();
  for (std::size_t i = 0; i < layer_.size(); ++i) {
    if (cellInformation[i].plasticityEnabled) {
      ++plasticCells_;
    }
  }

  checkHandle_ = flopCounter_.addMetric("plasticity-check", "PL");
  yieldHandle_ = flopCounter_.addMetric("plasticity-yield", "PL");

  yieldedHost_[0] = 0;
  yieldedDevice_.copyFrom(yieldedHost_);
}

template <typename Cfg>
void PlasticityStage<Cfg>::beginCorrection(const seissol::solver::StepParams& params) {
  timestep_ = params.timeStepSize;
  oneMinusIntegratingFactor_ = Plasticity<Cfg>::computeRelaxTime(tv_, timestep_);
  plasticity_ = layer_.var<LTSPlasticity::Plasticity>(Cfg());
  pstrain_ = layer_.var<LTSPlasticity::PStrain>(Cfg());
}

template <typename Cfg>
seissol::solver::CellCounts PlasticityStage<Cfg>::correctCell(std::size_t cell,
                                                              LTS::Ref<Cfg>& data) {
  if (!data.template get<LTS::CellInformation>().plasticityEnabled) {
    return {};
  }
  const auto outcome = Plasticity<Cfg>::computePlasticity(oneMinusIntegratingFactor_,
                                                          globalData_.onHost,
                                                          &plasticity_[cell],
                                                          data.template get<LTS::Dofs>(),
                                                          pstrain_[cell]);
  return {outcome.checked ? 1U : 0U, outcome.yielded ? 1U : 0U};
}

template <typename Cfg>
void PlasticityStage<Cfg>::endCorrection(const seissol::solver::CellCounts& counts) {
  const auto [checked, yielded] = counts;
  flopCounter_.incrementMetric(checkHandle_, estimateHost_.check * checked);
  flopCounter_.incrementMetric(yieldHandle_, estimateHost_.yield * yielded);
}

template <typename Cfg>
void PlasticityStage<Cfg>::correctDevice(
    SEISSOL_GPU_PARAM const seissol::solver::StepParams& params,
    SEISSOL_GPU_PARAM bool recurring,
    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  const double timeStepWidth = params.timeStepSize;
  auto& table = layer_.getConditionalTable();
  const auto plasticityGraphKey =
      initializer::GraphKey(ComputeGraphType::Plasticity, timeStepWidth);
  auto* plasticity =
      layer_.var<LTSPlasticity::Plasticity>(Cfg(), seissol::initializer::AllocationPlace::Device);
  auto* isAdjustableVector =
      layer_.var<LTSPlasticity::FlagScratch>(seissol::initializer::AllocationPlace::Device);
  runtime.runGraph(
      plasticityGraphKey,
      layer_,
      [&](seissol::parallel::runtime::StreamRuntime& streamRuntime) {
        Plasticity<Cfg>::computePlasticityBatched(timeStepWidth,
                                                  tv_,
                                                  globalData_.onDevice,
                                                  table,
                                                  plasticity,
                                                  yieldedDevice_.data(),
                                                  isAdjustableVector,
                                                  streamRuntime);
      },
      recurring);
#endif
}

template <typename Cfg>
void PlasticityStage<Cfg>::countCorrection(Executor executor) {
  // here instead of with the device work, which a replay of a recording skips; the yielding cells
  // get counted on the device, and added at the end of the phase
  const auto& estimate = executor == Executor::Host ? estimateHost_ : estimateDevice_;
  flopCounter_.incrementMetric(checkHandle_, estimate.cell * plasticCells_);
}

template <typename Cfg>
void PlasticityStage<Cfg>::finishPhase() {
  yieldedHost_.copyFrom(yieldedDevice_);
  flopCounter_.incrementMetric(yieldHandle_, estimateDevice_.yield * yieldedHost_[0]);

  yieldedHost_[0] = 0;
  yieldedDevice_.copyFrom(yieldedHost_);
}

#define SEISSOL_INSTANTIATE(Cfg) template class PlasticityStage<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
