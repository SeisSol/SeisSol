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
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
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
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <cstdint>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Batch/DeviceGraph.h"

#include <Device/Algorithms.h>
#include <Device/device.h>
#endif

namespace seissol::kernels {

namespace {
/// how many counts the device needs for the cells of `layer`: two for each
std::size_t countedSteps(const LTS::Layer& layer) { return isDeviceOn() ? 2 * layer.size() : 0; }

/// where the device keeps them
constexpr auto OnDevice =
    isDeviceOn() ? memory::Memkind::DeviceGlobalMemory : memory::Memkind::Standard;
} // namespace

template <typename Cfg>
PlasticityStage<Cfg>::PlasticityStage(monitoring::FlopCounter& flopCounter,
                                      double tv,
                                      CompoundGlobalData<Cfg> globalData,
                                      LTS::Layer& layer)
    : flopCounter_(flopCounter), tv_(tv), globalData_(globalData), layer_(layer),
      estimate_(Plasticity<Cfg>::metrics(isDeviceOn() ? Executor::Device : Executor::Host)),
      steps_(countedSteps(layer), OnDevice), sums_(isDeviceOn() ? 2 : 0, OnDevice) {
  const auto* cellInformation = layer_.var<LTS::CellInformation>();
  for (std::size_t i = 0; i < layer_.size(); ++i) {
    if (cellInformation[i].plasticityEnabled) {
      ++plasticCells_;
    }
  }

  checkHandle_ = flopCounter_.addMetric("plasticity-check", "PL");
  yieldHandle_ = flopCounter_.addMetric("plasticity-yield", "PL");

  if constexpr (isDeviceOn()) {
    memory::memzero(steps_.data(), steps_.size() * sizeof(std::int32_t), OnDevice);
  }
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
  Real<Cfg>* memory = nullptr;
  if constexpr (size<tensor::Qane<Cfg>>() > 0) {
    memory = data.template get<LTS::DofsAne>();
  }
  const auto outcome = Plasticity<Cfg>::computePlasticity(oneMinusIntegratingFactor_,
                                                          globalData_.onHost,
                                                          &plasticity_[cell],
                                                          data.template get<LTS::Dofs>(),
                                                          memory,
                                                          pstrain_[cell]);
  return {outcome.checked ? 1U : 0U, outcome.yielded ? 1U : 0U};
}

template <typename Cfg>
void PlasticityStage<Cfg>::endCorrection(const seissol::solver::CellCounts& counts) {
  const auto [checked, yielded] = counts;
  flopCounter_.incrementMetric(checkHandle_, estimate_.check * checked);
  flopCounter_.incrementMetric(yieldHandle_, estimate_.yield * yielded);
}

template <typename Cfg>
void PlasticityStage<Cfg>::correctDevice(
    SEISSOL_GPU_PARAM const seissol::solver::StepParams& params,
    SEISSOL_GPU_PARAM bool recurring,
    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  const double timeStepWidth = params.timeStepSize;
  const auto plasticityGraphKey =
      initializer::GraphKey(ComputeGraphType::Plasticity, timeStepWidth);
  runtime.runGraph(
      plasticityGraphKey,
      layer_,
      [&](seissol::parallel::runtime::StreamRuntime& streamRuntime) {
        Plasticity<Cfg>::computePlasticityBatched(
            timeStepWidth, tv_, globalData_.onDevice, layer_, steps_.data(), streamRuntime);
      },
      recurring);
#endif
}

template <typename Cfg>
void PlasticityStage<Cfg>::countCorrection() {
  // here instead of with the device work, which a replay of a recording skips; the cells whose
  // nodes get checked and those that yield get counted on the device, and added at the end of the
  // phase
  flopCounter_.incrementMetric(checkHandle_, estimate_.cell * plasticCells_);
}

template <typename Cfg>
void PlasticityStage<Cfg>::finishPhase() {
#ifdef ACL_DEVICE
  if (layer_.size() == 0) {
    return;
  }
  // the counts of all cells, which the device adds up itself: a phase may be short, and the layer
  // large
  const auto& device = ::device::DeviceInstance::instance();
  auto* stream = device.api().getDefaultStream();
  for (std::size_t kind = 0; kind < sums_.size(); ++kind) {
    device.algorithms().reduceVector(sums_.data() + kind,
                                     steps_.data() + kind * layer_.size(),
                                     true,
                                     layer_.size(),
                                     ::device::ReductionType::Add,
                                     stream);
  }
  device.api().syncDefaultStreamWithHost();
  const memory::MemkindArray<std::int64_t> sums(sums_, memory::Memkind::Standard);
  const auto checked = static_cast<std::uint64_t>(sums[0] - checked_);
  const auto yielded = static_cast<std::uint64_t>(sums[1] - yielded_);
  flopCounter_.incrementMetric(checkHandle_, estimate_.check * checked);
  flopCounter_.incrementMetric(yieldHandle_, estimate_.yield * yielded);
  checked_ = sums[0];
  yielded_ = sums[1];
#endif
}

#define SEISSOL_INSTANTIATE(Cfg) template class PlasticityStage<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
