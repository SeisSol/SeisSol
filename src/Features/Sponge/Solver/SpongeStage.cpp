// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SpongeStage.h"

#include "Config.h"
#include "Core/Common/Marker.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/Sponge/Solver/Storage.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cstddef>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/DeviceGraph.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

namespace seissol::kernels {

template <typename Cfg>
SpongeStage<Cfg>::SpongeStage(monitoring::FlopCounter& flopCounter,
                              CompoundGlobalData<Cfg> globalData,
                              LTS::Layer& layer)
    : flopCounter_(flopCounter), globalData_(globalData), layer_(layer),
      metric_(flopCounter.addMetric("sponge", "WP")) {}

template <typename Cfg>
void SpongeStage<Cfg>::beginCorrection(const seissol::solver::StepParams& params) {
  timestep_ = params.timeStepSize;
  rate_ = layer_.var<LTSSponge::Rate>(Cfg());
}

template <typename Cfg>
seissol::solver::CellCounts SpongeStage<Cfg>::correctCell(std::size_t cell, LTS::Ref<Cfg>& data) {
  if (!data.template get<LTS::CellInformation>().spongeEnabled) {
    return {};
  }
  kernel::sponge<Cfg> krnl;
  krnl.bindGlobals(*globalData_.onHost);
  krnl.Q = data.template get<LTS::Dofs>();
  // the memory variables of an attenuating material belong to its waves
  if constexpr (requires { krnl.Qane; }) {
    krnl.Qane = data.template get<LTS::DofsAne>();
  }
  krnl.spongeRate = rate_[cell];
  krnl.spongeTimestep = timestep_;
  krnl.execute();
  return {};
}

template <typename Cfg>
void SpongeStage<Cfg>::correctDevice(SEISSOL_GPU_PARAM const seissol::solver::StepParams& params,
                                     SEISSOL_GPU_PARAM bool recurring,
                                     SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  if constexpr (Available) {
    using namespace seissol::recording;

    auto& table = layer_.getConditionalTable();
    const ConditionalKey key(*KernelNames::Sponge);
    if (!table.contains(key)) {
      return;
    }
    const double timestep = params.timeStepSize;
    runtime.runGraph(
        initializer::GraphKey(ComputeGraphType::Sponge, timestep),
        layer_,
        [&](parallel::runtime::StreamRuntime& stream) {
          auto& entry = table[key];
          const auto pointers = [&](auto id) {
            return entry.template get<real*>(id)->getDeviceDataPtr();
          };
          kernel::gpu_sponge<Cfg> krnl;
          krnl.bindGlobals(*globalData_.onDevice);
          krnl.numElements = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
          krnl.Q = pointers(inner_keys::Wp::Id::Dofs);
          if constexpr (requires { krnl.Qane; }) {
            krnl.Qane = pointers(inner_keys::Wp::Id::DofsAne);
          }
          krnl.spongeRate = const_cast<const real**>(pointers(inner_keys::Wp::Id::SpongeRate));
          krnl.spongeTimestep = timestep;
          auto tmpMem = stream.memoryHandle<real>(
              (kernel::gpu_sponge<Cfg>::TmpMaxMemRequiredInBytes * krnl.numElements) /
              sizeof(real));
          krnl.linearAllocator.initialize(tmpMem.get());
          krnl.streamPtr = stream.stream();
          krnl.execute();
        },
        recurring);
  }
#endif
}

template <typename Cfg>
void SpongeStage<Cfg>::countCorrection() {
  if (!cells_.has_value()) {
    const auto* cellInformation = layer_.var<LTS::CellInformation>();
    cells_ = std::count_if(cellInformation, cellInformation + layer_.size(), [](const auto& cell) {
      return cell.spongeEnabled;
    });
  }
  // (as the plasticity, here instead of with the device work, which a replay of a recording skips)
  if constexpr (Available) {
    flopCounter_.incrementMetric(
        metric_,
        SEISSOL_KERNEL_ESTIMATE(kernel::sponge<Cfg>, kernel::gpu_sponge<Cfg>)() * cells_.value());
  }
}

template <typename Cfg>
seissol::solver::CellAccess SpongeStage<Cfg>::accessTo(std::size_t cell) const {
  return layer_.var<LTS::CellInformation>()[cell].spongeEnabled
             ? seissol::solver::CellAccess::Changes
             : seissol::solver::CellAccess::None;
}

#define SEISSOL_INSTANTIATE(Cfg) template class SpongeStage<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
