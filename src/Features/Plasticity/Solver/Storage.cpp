// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Storage.h"

#include "Alignment.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"

namespace seissol {

void LTSPlasticity::addTo(LTS::Storage& storage, bool plasticity) {
  using namespace initializer;
  const auto mask =
      plasticity ? LayerMask(Ghost) : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior);
  storage.add<Plasticity>(
      mask, Alignment, LTS::allocationModeWP(LTS::AllocationPreset::Plasticity), true);
  storage.add<PStrain>(
      mask, PagesizeHeap, LTS::allocationModeWP(LTS::AllocationPreset::PlasticityData));

  if constexpr (isDeviceOn()) {
    storage.add<FlagScratch>(LayerMask(), Alignment, AllocationMode::DeviceOnly);
    storage.add<QStressNodalScratch>(LayerMask(), Alignment, AllocationMode::DeviceOnly);
  }
}

void LTSPlasticity::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager, LTS::Storage& storage) {
  // check plasticity usage over the layer mask (for now)
  if (storage.info<Plasticity>().mask == initializer::LayerMask(Ghost)) {
    manager.registerData<PStrain>("pstrain", storage);
  }
}

} // namespace seissol
