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

#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol {

void LTSPlasticity::addTo(LTS::Storage& storage, bool plasticity) {
  using namespace initializer;
  const auto mask =
      plasticity ? LayerMask(Ghost) : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior);
  storage.add<Plasticity>(
      mask, Alignment, LTS::allocationModeWP(LTS::AllocationPreset::Plasticity), true);
  storage.add<PStrain>(
      mask, PagesizeHeap, LTS::allocationModeWP(LTS::AllocationPreset::PlasticityData));
  storage.add<HysteresisSlot>(mask, Alignment, AllocationMode::HostOnly, true);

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

void LTSHysteresis::addTo(Storage& storage, const LTS::Storage& cells) {
  using namespace initializer;
  const LayerMask mask(Ghost);
  storage.add<Cell>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<Stresses>(
      mask, PagesizeHeap, LTS::allocationModeWP(LTS::AllocationPreset::PlasticityData));
  storage.add<Elements>(
      mask, Alignment, LTS::allocationModeWP(LTS::AllocationPreset::Plasticity), true);
  storage.setLayerCount(cells.getColorMap());
  storage.fixate();
}

void LTSHysteresis::layoutCells(Storage& storage,
                                LTS::Storage& cells,
                                const std::vector<std::vector<std::uint32_t>>& cellsOfLayer) {
  const initializer::LayerMask ghostMask(Ghost);
  for (auto& layer : storage.leaves(ghostMask)) {
    layer.setNumberOfCells(cellsOfLayer.at(layer.id()).size());
  }
  storage.allocateVariables();
  storage.touchVariables();
  for (auto& layer : storage.leaves(ghostMask)) {
    const auto& numbers = cellsOfLayer[layer.id()];
    auto* cell = layer.var<Cell>();
    auto* slots = cells.layer(layer.id()).var<LTSPlasticity::HysteresisSlot>();
    for (std::size_t i = 0; i < numbers.size(); ++i) {
      cell[i] = numbers[i];
      slots[numbers[i]] = static_cast<std::uint32_t>(i + 1);
    }
  }
}

void LTSHysteresis::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager,
    Storage& storage,
    const LTS::Storage& cells,
    std::size_t copyCount) {
  const initializer::LayerMask ghostMask(Ghost);
  std::vector<std::size_t> identifiers;
  identifiers.reserve(storage.size(ghostMask));
  for (const auto& layer : storage.leaves(ghostMask)) {
    const auto* cell = layer.var<Cell>();
    const auto* information = cells.layer(layer.id()).var<LTS::SecondaryInformation>();
    for (std::size_t i = 0; i < layer.size(); ++i) {
      const auto& ofCell = information[cell[i]];
      identifiers.push_back(ofCell.globalId * copyCount + ofCell.copyId);
    }
  }
  manager.registerStorage("hysteresis", storage, identifiers);
  manager.registerData<Stresses>("elementStress", storage);
}

} // namespace seissol
