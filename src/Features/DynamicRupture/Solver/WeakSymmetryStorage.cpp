// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WeakSymmetryStorage.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <vector>

namespace seissol {

std::optional<std::uint8_t> LTSWeakSymmetry::sideOf(const CellLocalInformation& cell) {
  return sideOf(cell.faceTypes);
}

std::optional<std::uint8_t>
    LTSWeakSymmetry::sideOf(const std::array<FaceType, Cell::NumFaces>& faceTypes) {
  std::optional<std::uint8_t> onFault;
  for (std::uint8_t side = 0; side < Cell::NumFaces; ++side) {
    if (faceTypes[side] == FaceType::FreeSurfaceGravity) {
      return std::nullopt;
    }
    if (faceTypes[side] == FaceType::DynamicRupture && !onFault.has_value()) {
      onFault = side;
    }
  }
  return onFault;
}

void LTSWeakSymmetry::addToCells(LTS::Storage& cells, bool weakSymmetry) {
  using namespace initializer;
  cells.add<Slot>(weakSymmetry ? LayerMask()
                               : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior),
                  Alignment,
                  AllocationMode::HostOnly,
                  true);
}

void LTSWeakSymmetry::addTo(Storage& storage, const LTS::Storage& cells) {
  using namespace initializer;
  const LayerMask mask(Ghost);
  storage.add<Owner>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<Amplitudes>(mask, PagesizeHeap, LTS::allocationModeWP(LTS::AllocationPreset::Dofs));
  storage.add<AmplitudesHalo>(
      LayerMask(Copy) | LayerMask(Interior), Alignment, AllocationMode::HostOnly);
  // (constant: the host has no use for what the device leaves there)
  storage.add<Misfits>(
      mask, Alignment, LTS::allocationModeWP(LTS::AllocationPreset::ConstantShared), true);
  storage.add<Saved>(
      mask, Alignment, LTS::allocationModeWP(LTS::AllocationPreset::ConstantShared), true);
  storage.add<Matrices>(
      mask, Alignment, LTS::allocationModeWP(LTS::AllocationPreset::ConstantShared), true);
  storage.setName("weaksymmetry");
  storage.setLayerCount(cells.getColorMap());
  storage.setSnapshots(cells.snapshots());
  storage.fixate();
}

void LTSWeakSymmetry::layoutCells(Storage& storage, LTS::Storage& cells) {
  std::vector<std::vector<CellSide>> owners(cells.getColorMap().size());
  for (auto& layer : cells.leaves()) {
    const bool available = dispatchConfig(layer.getIdentifier().config,
                                          [](auto cfg) { return Available<decltype(cfg)>; });
    if (!available) {
      continue;
    }
    const auto* information = layer.var<LTS::CellInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      if (const auto side = sideOf(information[cell]); side.has_value()) {
        owners[layer.id()].push_back(
            CellSide{.cell = static_cast<std::uint32_t>(cell), .side = side.value()});
      }
    }
  }

  for (auto& layer : storage.leaves()) {
    layer.setNumberOfCells(owners[layer.id()].size());
  }
  storage.allocateVariables();
  storage.touchVariables();
  for (auto& layer : storage.leaves()) {
    auto* owner = layer.var<Owner>();
    auto* slots = cells.layer(layer.id()).var<Slot>();
    for (std::size_t i = 0; i < layer.size(); ++i) {
      owner[i] = owners[layer.id()][i];
      slots[owner[i].cell] = static_cast<std::uint32_t>(i + 1);
    }
  }
}

initializer::MeshLayout LTSWeakSymmetry::exchangedCells(const initializer::MeshLayout& layout,
                                                        const LTS::Storage& cells) {
  initializer::MeshLayout exchanged(layout.size());
  for (const auto& layer : cells.leaves(Interior)) {
    const auto* slots = layer.var<Slot>();
    for (auto region : layout[layer.id()].regions) {
      const auto* next = slots + region.count;
      region.count = std::count_if(slots, next, [](std::uint32_t slot) { return slot > 0; });
      slots = next;
      exchanged[layer.id()].regions.push_back(region);
    }
  }
  return exchanged;
}

void LTSWeakSymmetry::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager,
    Storage& storage,
    const LTS::Storage& cells,
    std::size_t copyCount) {
  const initializer::LayerMask ghostMask(Ghost);
  std::vector<std::size_t> identifiers;
  identifiers.reserve(storage.size(ghostMask));
  for (const auto& layer : storage.leaves(ghostMask)) {
    const auto* owner = layer.var<Owner>();
    const auto* information = cells.layer(layer.id()).var<LTS::SecondaryInformation>();
    for (std::size_t i = 0; i < layer.size(); ++i) {
      const auto& cell = information[owner[i].cell];
      identifiers.push_back(cell.globalId * copyCount + cell.copyId);
    }
  }
  manager.registerStorage("weaksymmetry", storage, identifiers);
  manager.registerData<Amplitudes>(
      "amplitudes", storage, [](auto cfg) { return Available<decltype(cfg)>; });
}

} // namespace seissol
