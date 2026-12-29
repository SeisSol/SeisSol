// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_MEMORY_TREE_LTSTREE_H_
#define SEISSOL_SRC_CORE_MEMORY_TREE_LTSTREE_H_

#include "Alignment.h"
#include "Backmap.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Iterator.h"
#include "Core/Common/Literals.h"
#include "Core/Common/Unit.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Layer.h"

#include <algorithm>
#include <cstddef>
#include <cstring>
#include <optional>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

/**
 * How the layers of a storage share their scratchpads.
 */
enum class ScratchpadSharing {
  /// All layers use the same scratchpads; no two layers may be updated concurrently.
  Shared,
  /// Each layer has scratchpads of its own.
  PerLayer
};

/**
  Assigns the given value to the target object, initializing the memory in the process.

  NOTE: std::copy (or the likes) do not work here, since they do not initialize the _vptr for
  virtual function calls (rather, they leave it undefined), since they do merely assign `value` to
  `target`.
 */
template <typename T>
void initAssign(T& target, const T& value) {
  if constexpr (std::is_trivially_copyable_v<T>) {
    // if the object is trivially copyable, we may just memcpy it (it's safe to do that in this
    // case).
    std::memcpy(&target, &value, sizeof(T));
  } else {
    // otherwise, call the class/struct initializer.
    // problem: we may have an array here... So we unwrap it.
    if constexpr (std::is_array_v<T>) {
      // unwrap array, dimension by dimension...
      // example: T[N][M] yields SubT=T[M]
      using SubT = std::remove_extent_t<T>;
      auto subExtent = std::extent_v<T>;

      // for now, init element-wise... (TODO(David): we could look for something faster here, in
      // case it should ever matter)
      for (size_t i = 0; i < subExtent; ++i) {
        initAssign<SubT>(target[i], value[i]);
      }
    } else {
      // now call new here.
      new (&target) T(value);
    }
  }
  // (these two methods cannot be combined, unless we have some way for C-style arrays, i.e. S[N]
  // for <typename S, size_t N>, to use a copy constructor as well)
}

/**
  A layered storage datastructure. That is, we have some data identified by types that is clustered
  into different chunks called "layers" for historic reasons. Each layer is associated to a color
  (cf. LTSColorMap) which identifies e.g. the halo type and the LTS cluster ID it belongs to.

  The variables are identified by their types; a storage holds those added to it (see add()), so
  that every part of the program can add its own.

  NOTE: currently hard-coded to the LTSColorMap type. If someone would need it, you could generalize
  that to arbitrary color maps or orderings. (we don't need that anywhere right now (late 2025))
 */
class Storage {
  private:
  std::vector<DualMemoryContainer> memoryContainer_;
  std::vector<MemoryInfo> memoryInfo_;

  /// Scratchpads of the slots beyond the first one, indexed as [slot - 1][variable].
  std::vector<std::vector<DualMemoryContainer>> scratchpadSlots_;

  seissol::memory::ManagedAllocator allocator_;
  std::string name_;

  SlotMap slots_;

  // whether the layers are set up (see fixate()); variables can only be added before
  bool fixated_{false};

  // whether the variables that change keep snapshots (see setSnapshots())
  bool snapshots_{false};

  template <typename TraitT>
  void addInternal(std::size_t index,
                   LayerMask mask,
                   size_t alignment,
                   AllocationMode allocMode,
                   bool constant,
                   std::size_t count) {
    MemoryInfo m{};
    m.alignment = alignment;
    m.mask = mask;
    m.allocMode = allocMode;
    m.constant = constant;
    m.type = TraitT::Storage;
    m.index = index;
    m.initialized = true;
    m.count = count;
    m.variant = std::is_same_v<typename TraitT::Type, void>;

    if constexpr (std::is_same_v<typename TraitT::Type, void>) {
      m.bytes = 0;
      m.bytesLayer = [count](const LayerIdentifier& identifier) {
        return dispatchConfig(identifier.config, [&](auto config) {
          using SelfT = TraitT::template VariantType<decltype(config)>;
          if constexpr (!std::is_same_v<void, SelfT>) {
            return sizeof(SelfT) * count;
          }
          return 0_UZ;
        });
      };
      m.alignmentLayer = [](const LayerIdentifier& identifier) {
        return dispatchConfig(identifier.config, [&](auto config) {
          using SelfT = TraitT::template VariantType<decltype(config)>;
          if constexpr (!std::is_same_v<void, SelfT>) {
            return alignof(SelfT);
          }
          return alignof(std::max_align_t);
        });
      };
    } else {
      using SelfT = TraitT::Type;
      m.bytes = sizeof(SelfT) * count;
      m.bytesLayer = [count](const LayerIdentifier& /*identifier*/) {
        return sizeof(SelfT) * count;
      };
      m.alignmentLayer = [](const LayerIdentifier& /*identifier*/) { return alignof(SelfT); };
    }

    const auto bytesLayer = m.bytesLayer;

    m.filterLayer = [mask, bytesLayer](const LayerIdentifier& identifier) {
      return mask.test(static_cast<int>(identifier.halo)) || bytesLayer(identifier) == 0;
    };

    while (memoryInfo_.size() <= index) {
      memoryInfo_.emplace_back();
    }
    memoryInfo_[index] = m;
  }

  std::optional<LTSColorMap> map_;

  std::vector<Layer> layers_;

  /**
   * Where each layer begins in the memory of each variable, or bucket, and as the last entry, where
   * the last layer ends. `addSizes` adds the sizes of a layer.
   *
   * A layer of another configuration than the one before begins at the alignment. The kernels of a
   * configuration take from the sizes of its tensors how far each cell is aligned, which holds if
   * the first one is; the cells of the configuration before may end anywhere. The layers of one
   * configuration leave no gaps, since e.g. the checkpoints take a variable as one array over all
   * of them; nor do the variables that have the same type in every configuration.
   */
  std::vector<std::vector<std::size_t>>
      layerOffsets(void (Layer::*addSizes)(std::vector<std::size_t>&)) {
    std::vector<std::vector<std::size_t>> offsets;
    std::vector<std::size_t> end(memoryInfo_.size());
    std::optional<ConfigId> previous;
    for (auto& leaf : this->leaves()) {
      const auto config = leaf.getIdentifier().config;
      if (previous.has_value() && *previous != config) {
        for (std::size_t var = 0; var < memoryInfo_.size(); ++var) {
          if (memoryInfo_[var].variant || memoryInfo_[var].type == MemoryType::Bucket) {
            end[var] = (end[var] + Alignment - 1) / Alignment * Alignment;
          }
        }
      }
      previous = config;
      offsets.push_back(end);
      (leaf.*addSizes)(end);
    }
    offsets.push_back(end);
    return offsets;
  }

  public:
  Storage() = default;

  ~Storage() = default;

  [[nodiscard]] const LTSColorMap& getColorMap() const {
    if (!map_.has_value()) {
      logError() << "The color map of the storage was used before it was set.";
    }
    return *map_;
  }

  /// The configurations of the layers, each once, by increasing id. Every rank has the same
  /// layers, so they are the same on every rank.
  [[nodiscard]] std::vector<ConfigId> configs() const {
    std::vector<ConfigId> configs;
    configs.reserve(getColorMap().size());
    for (std::size_t color = 0; color < getColorMap().size(); ++color) {
      configs.push_back(getColorMap().argument(color).config);
    }
    std::ranges::sort(configs);
    configs.erase(std::ranges::unique(configs).begin(), configs.end());
    return configs;
  }

  void setName(const std::string& name) { this->name_ = name; }

  /// Enqueues copies of all that host and device hold separately, to the memory of `place`, on the
  /// stream.
  void synchronizeTo(AllocationPlace place, void* stream) {
    for (const auto& container : memoryContainer_) {
      container.synchronizeTo(place, stream);
    }
    for (const auto& slot : scratchpadSlots_) {
      for (const auto& container : slot) {
        container.synchronizeTo(place, stream);
      }
    }
  }

  /// Sets the color map, and makes a layer for each of its colors.
  void setLayerCount(const LTSColorMap& map) {
    this->map_ = map;
    const auto layerCount = map.size();
    layers_.resize(layerCount);
    for (std::size_t i = 0; i < map.size(); ++i) {
      layer(i).setIdentifier(map.argument(i));
    }
  }

  /// Sets up the layers (see setLayerCount()) for all that was added (see add()). Only then can the
  /// sizes of buckets and scratchpads be set (see Layer::setEntrySize()), and the memory be
  /// allocated.
  void fixate() {
    memoryContainer_.resize(memoryInfo_.size());
    std::size_t id = 0;
    for (auto& leaf : this->leaves()) {
      leaf.fixPointers(id, memoryInfo_, slots_);
      ++id;
    }
    fixated_ = true;
  }

  Layer& layer(std::size_t index) { return layers_.at(index); }

  [[nodiscard]] const Layer& layer(std::size_t index) const { return layers_.at(index); }

  Layer& layer(const LayerIdentifier& id) { return layer(getColorMap().colorId(id)); }

  [[nodiscard]] const Layer& layer(const LayerIdentifier& id) const {
    return layer(getColorMap().colorId(id));
  }

  void* varUntyped(std::size_t index, AllocationPlace place = AllocationPlace::Host) {
    assert(index != std::numeric_limits<std::size_t>::max());
    assert(memoryContainer_.size() > index);
    return memoryContainer_[index].get(place);
  }

  template <typename StorageT>
  StorageT::Type* var(AllocationPlace place = AllocationPlace::Host) {
    const auto index = slots_.slot<StorageT>();
    assert(memoryContainer_.size() > index);
    return static_cast<StorageT::Type*>(memoryContainer_[index].get(place));
  }

  template <typename StorageT>
  const StorageT::Type* var(AllocationPlace place = AllocationPlace::Host) const {
    const auto index = slots_.slot<StorageT>();
    assert(memoryContainer_.size() > index);
    return static_cast<StorageT::Type*>(memoryContainer_[index].get(place));
  }

  template <typename StorageT>
  void varSynchronizeTo(AllocationPlace place, void* stream) {
    const auto index = slots_.slot<StorageT>();
    assert(memoryContainer_.size() > index);
    memoryContainer_[index].synchronizeTo(place, stream);
  }

  /// Adds the memory of the variable (or bucket) `StorageT` (cf. HostData).
  template <typename StorageT>
  void varContainers(std::vector<const DualMemoryContainer*>& containers) const {
    const auto index = slots_.slot<StorageT>();
    assert(memoryContainer_.size() > index);
    containers.push_back(&memoryContainer_[index]);
  }

  /// Adds the memory of all variables (not of the buckets and scratchpads) (cf. HostData).
  void variableContainers(std::vector<const DualMemoryContainer*>& containers) const {
    for (std::size_t var = 0; var < memoryInfo_.size(); ++var) {
      if (memoryInfo_[var].type == MemoryType::Variable) {
        containers.push_back(&memoryContainer_[var]);
      }
    }
  }

  /**
   * Whether the variables that change keep snapshots for the host, which reads them while the
   * device goes on (see DualMemoryContainer::snapshot); before allocateVariables().
   */
  void setSnapshots(bool snapshots) { snapshots_ = snapshots; }

  [[nodiscard]] bool snapshots() const { return snapshots_; }

  template <typename StorageT>
  [[nodiscard]] const MemoryInfo& info() const {
    const auto index = slots_.slot<StorageT>();
    assert(memoryInfo_.size() > index);
    return memoryInfo_[index];
  }

  [[nodiscard]] const MemoryInfo& info(std::size_t index) const {
    assert(memoryInfo_.size() > index);
    return memoryInfo_[index];
  }

  /// The cell at `position`, seen as a cell of the configuration `Cfg`.
  template <typename Cfg>
  auto lookupRef(const StoragePosition& position, AllocationPlace place = AllocationPlace::Host) {
    assert(position != StoragePosition::NullPosition);
    return layer(position.color).template cellRef<Cfg>(position.cell, place);
  }

  template <typename StorageT>
  auto& lookup(const StoragePosition& position, AllocationPlace place = AllocationPlace::Host) {
    assert(position != StoragePosition::NullPosition);
    return layer(position.color).template var<StorageT>(place)[position.cell];
  }

  template <typename StorageT>
  const auto& lookup(const StoragePosition& position,
                     AllocationPlace place = AllocationPlace::Host) const {
    assert(position != StoragePosition::NullPosition);
    return layer(position.color).template var<StorageT>(place)[position.cell];
  }

  /// The value of a variable at `position`, as the configuration `Cfg` holds it.
  template <typename StorageT, typename Cfg>
  auto& lookup(const Cfg& config,
               const StoragePosition& position,
               AllocationPlace place = AllocationPlace::Host) {
    assert(position != StoragePosition::NullPosition);
    return layer(position.color).template var<StorageT>(config, place)[position.cell];
  }

  template <typename StorageT, typename Cfg>
  const auto& lookup(const Cfg& config,
                     const StoragePosition& position,
                     AllocationPlace place = AllocationPlace::Host) const {
    assert(position != StoragePosition::NullPosition);
    return layer(position.color).template var<StorageT>(config, place)[position.cell];
  }

  [[nodiscard]] std::size_t getNumberOfVariables() const { return memoryInfo_.size(); }

  /// Adds the variable, bucket or scratchpad `StorageT`, before fixate(). The layers of the halo
  /// types in `mask` do without it. A variable holds `count` values of its type for each cell; if
  /// it is `constant`, synchronizeTo() does not copy it back to the host.
  ///
  /// For a variable whose type depends on the configuration, that compiles functions for every
  /// configuration. So call it in source files: from an inline function in a header, every file
  /// that includes the header would compile them again.
  template <typename StorageT>
  void add(LayerMask mask,
           size_t alignment,
           AllocationMode allocMode,
           bool constant = false,
           std::size_t count = 1) {
    if (fixated_) {
      logError() << "A variable was added to the storage" << name_
                 << "after its layers were set up; add all variables before (see fixate()).";
    }
    const auto index = slots_.add<StorageT>();
    addInternal<StorageT>(index, mask, alignment, allocMode, constant, count);
  }

  /// Whether the variable (bucket, scratchpad) `StorageT` was added.
  template <typename StorageT>
  [[nodiscard]] bool has() const {
    return slots_.has<StorageT>();
  }

  void allocateVariables() {
    const auto offsets = layerOffsets(&Layer::addVariableSizes);
    const auto& sizes = offsets.back();

    std::size_t totalSize = 0;
    for (std::size_t var = 0; var < memoryInfo_.size(); ++var) {
      if (memoryInfo_[var].type == MemoryType::Variable) {
        memoryInfo_[var].size = sizes[var];
        totalSize += sizes[var];
      }
    }
    if (!name_.empty()) {
      logInfo() << "Storage" << name_ << "; variables:" << UnitByte.formatPrefix(totalSize).c_str();
    }

    std::size_t snapshotSize = 0;
    for (std::size_t var = 0; var < memoryInfo_.size(); ++var) {
      if (memoryInfo_[var].type == MemoryType::Variable) {
        memoryContainer_[var].allocate(allocator_,
                                       memoryInfo_[var].size,
                                       memoryInfo_[var].alignment,
                                       memoryInfo_[var].allocMode);
        memoryContainer_[var].constant = memoryInfo_[var].constant;
        if (snapshots_) {
          memoryContainer_[var].allocateSnapshot(allocator_, memoryInfo_[var].alignment);
          if (memoryContainer_[var].snapshot != nullptr) {
            snapshotSize += memoryInfo_[var].size;
          }
        }
      }
    }
    if (!name_.empty() && snapshotSize > 0) {
      logInfo() << "Storage" << name_
                << "; snapshots of the variables:" << UnitByte.formatPrefix(snapshotSize).c_str();
    }

    for (auto [i, leaf] : common::enumerate(this->leaves())) {
      leaf.setMemoryRegionsForVariables(memoryContainer_, offsets[i]);
    }
  }

  void allocateBuckets() {
    const auto offsets = layerOffsets(&Layer::addBucketSizes);
    const auto& sizes = offsets.back();

    std::size_t totalSize = 0;
    for (std::size_t var = 0; var < memoryInfo_.size(); ++var) {
      if (memoryInfo_[var].type == MemoryType::Bucket) {
        memoryInfo_[var].size = sizes[var];
        totalSize += sizes[var];
      }
    }
    if (!name_.empty()) {
      logInfo() << "Storage" << name_ << "; buckets:" << UnitByte.formatPrefix(totalSize).c_str();
    }

    for (std::size_t bucket = 0; bucket < memoryInfo_.size(); ++bucket) {
      if (memoryInfo_[bucket].type == MemoryType::Bucket) {
        memoryContainer_[bucket].allocate(allocator_,
                                          memoryInfo_[bucket].size,
                                          memoryInfo_[bucket].alignment,
                                          memoryInfo_[bucket].allocMode);
        memoryContainer_[bucket].constant = memoryInfo_[bucket].constant;
      }
    }

    for (auto [i, leaf] : common::enumerate(this->leaves())) {
      leaf.setMemoryRegionsForBuckets(memoryContainer_, offsets[i]);
    }
    touchDevice(MemoryType::Bucket);
  }

  /// Allocates the scratchpads and distributes them to the leaves.
  ///
  /// The leaves are grouped into slots: the leaves of a slot share their scratchpads, which are
  /// therefore as large as the largest demand in the slot. Leaves of the same slot must not be
  /// updated concurrently; leaves of different slots may.
  void allocateScratchPads(ScratchpadSharing sharing = ScratchpadSharing::Shared) {
    const auto varCount = memoryInfo_.size();

    std::vector<std::size_t> slotOfLeaf;
    std::vector<std::vector<std::size_t>> leafSizes;
    std::size_t sizeShared = 0;
    std::size_t sizePerLayer = 0;
    {
      std::vector<std::size_t> sizesShared(varCount);
      for (auto& leaf : this->leaves()) {
        auto& sizes = leafSizes.emplace_back(varCount);
        leaf.findMaxScratchpadSizes(sizes);
        leaf.findMaxScratchpadSizes(sizesShared);
        slotOfLeaf.push_back(sharing == ScratchpadSharing::Shared ? 0 : slotOfLeaf.size());
        for (std::size_t var = 0; var < varCount; ++var) {
          if (memoryInfo_[var].type == MemoryType::Scratchpad) {
            sizePerLayer += sizes[var];
          }
        }
      }
      for (std::size_t var = 0; var < varCount; ++var) {
        if (memoryInfo_[var].type == MemoryType::Scratchpad) {
          sizeShared += sizesShared[var];
        }
      }
    }

    const auto slotCount =
        slotOfLeaf.empty() ? std::size_t{1} : *std::ranges::max_element(slotOfLeaf) + 1;

    std::vector<std::vector<std::size_t>> slotSizes(slotCount, std::vector<std::size_t>(varCount));
    for (std::size_t leaf = 0; leaf < leafSizes.size(); ++leaf) {
      auto& sizes = slotSizes[slotOfLeaf[leaf]];
      for (std::size_t var = 0; var < varCount; ++var) {
        sizes[var] = std::max(sizes[var], leafSizes[leaf][var]);
      }
    }

    std::size_t totalSize = 0;
    for (std::size_t var = 0; var < varCount; ++var) {
      if (memoryInfo_[var].type == MemoryType::Scratchpad) {
        memoryInfo_[var].size = slotSizes[0][var];
        for (const auto& sizes : slotSizes) {
          totalSize += sizes[var];
        }
      }
    }
    if (!name_.empty()) {
      logInfo() << "Storage" << name_
                << "; scratchpads:" << UnitByte.formatPrefix(totalSize).c_str()
                << "(shared by all layers:" << UnitByte.formatPrefix(sizeShared).c_str()
                << "; one per layer:" << UnitByte.formatPrefix(sizePerLayer).c_str() << ")";
    }

    scratchpadSlots_.assign(slotCount - 1, std::vector<DualMemoryContainer>(varCount));
    const auto slotContainers = [&](std::size_t slot) -> std::vector<DualMemoryContainer>& {
      return slot == 0 ? memoryContainer_ : scratchpadSlots_[slot - 1];
    };

    for (std::size_t slot = 0; slot < slotCount; ++slot) {
      auto& containers = slotContainers(slot);
      for (std::size_t var = 0; var < varCount; ++var) {
        if (memoryInfo_[var].type == MemoryType::Scratchpad) {
          containers[var].allocate(allocator_,
                                   slotSizes[slot][var],
                                   memoryInfo_[var].alignment,
                                   memoryInfo_[var].allocMode);
        }
      }
    }

    std::size_t leafIndex = 0;
    for (auto& leaf : this->leaves()) {
      leaf.setMemoryRegionsForScratchpads(slotContainers(slotOfLeaf[leafIndex]));
      ++leafIndex;
    }
    touchDevice(MemoryType::Scratchpad);
  }

  void touchVariables() {

#pragma omp parallel
    {
      for (auto& leaf : this->leaves()) {
        leaf.touchVariables();
      }
    }
    touchDevice(MemoryType::Variable);
  }

  /**
   * Writes zeros into the device parts of the variables, buckets or scratchpads by copies (see
   * DualMemoryContainer::touchDevice()); the variables with touchVariables(), the buckets and
   * scratchpads once they are allocated.
   */
  void touchDevice(MemoryType type) {
#ifdef ACL_DEVICE
    std::vector<const DualMemoryContainer*> containers;
    for (std::size_t var = 0; var < memoryInfo_.size(); ++var) {
      if (memoryInfo_[var].type == type) {
        containers.push_back(&memoryContainer_[var]);
        for (const auto& slot : scratchpadSlots_) {
          containers.push_back(&slot[var]);
        }
      }
    }
    // nothing to write (and no device to ask for the zeros) without device memory
    std::size_t largest = 0;
    for (const auto* container : containers) {
      if (container->ownDevicePart()) {
        largest = std::max(largest, container->allocationSize);
      }
    }
    if (largest == 0) {
      return;
    }
    constexpr std::size_t MaxZeros = 64UL * 1024 * 1024;
    const auto zerosSize = std::min(largest, MaxZeros);
    auto& api = device::DeviceInstance::instance().api();
    void* zeros = api.allocPinnedMem(zerosSize);
    std::memset(zeros, 0, zerosSize);
    for (const auto* container : containers) {
      container->touchDevice(zeros, zerosSize, api.getDefaultStream());
    }
    api.syncDefaultStreamWithHost();
    api.freePinnedMem(zeros);
#endif
  }

  [[nodiscard]] size_t getMaxClusterSize(LayerMask mask = LayerMask()) const {
    size_t maxClusterSize{0};
    for (const auto& leaf : this->leaves(mask)) {
      const auto currClusterSize = static_cast<size_t>(leaf.size());
      maxClusterSize = std::max(currClusterSize, maxClusterSize);
    }
    return maxClusterSize;
  }

  /// The layers of a storage that a filter selects, for a range-based for loop (see leaves()); it
  /// refers to the storage.
  class IteratorWrapper {
private:
    Storage& node_;
    std::function<bool(const Layer&)> filter_;

public:
    IteratorWrapper(Storage& node, std::function<bool(const Layer&)> filter)
        : node_(node), filter_(std::move(filter)) {}

    // (the types are named, as the storage uses them before the end of its definition)
    common::FilteredIterator<std::vector<Layer>::iterator> begin() {
      return common::FilteredIterator(node_.layers_.begin(), node_.layers_.end(), filter_);
    }

    common::FilteredIterator<std::vector<Layer>::iterator> end() {
      return common::FilteredIterator(node_.layers_.end(), node_.layers_.end(), filter_);
    }
  };

  /// The layers of a constant storage that a filter selects (see IteratorWrapper).
  class IteratorWrapperConst {
private:
    const Storage& node_;
    std::function<bool(const Layer&)> filter_;

public:
    IteratorWrapperConst(const Storage& node, std::function<bool(const Layer&)> filter)
        : node_(node), filter_(std::move(filter)) {}

    [[nodiscard]] common::FilteredIterator<std::vector<Layer>::const_iterator> begin() const {
      return common::FilteredIterator(node_.layers_.begin(), node_.layers_.end(), filter_);
    }

    [[nodiscard]] common::FilteredIterator<std::vector<Layer>::const_iterator> end() const {
      return common::FilteredIterator(node_.layers_.end(), node_.layers_.end(), filter_);
    }
  };

  /// The number of cells in all layers but those of the halo types in `layerMask`.
  [[nodiscard]] std::size_t size(LayerMask layerMask = LayerMask()) const {
    std::size_t numCells = 0;
    for (const auto& leaf : leaves(layerMask)) {
      numCells += leaf.size();
    }
    return numCells;
  }

  template <typename F>
  IteratorWrapper filter(F&& filter) {
    return IteratorWrapper(*this, std::forward<F>(filter));
  }

  template <typename F>
  [[nodiscard]] IteratorWrapperConst filter(F&& filter) const {
    return IteratorWrapperConst(*this, std::forward<F>(filter));
  }

  /// All layers but those of the halo types in `mask`.
  IteratorWrapper leaves(LayerMask mask = LayerMask()) {
    return filter([mask](const Layer& layer) {
      return !mask.test(static_cast<int>(layer.getIdentifier().halo));
    });
  }

  [[nodiscard]] IteratorWrapperConst leaves(LayerMask mask = LayerMask()) const {
    return filter([mask](const Layer& layer) {
      return !mask.test(static_cast<int>(layer.getIdentifier().halo));
    });
  }

  [[nodiscard]] std::size_t numChildren() const { return layers_.size(); }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_MEMORY_TREE_LTSTREE_H_
