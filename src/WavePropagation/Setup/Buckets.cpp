// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "Buckets.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstdint>
#include <cstring>
#include <utils/logger.h>
#include <vector>
#include <yateto/InitTools.h>

namespace seissol::initializer {

namespace {

class BucketManager {
  private:
  std::size_t dataSize_{0};

  public:
  void align() {
    // round up by Alignment
    this->dataSize_ = ((this->dataSize_ + Alignment - 1) / Alignment) * Alignment;
  }

  template <typename T>
  T* markAllocate(std::size_t size) {
    const uintptr_t offset = this->dataSize_;
    this->dataSize_ += size;

    // the offset goes into a pointer, plus 1 to differentiate it from nullptr
    // NOLINTNEXTLINE(performance-no-int-to-ptr)
    return reinterpret_cast<T*>(offset + 1);
  }

  [[nodiscard]] std::size_t position() const { return dataSize_; }

  [[nodiscard]] std::size_t size() const { return dataSize_; }
};

template <typename T>
void initBucketItem(T*& data, void* bucket, std::size_t count, bool init) {
  if (data != nullptr) {
    const auto ddata = reinterpret_cast<uintptr_t>(data);
    const auto offset = ddata - 1;
    auto* bucketPtr = reinterpret_cast<uint8_t*>(bucket);
    // this rather strange offset behavior is required by clang-tidy (and the reason makes sense)
    data = reinterpret_cast<T*>(bucketPtr + offset);
    if (init) {
      std::memset(data, 0, count * sizeof(T));
    }
  }
}

/// How many reals the buffer takes that a cell of the configuration `Cfg` with the setup `ltsSetup`
/// writes on its face `face`; zero if it writes none there.
template <typename Cfg>
constexpr std::size_t bufferSize(const LtsSetup& ltsSetup, std::size_t face) {
  using Solver = kernels::SolverOf<Cfg>;
  const auto type = ltsSetup.faceBuffer(face);
  if (!type.has_value()) {
    return 0;
  }
  switch (*type) {
  case BufferType::Derivatives:
    return Solver::FaceDerivativesSize;
  case BufferType::SubstepIntegrals:
    return ltsSetup.substeps() * Solver::FaceTraceSize;
  case BufferType::StepIntegrals:
  case BufferType::AccumulatedIntegrals:
    return Solver::FaceTraceSize;
  }
  return 0;
}

/// Whether the neighbor across `face` of the cell `index` of `layer` is one of the cells `region`
/// pairs this layer with on another rank, so that what the cell writes on that face crosses to that
/// rank (a copy cell) or what the neighbor writes there comes from it (a ghost cell).
bool crossesTo(const LTS::Storage& storage,
               const LTS::Layer& layer,
               std::size_t index,
               std::size_t face,
               const RemoteCellRegion& region) {
  const auto& mySecondary = layer.var<LTS::SecondaryInformation>()[index];
  const auto& neighbor = mySecondary.faceNeighbors[face];
  if (neighbor == StoragePosition::NullPosition) {
    return false;
  }
  const auto& secondary = storage.lookup<LTS::SecondaryInformation>(neighbor);
  const auto isCopyGhost = secondary.halo != mySecondary.halo &&
                           mySecondary.halo != HaloType::Interior &&
                           secondary.halo != HaloType::Interior;
  const auto colorCorrect = secondary.color == region.remoteId;
  return colorCorrect && isCopyGhost &&
         (secondary.rank == region.rank || mySecondary.rank == region.rank);
}

/// Checks that what a cell writes on a face crossing to another rank is what the neighbor there
/// reads, both as this rank knows them.
void checkCrossing(const LTS::Storage& storage,
                   const LTS::Layer& layer,
                   std::size_t index,
                   std::size_t face) {
  const auto& primary = layer.var<LTS::CellInformation>()[index];
  const auto& secondary = layer.var<LTS::SecondaryInformation>()[index];
  const auto& neighbor = storage.lookup<LTS::CellInformation>(secondary.faceNeighbors[face]);
  const auto neighborFace = primary.faceRelations[face][0];
  const auto type = primary.ltsSetup.faceBuffer(face);
  if (type != neighbor.ltsSetup.neighborBuffer(neighborFace) ||
      (type == BufferType::SubstepIntegrals &&
       primary.ltsSetup.substeps() != neighbor.ltsSetup.neighborSubsteps())) {
    logError() << "Setup error: a cell writes another buffer on a face than its neighbor reads.";
  }
}

/// Lays out the traces and the face buffers of the cells of `layer`, of the configuration `Cfg`,
/// in the bucket of its buffers (as offsets, see BucketManager), the face buffers that cross to
/// another rank contiguously per region of `regions`; returns those regions. The four traces of a
/// cell lie one after the other, a block (modes, quantities, face) that a kernel can write at once.
/// A neighbor at the same time step on this rank reads the trace of the face there; one on another
/// rank reads a buffer of the face, which the cell copies its trace into
/// (ComputationKind::WithGtsBuffers).
template <typename Cfg>
std::vector<solver::RemoteCluster> allocateTransferInfo(
    const LTS::Storage& storage, LTS::Layer& layer, const std::vector<RemoteCellRegion>& regions) {
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  auto* faceTraces = layer.var<LTS::FaceTraces>(Cfg());
  auto* faceBuffers = layer.var<LTS::FaceBuffers>(Cfg());
  auto* faceTracesDevice = layer.var<LTS::FaceTracesDevice>(Cfg());
  auto* faceBuffersDevice = layer.var<LTS::FaceBuffersDevice>(Cfg());
  constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;

  // a ghost cell computes nothing here: it has what its neighbors read of it, and no trace of its
  // own
  const bool ghost = layer.getIdentifier().halo == HaloType::Ghost;

  BucketManager manager;

  const auto datatype = configValue(layer.getIdentifier().config).precision;
  const auto typeSize = sizeOfRealType(datatype);

  for (std::size_t index = 0; index < layer.size(); ++index) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      faceTraces[index][face] = nullptr;
      faceBuffers[index][face] = nullptr;
      faceTracesDevice[index][face] = nullptr;
      faceBuffersDevice[index][face] = nullptr;
    }
  }

  // what a cell writes on a face for the neighbor across it, apart from its traces
  const auto allocateBuffer = [&](std::size_t index, std::size_t face) {
    const auto size = bufferSize<Cfg>(cellInformation[index].ltsSetup, face);
    auto* offset = manager.markAllocate<Real<Cfg>>(size * typeSize);
    faceBuffers[index][face] = offset;
    faceBuffersDevice[index][face] = offset;
  };
  // the traces of the four faces of a cell, one after the other (the allocations are not padded)
  const auto allocateTraces = [&](std::size_t index) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      auto* offset = manager.markAllocate<Real<Cfg>>(TraceSize * typeSize);
      faceTraces[index][face] = offset;
      faceTracesDevice[index][face] = offset;
    }
  };

  // Everything of the cells [begin, end) that stays on this rank: the traces of a cell, and what it
  // writes on a face whose neighbor is not one of the cells `crossing` says cross to another rank.
  // A neighbor at the same time step reads the trace itself.
  const auto localPass = [&](std::size_t begin, std::size_t end, const auto& crossing) {
    if (ghost) {
      return;
    }
    for (std::size_t index = begin; index < end; ++index) {
      allocateTraces(index);
      const auto& ltsSetup = cellInformation[index].ltsSetup;
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        const auto type = ltsSetup.faceBuffer(face);
        if (!type.has_value() || crossing(index, face)) {
          continue;
        }
        if (type == BufferType::StepIntegrals) {
          faceBuffers[index][face] = faceTraces[index][face];
          faceBuffersDevice[index][face] = faceTracesDevice[index][face];
        } else {
          allocateBuffer(index, face);
        }
      }
    }
  };
  // what crosses: what a copy cell writes for a neighbor on the other rank, or what a neighbor
  // there writes for a cell here, which this rank keeps as the ghost cell's
  const auto transferPass = [&](std::size_t begin, std::size_t end, const auto& crossing) {
    for (std::size_t index = begin; index < end; ++index) {
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if (crossing(index, face)) {
          checkCrossing(storage, layer, index, face);
          if (cellInformation[index].ltsSetup.faceBuffer(face).has_value()) {
            allocateBuffer(index, face);
          }
        }
      }
    }
  };

  std::vector<solver::RemoteCluster> remoteClusters;
  remoteClusters.reserve(regions.size());

  std::size_t counter = 0;

  // allocate all to-transfer buffers contiguously per region (note: region.rank)
  for (const auto& region : regions) {
    const auto crossing = [&](std::size_t index, std::size_t face) {
      return crossesTo(storage, layer, index, face, region);
    };
    localPass(counter, counter + region.count, crossing);

    // transfer allocation
    manager.align();
    const auto startPosition = manager.position();
    transferPass(counter, counter + region.count, crossing);
    manager.align();
    const auto endPosition = manager.position();

    const auto size = endPosition - startPosition;
    assert(size % typeSize == 0);
    // the offset into the buckets, which becomes a pointer once they are allocated
    // NOLINTNEXTLINE(performance-no-int-to-ptr)
    auto* startPtr = reinterpret_cast<void*>(startPosition);
    remoteClusters.emplace_back(startPtr, size / typeSize, datatype, region.rank, region.tag);

    counter += region.count;
  }

  // the rest is interior: all cells without regions, or the cells of an interior layer combined
  // into the copy layer
  localPass(counter, layer.size(), [](std::size_t, std::size_t) { return false; });

  LTS::withBuffersOf(layer,
                     [&](auto bucket) { layer.setEntrySize<decltype(bucket)>(manager.size()); });
  if (!ghost) {
    layer.setEntrySize<LTS::ZeroFaceTrace>(TraceSize * sizeof(Real<Cfg>));
  }

  return remoteClusters;
}

// The traces and the face buffers of one cell. A function of its own rather than the body of the
// loop over the cells: with the lambdas in an OpenMP loop, NVHPC 24.9 runs it wrongly (at -O2 and
// above already with one thread).
template <typename Cfg>
void setupBucketsOfCell(LTS::Layer& layer,
                        std::size_t cell,
                        Real<Cfg>* buffers,
                        Real<Cfg>* buffersDevice) {
  constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;
  auto& faceTraces = layer.var<LTS::FaceTraces>(Cfg())[cell];
  auto& faceBuffers = layer.var<LTS::FaceBuffers>(Cfg())[cell];
  const auto& ltsSetup = layer.var<LTS::CellInformation>()[cell].ltsSetup;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const auto size = bufferSize<Cfg>(ltsSetup, face);
    initBucketItem(faceTraces[face], buffers, TraceSize, true);
    if (size > 0) {
      initBucketItem(faceBuffers[face], buffers, size, true);
    }
    if constexpr (isDeviceOn()) {
      initBucketItem(
          layer.var<LTS::FaceTracesDevice>(Cfg())[cell][face], buffersDevice, TraceSize, false);
      if (size > 0) {
        initBucketItem(
            layer.var<LTS::FaceBuffersDevice>(Cfg())[cell][face], buffersDevice, size, false);
      }
    }
    assert(faceTraces[face] != nullptr || layer.getIdentifier().halo == HaloType::Ghost);
  }
}

template <typename Cfg>
void setupBuckets(LTS::Layer& layer, std::vector<solver::RemoteCluster>& comm) {
  constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;
  if (layer.getIdentifier().halo != HaloType::Ghost) {
    std::fill_n(layer.var<LTS::ZeroFaceTrace>(Cfg()), TraceSize, Real<Cfg>{0});
  }

  Real<Cfg>* buffers = nullptr;
  Real<Cfg>* buffersDevice = nullptr;
  LTS::withBuffersOf(layer, [&](auto bucket) {
    buffers = layer.var<decltype(bucket)>(Cfg());
    buffersDevice = layer.var<decltype(bucket)>(Cfg(), AllocationPlace::Device);
  });

#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    setupBucketsOfCell<Cfg>(layer, cell, buffers, buffersDevice);
  }

#ifndef NDEBUG
  // every pointer we handed out has to have been resolved against the bucket base by now
  const auto bucketBase = reinterpret_cast<std::uintptr_t>(buffers);
  std::size_t bucketSize = 0;
  LTS::withBuffersOf(layer,
                     [&](auto bucket) { bucketSize = layer.getEntrySize<decltype(bucket)>(); });
  const auto inside = [&](const Real<Cfg>* pointer, std::size_t size) {
    const auto address = reinterpret_cast<std::uintptr_t>(pointer);
    return address == 0 ||
           (address >= bucketBase && address + size * sizeof(Real<Cfg>) <= bucketBase + bucketSize);
  };
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto size = bufferSize<Cfg>(cellInformation[cell].ltsSetup, face);
      assert(inside(layer.var<LTS::FaceTraces>(Cfg())[cell][face], TraceSize));
      assert(size == 0 || inside(layer.var<LTS::FaceBuffers>(Cfg())[cell][face], size));
    }
  }
#endif

  for (auto& info : comm) {
    const auto offset = reinterpret_cast<intptr_t>(info.data);
    uint8_t* base = nullptr;
    if constexpr (isDeviceOn()) {
      base = reinterpret_cast<uint8_t*>(buffersDevice);
    } else {
      base = reinterpret_cast<uint8_t*>(buffers);
    }
    info.data = reinterpret_cast<void*>(base + offset);
  }
}

// The face neighbors of one cell. A function of its own rather than the body of the loop over the
// cells: with the lambdas in an OpenMP loop, NVHPC 24.9 runs it wrongly with several threads.
void setupFaceNeighborsOfCell(LTS::Storage& storage,
                              const CellLocalInformation& cellInformation,
                              const SecondaryCellLocalInformation& secondaryInformation,
                              std::array<void*, Cell::NumFaces>& faceNeighbors,
                              std::array<void*, Cell::NumFaces>* faceNeighborsDevice) {
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const auto& faceNeighbor = secondaryInformation.faceNeighbors[face];
    faceNeighbors[face] = nullptr;
    if (faceNeighborsDevice != nullptr) {
      (*faceNeighborsDevice)[face] = nullptr;
    }
    if (getBCType(cellInformation.faceTypes[face]) != BCType::External) {
      if (faceNeighbor == StoragePosition::NullPosition) {
        logError() << "A face that needs the Neighbor kernel has no face neighbor.";
      } else {
        // what the neighbor writes on the same face, which it knows by its own number, in the
        // reals of its own configuration
        const auto neighborFace = cellInformation.faceRelations[face][0];
        const auto neighborConfig = storage.layer(faceNeighbor.color).getIdentifier().config;
        dispatchConfig(neighborConfig, [&](auto config) {
          faceNeighbors[face] =
              storage.lookup<LTS::FaceBuffers>(config, faceNeighbor)[neighborFace];
          if constexpr (isDeviceOn()) {
            (*faceNeighborsDevice)[face] =
                storage.lookup<LTS::FaceBuffersDevice>(config, faceNeighbor)[neighborFace];
          }
        });
      }
      assert(faceNeighbors[face] != nullptr);
      if constexpr (isDeviceOn()) {
        assert((*faceNeighborsDevice)[face] != nullptr);
      }
    }
  }
}

void setupFaceNeighbors(LTS::Storage& storage, LTS::Layer& layer) {
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* secondaryCellInformation = layer.var<LTS::SecondaryInformation>();
  auto* faceNeighbors = layer.var<LTS::FaceNeighbors>();
  auto* faceNeighborsDevice = layer.var<LTS::FaceNeighborsDevice>();

#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    setupFaceNeighborsOfCell(storage,
                             cellInformation[cell],
                             secondaryCellInformation[cell],
                             faceNeighbors[cell],
                             faceNeighborsDevice == nullptr ? nullptr : &faceNeighborsDevice[cell]);
  }
}

/// The bytes that a face of a cell of the configuration `Cfg` keeps of its coupling to a neighbor
/// of the family `family` (LTS::Coupling) takes in the bucket, rounded up to the alignment.
template <typename Cfg>
constexpr std::size_t couplingBytes(std::size_t family) {
  const auto bytes = kernels::couplingSize<Cfg>(family) * sizeof(Real<Cfg>);
  return (bytes + Alignment - 1) / Alignment * Alignment;
}

/// Sizes the bucket of the couplings of a layer: one per face of a cell that keeps any (see
/// kernels::coupledFace).
template <typename Cfg>
void sizeCouplingBucket(LTS::Layer& layer) {
  std::size_t bytes = 0;
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      std::size_t family = 0;
      if (kernels::coupledFace<Cfg>(cellInformation[cell], face, &family)) {
        bytes += couplingBytes<Cfg>(family);
      }
    }
  }
  layer.setEntrySize<LTS::CouplingMatrices>(bytes);
}

/// Points each face of the cells of a layer that keeps something of the coupling to its neighbor to
/// its part of the bucket, on the host and on the device; the other faces to null.
template <typename Cfg>
void setupCoupling(LTS::Layer& layer) {
  auto* coupling = layer.var<LTS::Coupling>(Cfg());
  auto* couplingDevice = layer.var<LTS::CouplingDevice>(Cfg());
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  std::size_t offset = 0;
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      coupling[cell][face] = nullptr;
      couplingDevice[cell][face] = nullptr;
      std::size_t family = 0;
      if (kernels::coupledFace<Cfg>(cellInformation[cell], face, &family)) {
        // the offsets are aligned, and so a whole number of reals
        const auto realOffset = offset / sizeof(Real<Cfg>);
        coupling[cell][face] = layer.var<LTS::CouplingMatrices>(Cfg()) + realOffset;
        if constexpr (isDeviceOn()) {
          couplingDevice[cell][face] =
              layer.var<LTS::CouplingMatrices>(Cfg(), AllocationPlace::Device) + realOffset;
        }
        offset += couplingBytes<Cfg>(family);
      }
    }
  }
  assert(offset == layer.getEntrySize<LTS::CouplingMatrices>());
}

} // namespace

solver::HaloCommunication bucketsAndCommunication(LTS::Storage& storage, const MeshLayout& layout) {
  std::vector<std::vector<solver::RemoteCluster>> commInfo(storage.getColorMap().size());

  // the buffers of a layer are in the reals of its configuration
  for (auto& layer : storage.leaves()) {
    commInfo[layer.id()] = dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      return allocateTransferInfo<decltype(cfg)>(storage, layer, layout[layer.id()].regions);
    });
  }

  for (auto& layer : storage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { sizeCouplingBucket<decltype(cfg)>(layer); });
  }

  storage.allocateBuckets();

  for (auto& layer : storage.leaves()) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { setupBuckets<decltype(cfg)>(layer, commInfo[layer.id()]); });
  }
  for (auto& layer : storage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { setupCoupling<decltype(cfg)>(layer); });
  }
  for (auto& layer : storage.leaves(Ghost)) {
    setupFaceNeighbors(storage, layer);
  }

  solver::HaloCommunication communication;

  communication.resize(commInfo.size());
  for (auto& comm : communication) {
    comm.resize(commInfo.size());
  }

  const auto colorAdjust = [&](std::size_t color, HaloType halo) {
    auto id = storage.getColorMap().argument(color);
    id.halo = halo;
    return storage.getColorMap().colorId(id);
  };

  for (const auto& layer : storage.leaves()) {
    const auto& idInfo = layout[layer.id()].regions;
    if (layer.getIdentifier().halo == HaloType::Copy) {
      for (std::size_t i = 0; i < idInfo.size(); ++i) {
        const auto localId = colorAdjust(idInfo[i].localId, HaloType::Copy);
        const auto remoteId = colorAdjust(idInfo[i].remoteId, HaloType::Ghost);
        communication[localId][remoteId].copy.emplace_back(commInfo[layer.id()][i]);
      }
    }
    if (layer.getIdentifier().halo == HaloType::Ghost) {
      for (std::size_t i = 0; i < idInfo.size(); ++i) {
        const auto localId = colorAdjust(idInfo[i].remoteId, HaloType::Copy);
        const auto remoteId = colorAdjust(idInfo[i].localId, HaloType::Ghost);
        communication[localId][remoteId].ghost.emplace_back(commInfo[layer.id()][i]);
      }
    }
  }

  return communication;
}
} // namespace seissol::initializer
