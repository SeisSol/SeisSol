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
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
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

auto useBuffersDerivatives(const LTS::Storage& storage,
                           const LTS::Layer& layer,
                           std::size_t index,
                           const RemoteCellRegion& region) {
  std::array<bool, BufferCount> bufferPresence{};

  const auto& myPrimary = layer.var<LTS::CellInformation>()[index];
  const auto& mySecondary = layer.var<LTS::SecondaryInformation>()[index];

  // what we do here: we check whether one of our neighbor cells demands derivatives from us which
  // is in the same region. i.e. we jump onto the neighboring cell (if existent), look for the same
  // face we jumped over from the other side, and check the `neighborHasDerivatives` for the
  // original cell.
  for (std::size_t j = 0; j < Cell::NumFaces; ++j) {
    if (mySecondary.faceNeighbors[j] != StoragePosition::NullPosition) {
      const auto& primary = storage.lookup<LTS::CellInformation>(mySecondary.faceNeighbors[j]);
      const auto& secondary =
          storage.lookup<LTS::SecondaryInformation>(mySecondary.faceNeighbors[j]);

      const auto isCopyGhost = secondary.halo != mySecondary.halo &&
                               mySecondary.halo != HaloType::Interior &&
                               secondary.halo != HaloType::Interior;

      const auto colorCorrect = secondary.color == region.remoteId;

      if (colorCorrect && isCopyGhost &&
          (secondary.rank == region.rank || mySecondary.rank == region.rank)) {
        for (std::size_t k = 0; k < Cell::NumFaces; ++k) {
          if (secondary.faceNeighbors[k] != StoragePosition::NullPosition) {
            const auto& reverseSecondary =
                storage.lookup<LTS::SecondaryInformation>(secondary.faceNeighbors[k]);
            if (reverseSecondary.globalId == mySecondary.globalId) {
              const auto bufferType = primary.ltsSetup.neighborBuffer(k);
              if (!myPrimary.ltsSetup.hasBuffer(bufferType)) {
                logError()
                    << "Setup error: the given buffer type was requested, but are not present.";
              }
              bufferPresence[static_cast<std::size_t>(bufferType)] = true;
            }
          }
        }
      }
    }
  }

  // if there are suspected correctness issues, enable
  // bufferPresence.fill(true);
  return bufferPresence;
}

template <typename TypeP, typename TypeDeviceP, std::size_t SizeP>
struct LTSBuffer {
  using Type = TypeP;
  using TypeDevice = TypeDeviceP;
  static constexpr auto Size = SizeP;
};

/// Calls `caller` with the buffer of type `type` of a cell of the configuration `Cfg`.
template <typename Cfg, typename F>
constexpr auto callForBuffer(BufferType type, F caller) {
  switch (type) {
  case BufferType::Derivatives:
    caller(LTSBuffer<LTS::Derivatives,
                     LTS::DerivativesDevice,
                     kernels::SolverOf<Cfg>::DerivativesSize>());
    break;
  case BufferType::StepIntegrals:
    caller(LTSBuffer<LTS::StepIntegrals,
                     LTS::StepIntegralsDevice,
                     kernels::SolverOf<Cfg>::IntegralsSize>());
    break;
  case BufferType::AccumulatedIntegrals:
    caller(LTSBuffer<LTS::AccumulatedIntegrals,
                     LTS::AccumulatedIntegralsDevice,
                     kernels::SolverOf<Cfg>::IntegralsSize>());
    break;
  default:
    logError() << "Unknown LTS buffer type.";
    break;
  }
}

/// The number of values that the buffer `BufferT` of type `type` of a cell takes, with
/// `behindDerivatives` of them behind its derivatives.
template <typename BufferT>
constexpr std::size_t valuesOf(BufferType type, std::size_t behindDerivatives) {
  return BufferT::Size + (type == BufferType::Derivatives ? behindDerivatives : 0);
}

template <typename Cfg>
std::vector<solver::RemoteCluster>
    allocateTransferInfo(const LTS::Storage& storage,
                         LTS::Layer& layer,
                         const std::vector<RemoteCellRegion>& regions,
                         std::size_t behindDerivatives) {
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  BucketManager manager;

  const auto datatype = configValue(layer.getIdentifier().config).precision;
  const auto typeSize = sizeOfRealType(datatype);

  const auto allocate = [&](std::size_t index, BufferType type) {
    const bool hasBuffer = cellInformation[index].ltsSetup.hasBuffer(type);
    if (hasBuffer) {
      callForBuffer<Cfg>(type, [&](auto typeHelper) {
        using Buf = decltype(typeHelper);
        auto* offset =
            manager.markAllocate<Real<Cfg>>(valuesOf<Buf>(type, behindDerivatives) * typeSize);
        layer.var<typename Buf::Type>(Cfg())[index] = offset;
        layer.var<typename Buf::TypeDevice>(Cfg())[index] = offset;
      });
    }
  };

  const auto allocationPass =
      [&](std::size_t counter, const RemoteCellRegion& region, bool needed, BufferType type) {
        for (std::size_t i = 0; i < region.count; ++i) {
          const auto index = i + counter;
          const auto buffers = useBuffersDerivatives(storage, layer, index, region);
          if ((needed || layer.getIdentifier().halo != HaloType::Ghost) &&
              buffers[static_cast<std::size_t>(type)] == needed) {
            allocate(index, type);
          }
        }
      };

  std::vector<solver::RemoteCluster> remoteClusters;
  remoteClusters.reserve(regions.size());

  std::size_t counter = 0;

  // allocate all to-transfer buffers/derivatives contiguously (note: region.rank)
  // (thus do non-relevant buffers before and non-relevant derivatives afterwards)
  for (const auto& region : regions) {
    allocationPass(counter, region, false, BufferType::AccumulatedIntegrals);
    allocationPass(counter, region, false, BufferType::StepIntegrals);

    // transfer allocation
    manager.align();
    const auto startPosition = manager.position();
    allocationPass(counter, region, true, BufferType::StepIntegrals);
    allocationPass(counter, region, true, BufferType::AccumulatedIntegrals);
    allocationPass(counter, region, true, BufferType::Derivatives);
    manager.align();
    const auto endPosition = manager.position();
    const auto size = endPosition - startPosition;
    assert(size % typeSize == 0);

    // the offset into the buckets, which becomes a pointer once they are allocated
    // NOLINTNEXTLINE(performance-no-int-to-ptr)
    auto* startPtr = reinterpret_cast<void*>(startPosition);

    remoteClusters.emplace_back(startPtr, size / typeSize, datatype, region.rank, region.tag);

    allocationPass(counter, region, false, BufferType::Derivatives);

    counter += region.count;
  }

  // the rest is interior: all cells without regions, or the cells of an interior layer combined
  // into the copy layer
  for (std::size_t index = counter; index < layer.size(); ++index) {
    allocate(index, BufferType::AccumulatedIntegrals);
  }
  for (std::size_t index = counter; index < layer.size(); ++index) {
    allocate(index, BufferType::StepIntegrals);
  }
  for (std::size_t index = counter; index < layer.size(); ++index) {
    allocate(index, BufferType::Derivatives);
  }

  LTS::withBuffersOf(layer,
                     [&](auto bucket) { layer.setEntrySize<decltype(bucket)>(manager.size()); });

  return remoteClusters;
}

// The buckets of one cell. A function of its own rather than the body of the loop over the cells:
// with the lambdas in an OpenMP loop, NVHPC 24.9 runs it wrongly (at -O2 and above already with
// one thread).
template <typename Cfg, typename BufferT>
void setupBucketsOfCell(LTS::Layer& layer,
                        std::size_t cell,
                        BufferT* buffers,
                        BufferT* buffersDevice,
                        std::size_t behindDerivatives) {
  for (std::size_t type = 0; type < BufferCount; ++type) {
    callForBuffer<Cfg>(static_cast<BufferType>(type), [&](auto typeHelper) {
      using Buf = decltype(typeHelper);
      auto*& pointer = layer.var<typename Buf::Type>(Cfg())[cell];
      initBucketItem(
          pointer, buffers, valuesOf<Buf>(static_cast<BufferType>(type), behindDerivatives), true);
      assert(!layer.var<LTS::CellInformation>()[cell].ltsSetup.hasBuffer(
                 static_cast<BufferType>(type)) ||
             pointer != nullptr || layer.getIdentifier().halo == HaloType::Ghost);
    });
  }

  if constexpr (isDeviceOn()) {
    for (std::size_t type = 0; type < BufferCount; ++type) {
      callForBuffer<Cfg>(static_cast<BufferType>(type), [&](auto typeHelper) {
        using Buf = decltype(typeHelper);
        auto*& pointer = layer.var<typename Buf::TypeDevice>(Cfg())[cell];
        initBucketItem(pointer, buffersDevice, Buf::Size, false);
        assert(!layer.var<LTS::CellInformation>()[cell].ltsSetup.hasBuffer(
                   static_cast<BufferType>(type)) ||
               pointer != nullptr || layer.getIdentifier().halo == HaloType::Ghost);
      });
    }
  }
}

template <typename Cfg>
void setupBuckets(LTS::Layer& layer,
                  std::vector<solver::RemoteCluster>& comm,
                  std::size_t behindDerivatives) {
  Real<Cfg>* buffers = nullptr;
  Real<Cfg>* buffersDevice = nullptr;
  LTS::withBuffersOf(layer, [&](auto bucket) {
    buffers = layer.var<decltype(bucket)>(Cfg());
    buffersDevice = layer.var<decltype(bucket)>(Cfg(), AllocationPlace::Device);
  });

#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    setupBucketsOfCell<Cfg>(layer, cell, buffers, buffersDevice, behindDerivatives);
  }

#ifndef NDEBUG
  // every pointer we handed out has to have been resolved against the bucket base by now
  const auto bucketBase = reinterpret_cast<std::uintptr_t>(buffers);
  std::size_t bucketSize = 0;
  LTS::withBuffersOf(layer,
                     [&](auto bucket) { bucketSize = layer.getEntrySize<decltype(bucket)>(); });
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    for (std::size_t type = 0; type < BufferCount; ++type) {
      callForBuffer<Cfg>(static_cast<BufferType>(type), [&](auto typeHelper) {
        using Buf = decltype(typeHelper);
        const auto address =
            reinterpret_cast<std::uintptr_t>(layer.var<typename Buf::Type>(Cfg())[cell]);
        const auto size = valuesOf<Buf>(static_cast<BufferType>(type), behindDerivatives);
        const bool insideBucket =
            address >= bucketBase && address + size * sizeof(Real<Cfg>) <= bucketBase + bucketSize;
        assert(address == 0 || insideBucket);
      });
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
    if (getBCType(cellInformation.faceTypes[face]) != BCType::External) {
      const auto type = cellInformation.ltsSetup.neighborBuffer(face);

      if (faceNeighbor == StoragePosition::NullPosition) {
        logError() << "A face that needs the Neighbor kernel has no face neighbor.";
      } else {
        // the neighbor holds its buffers in the reals of its own configuration
        const auto neighborConfig = storage.layer(faceNeighbor.color).getIdentifier().config;
        dispatchConfig(neighborConfig, [&](auto config) {
          using NeighborCfg = decltype(config);
          callForBuffer<NeighborCfg>(type, [&](auto typeHandler) {
            using Buf = decltype(typeHandler);
            faceNeighbors[face] = storage.lookup<typename Buf::Type>(config, faceNeighbor);
            if constexpr (isDeviceOn()) {
              (*faceNeighborsDevice)[face] =
                  storage.lookup<typename Buf::TypeDevice>(config, faceNeighbor);
            }
          });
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

/// The bytes the coupling matrix of a face of a cell of the configuration `Cfg` towards a
/// neighbor of the family `family` takes in the bucket, rounded up to the alignment.
template <typename Cfg>
constexpr std::size_t couplingBytes(std::size_t family) {
  const auto bytes = kernels::couplingSize<Cfg>(family) * sizeof(Real<Cfg>);
  return (bytes + Alignment - 1) / Alignment * Alignment;
}

/// Sizes the bucket of the coupling matrices of a layer: one per face of a cell towards a neighbor
/// of another family in another configuration.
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

/// Points each face of the cells of a layer that converts the time integral of its neighbor with a
/// coupling matrix to its matrix in the bucket, on the host and on the device; the other faces to
/// null.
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

solver::HaloCommunication
    bucketsAndCommunication(LTS::Storage& storage,
                            const MeshLayout& layout,
                            const std::function<std::size_t(ConfigId)>& valuesBehindDerivatives) {
  std::vector<std::vector<solver::RemoteCluster>> commInfo(storage.getColorMap().size());

  // the buffers of a layer are in the reals of its configuration
  for (auto& layer : storage.leaves()) {
    const auto config = layer.getIdentifier().config;
    commInfo[layer.id()] = dispatchConfig(config, [&](auto cfg) {
      return allocateTransferInfo<decltype(cfg)>(
          storage, layer, layout[layer.id()].regions, valuesBehindDerivatives(config));
    });
  }

  for (auto& layer : storage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { sizeCouplingBucket<decltype(cfg)>(layer); });
  }

  storage.allocateBuckets();

  for (auto& layer : storage.leaves()) {
    const auto config = layer.getIdentifier().config;
    dispatchConfig(config, [&](auto cfg) {
      setupBuckets<decltype(cfg)>(layer, commInfo[layer.id()], valuesBehindDerivatives(config));
    });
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
