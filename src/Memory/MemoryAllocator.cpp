// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#include "MemoryAllocator.h"

#include "Kernels/Common.h"

#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <cstring>
// posix_memalign is POSIX and only declared by the C header
#include <stdlib.h> // NOLINT(modernize-deprecated-headers)
#include <type_traits>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

#ifdef _WIN32
#include <malloc.h>
#endif

// TODO: add Device/#48; then refactor away most ifdefs in this file

namespace {
#ifdef USE_MEMKIND
constexpr bool HasHBM = true;
#else
constexpr bool HasHBM = false;
#endif

// Windows has no posix_memalign; there, memory with an alignment needs to come from _aligned_malloc
// and be returned via _aligned_free. Hence, all standard allocations go through the latter there
// (also those which do not need an alignment) to keep the deallocation uniform.
void* allocateStandard(size_t size, size_t alignment) {
#ifdef _WIN32
  const size_t windowsAlignment =
      (alignment % sizeof(void*) != 0) ? alignof(std::max_align_t) : alignment;
  return _aligned_malloc(size, windowsAlignment);
#else
  if (alignment % (sizeof(void*)) != 0) {
    return malloc(size);
  } else {
    void* ptrBuffer{nullptr};
    if (posix_memalign(&ptrBuffer, alignment, size) != 0) {
      return nullptr;
    }
    return ptrBuffer;
  }
#endif
}

void freeStandard(void* pointer) {
#ifdef _WIN32
  _aligned_free(pointer);
#else
  ::free(pointer);
#endif
}
} // namespace

namespace seissol::memory {

void* allocate(size_t size, size_t alignment, Memkind memkind) {
  // presumably a clang-tidy bug; it'd want to make ptrBuffer const
  // NOLINTNEXTLINE(misc-const-correctness)
  void* ptrBuffer{nullptr};
  bool error = false;

  // handle zero-size allocations
  if (size == 0) {
    ptrBuffer = nullptr;
    return ptrBuffer;
  }

  // switch memkind; reproducing legacy behavior
  if (memkind == Memkind::HighBandwidth && !HasHBM) {
    memkind = Memkind::Standard;
  }
  if ((memkind == Memkind::DeviceUnifiedMemory || memkind == Memkind::PinnedMemory) &&
      !isDeviceOn()) {
    memkind = Memkind::Standard;
  }

  if (memkind == Memkind::Standard) {
    ptrBuffer = allocateStandard(size, alignment);
    error = (ptrBuffer == nullptr);
  } else if (memkind == Memkind::HighBandwidth) {
#ifdef USE_MEMKIND
    if (alignment % (sizeof(void*)) != 0) {
      ptrBuffer = hbw_malloc(size);
      error = (ptrBuffer == nullptr);
    } else {
      error = (hbw_posix_memalign(&ptrBuffer, alignment, size) != 0);
    }
#endif
  } else if (memkind == Memkind::DeviceGlobalMemory) {
#ifdef ACL_DEVICE
    ptrBuffer = device::DeviceInstance::instance().api().allocGlobMem(size);
#endif
  } else if (memkind == Memkind::DeviceUnifiedMemory) {
#ifdef ACL_DEVICE
    ptrBuffer = device::DeviceInstance::instance().api().allocUnifiedMem(size);
#endif
  } else if (memkind == Memkind::PinnedMemory) {
#ifdef ACL_DEVICE
    ptrBuffer = device::DeviceInstance::instance().api().allocPinnedMem(size);
  } else if (memkind == Memkind::DeviceGlobalCompressed) {
    ptrBuffer = device::DeviceInstance::instance().api().allocGlobMem(size, true);
#endif
  } else {
    logError() << "unknown memkind type used ("
               << static_cast<std::underlying_type_t<Memkind>>(memkind)
               << "). Please, refer to the documentation";
  }

  if (error || ptrBuffer == nullptr) {
    logError() << "The malloc failed (bytes:" << size << ", alignment:" << alignment
               << ", memkind:" << static_cast<std::underlying_type_t<Memkind>>(memkind) << ").";
  }

  return ptrBuffer;
}

void free(void* pointer, Memkind memkind) {

  if (memkind == Memkind::HighBandwidth && !HasHBM) {
    memkind = Memkind::Standard;
  }
  if ((memkind == Memkind::DeviceUnifiedMemory || memkind == Memkind::PinnedMemory) &&
      !isDeviceOn()) {
    memkind = Memkind::Standard;
  }

  if (memkind == Memkind::Standard) {
    freeStandard(pointer);
  } else if (memkind == Memkind::HighBandwidth) {
#ifdef USE_MEMKIND
    hbw_free(pointer);
#endif
  } else if (memkind == Memkind::DeviceGlobalMemory) {
#ifdef ACL_DEVICE
    device::DeviceInstance::instance().api().freeGlobMem(pointer);
#endif
  } else if (memkind == Memkind::DeviceUnifiedMemory) {
#ifdef ACL_DEVICE
    device::DeviceInstance::instance().api().freeUnifiedMem(pointer);
#endif
  } else if (memkind == Memkind::PinnedMemory) {
#ifdef ACL_DEVICE
    device::DeviceInstance::instance().api().freePinnedMem(pointer);
  } else if (memkind == Memkind::DeviceGlobalCompressed) {
    device::DeviceInstance::instance().api().freeGlobMem(pointer);
#endif
  } else {
    logError() << "unknown memkind type used ("
               << static_cast<std::underlying_type_t<Memkind>>(memkind)
               << "). Please, refer to the documentation";
  }
}

void memcopy(void* dst, const void* src, std::size_t size, Memkind dstMemkind, Memkind srcMemkind) {
  // nothing to copy, e.g. from an empty array, whose pointer may be null, which std::memcpy must
  // not get even then
  if (size == 0) {
    return;
  }
  if (dstMemkind == Memkind::DeviceGlobalMemory && srcMemkind != Memkind::DeviceGlobalMemory) {
#ifdef ACL_DEVICE
    // On the default stream, and waited for: a kernel may read the data on any stream from here
    // on. AbstractAPI::copyTo is cudaMemcpy on NVIDIA GPUs, which returns once a small array is
    // staged; the device gets it later, and no stream of ours waits for that.
    auto& api = device::DeviceInstance::instance().api();
    api.copyToAsync(dst, src, size, api.getDefaultStream());
    api.syncDefaultStreamWithHost();
#endif
  } else if (dstMemkind != Memkind::DeviceGlobalMemory &&
             srcMemkind == Memkind::DeviceGlobalMemory) {
#ifdef ACL_DEVICE
    device::DeviceInstance::instance().api().copyFrom(dst, src, size);
#endif
  } else if (dstMemkind == Memkind::DeviceGlobalMemory &&
             srcMemkind == Memkind::DeviceGlobalMemory) {
#ifdef ACL_DEVICE
    // (as above; cudaMemcpy does not wait for a copy within the device at all)
    auto& api = device::DeviceInstance::instance().api();
    api.copyBetweenAsync(dst, src, size, api.getDefaultStream());
    api.syncDefaultStreamWithHost();
#endif
  } else {
    std::memcpy(dst, src, size);
  }
}

void memzero(void* dst, std::size_t size, enum Memkind memkind) {
  // (as for memcopy)
  if (size == 0) {
    return;
  }
  if (memkind == Memkind::DeviceGlobalMemory) {
#ifdef ACL_DEVICE
    auto* defaultStream = device::DeviceInstance::instance().api().getDefaultStream();
    device::DeviceInstance::instance().algorithms().fillArray(
        reinterpret_cast<char*>(dst), static_cast<char>(0), size, defaultStream);
    device::DeviceInstance::instance().api().syncDefaultStreamWithHost();
#else
    assert(false);
#endif
  } else {
    std::memset(dst, 0, size);
  }
}

void* hostToDevicePointer(void* host, enum Memkind memkind) {
  if (host == nullptr) {
    return nullptr;
  }
  if (memkind == Memkind::PinnedMemory) {
#ifdef ACL_DEVICE
    return device::DeviceInstance::instance().api().devicePointer(host);
#else
    return host;
#endif
  } else {
    return host;
  }
}

void printMemoryAlignment(const std::vector<std::vector<unsigned long long>>& memoryAlignment) {
  logDebug() << "Printing memory alignment per struct";
  for (const auto& alignment : memoryAlignment) {
    logDebug() << alignment[0] << "," << alignment[1];
  }
}

ManagedAllocator::~ManagedAllocator() {
  for (const auto& [memkind, pointer] : dataMemoryAddresses_) {
    free(pointer, memkind);
  }

  // reset memory vectors
  dataMemoryAddresses_.clear();
}

void* ManagedAllocator::allocateMemory(size_t size, size_t alignment, enum Memkind memkind) {
  // NOLINTNEXTLINE(misc-const-correctness)
  void* const ptrBuffer = allocate(size, alignment, memkind);
  dataMemoryAddresses_.emplace_back(memkind, ptrBuffer);
  return ptrBuffer;
}

} // namespace seissol::memory
