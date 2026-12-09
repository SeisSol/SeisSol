// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#include "MemoryManager.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Tree/Layer.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Solver/BoundaryStorage.h"

#include <memory>
#include <utils/logger.h>
#include <vector>
#include <yateto.h>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif // ACL_DEVICE

namespace seissol::initializer {

MemoryManager::MemoryManager(seissol::SeisSol& instance)
    : seissolInstance_(instance), iniConds_(builtConfigCount()) {}

void MemoryManager::initialize() {
  // initialize global matrices
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    GlobalDataInitializerOnHost::init<Cfg>(
        globalData_.onHost<Cfg>(), memoryAllocator_, memory::Memkind::Standard);
    if constexpr (seissol::isDeviceOn()) {
      GlobalDataInitializerOnDevice::init<Cfg>(
          globalData_.onDevice<Cfg>(), memoryAllocator_, memory::Memkind::DeviceGlobalMemory);
    }
  });
}

void MemoryManager::synchronizeTo(AllocationPlace place) {
  if (place == AllocationPlace::Device) {
    logInfo() << "Synchronizing data... (host->device)";
  } else {
    logInfo() << "Synchronizing data... (device->host)";
  }

  void* defaultStream = nullptr;

#ifdef ACL_DEVICE
  defaultStream = device::DeviceInstance::instance().api().getDefaultStream();
#endif
  ltsStorage_.synchronizeTo(place, defaultStream);
  boundaryStorages_.synchronizeTo(place, defaultStream);
  surfaceStorage_.synchronizeTo(place, defaultStream);
  for (auto& feature : seissolInstance_.features()) {
    feature->synchronizeTo(place, defaultStream);
  }

#ifdef ACL_DEVICE
  device::DeviceInstance::instance().api().syncDefaultStreamWithHost();
#endif
}

} // namespace seissol::initializer
