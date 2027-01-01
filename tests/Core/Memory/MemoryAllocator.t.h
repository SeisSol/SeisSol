// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Memory/MemoryAllocator.h"

#include <algorithm>
#include <cstddef>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::unit_test {

#ifdef ACL_DEVICE

TEST_CASE("What is copied to the device is there for the work on any stream" *
          doctest::test_suite("memory")) {
  using memory::Memkind;
  const auto& device = ::device::DeviceInstance::instance();
  device.api().setDevice(0);
  device.api().initialize();
  {
    // as the pointers of a small batch, the global matrices and the data of a whole layer
    constexpr int Rounds = 200;
    const std::vector<std::size_t> counts{16, 4096, 65536, 1048576};
    void* stream = device.api().createStream();
    memory::MemkindArray<int> onDevice(counts.back(), Memkind::DeviceGlobalMemory);
    memory::MemkindArray<int> copyOnDevice(counts.back(), Memkind::DeviceGlobalMemory);
    std::vector<int> back(counts.back());
    for (const auto count : counts) {
      CAPTURE(count);
      const auto arrives = [&](const memory::MemkindArray<int>& array, int value) {
        device.api().copyFromAsync(back.data(), array.data(), count * sizeof(int), stream);
        device.api().syncStreamWithHost(stream);
        return std::all_of(
            back.begin(), back.begin() + count, [value](int entry) { return entry == value; });
      };
      int fromHost = 0;
      int withinDevice = 0;
      for (int round = 1; round <= Rounds; ++round) {
        const std::vector<int> values(count, round);
        memory::memcopyTyped(
            onDevice.data(), values.data(), count, Memkind::DeviceGlobalMemory, Memkind::Standard);
        fromHost += arrives(onDevice, round) ? 1 : 0;
        memory::memcopyTyped(copyOnDevice.data(),
                             onDevice.data(),
                             count,
                             Memkind::DeviceGlobalMemory,
                             Memkind::DeviceGlobalMemory);
        withinDevice += arrives(copyOnDevice, round) ? 1 : 0;
      }
      CHECK(fromHost == Rounds);
      CHECK(withinDevice == Rounds);
    }
    device.api().destroyGenericStream(stream);
  }

  // as in main(); otherwise, the device is torn down only by static destructors at exit
  device.api().finalize();
}

#endif

} // namespace seissol::unit_test
