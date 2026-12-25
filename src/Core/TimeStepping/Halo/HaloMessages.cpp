// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "HaloMessages.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <map>
#include <tuple>
#include <utility>
#include <vector>

namespace seissol::solver {

void placeHaloParts(std::vector<HaloPart>& parts, std::vector<std::size_t>& memory) {
  // the other rank sorts the same parts by the same values, but for `sent`
  std::ranges::sort(parts, {}, [](const HaloPart& part) {
    return std::tuple(part.message(), part.writerConfig, part.readerConfig);
  });

  const HaloPart* previous = nullptr;
  for (auto& part : parts) {
    const bool sameMessage = previous != nullptr && previous->message() == part.message();
    part.home = sameMessage ? previous->home : part.layer;
    part.offset = memory.at(part.home);
    memory[part.home] += part.bytes;
    previous = &part;
  }
}

HaloCommunication haloExchanges(const std::vector<HaloPart>& parts,
                                const std::vector<void*>& memory,
                                const initializer::LTSColorMap& colorMap) {
  const auto addLayer =
      [&](std::vector<std::size_t>& layers, HaloType halo, ConfigId config, std::size_t cluster) {
        const auto color = colorMap.colorId(initializer::LayerIdentifier(halo, config, cluster));
        if (std::ranges::find(layers, color) == layers.end()) {
          layers.push_back(color);
        }
      };

  // by the time cluster here, and the one on the other ranks
  std::map<std::pair<std::size_t, std::size_t>, HaloExchange> exchanges;
  const HaloPart* previous = nullptr;
  for (const auto& part : parts) {
    const auto here = part.sent ? part.writerCluster : part.readerCluster;
    const auto there = part.sent ? part.readerCluster : part.writerCluster;
    auto& exchange = exchanges[std::pair(here, there)];
    exchange.localCluster = here;
    exchange.remoteCluster = there;
    addLayer(exchange.copyLayers,
             HaloType::Copy,
             part.sent ? part.writerConfig : part.readerConfig,
             here);
    addLayer(exchange.ghostLayers,
             HaloType::Ghost,
             part.sent ? part.readerConfig : part.writerConfig,
             there);

    auto& regions = part.sent ? exchange.regions.copy : exchange.regions.ghost;
    assert(part.bytes % sizeOfRealType(part.datatype) == 0);
    const auto size = part.bytes / sizeOfRealType(part.datatype);
    if (previous != nullptr && previous->message() == part.message()) {
      assert(part.home == previous->home && part.offset == previous->offset + previous->bytes);
      regions.back().size += size;
    } else {
      // the first part is the same on both sides, and in no other message
      auto* data = static_cast<std::uint8_t*>(memory.at(part.home)) + part.offset;
      regions.emplace_back(data, size, part.datatype, part.rank, part.tag);
    }
    previous = &part;
  }

  HaloCommunication communication;
  communication.reserve(exchanges.size());
  for (auto& [clusters, exchange] : exchanges) {
    communication.push_back(std::move(exchange));
  }
  return communication;
}

} // namespace seissol::solver
