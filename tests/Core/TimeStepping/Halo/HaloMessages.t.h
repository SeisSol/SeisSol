// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Halo/HaloMessages.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <tuple>
#include <vector>

namespace seissol::unit_test {

namespace halomessages {

inline initializer::LTSColorMap colorMap() {
  return initializer::LTSColorMap(
      initializer::EnumLayer<HaloType>({HaloType::Ghost, HaloType::Copy, HaloType::Interior}),
      initializer::EnumLayer<std::size_t>({0, 1, 2}),
      initializer::EnumLayer<ConfigId>({0, 1, 2}));
}

/// What the cells of a time cluster and a configuration write for those of another one, from the
/// rank `from` to the rank `to`.
struct Crossing {
  int from;
  int to;
  std::size_t writerCluster;
  ConfigId writerConfig;
  std::size_t readerCluster;
  ConfigId readerConfig;
  std::size_t bytes;
};

/// The configuration 2 computes in single precision, the others in double precision.
inline RealType realsOf(ConfigId config) { return config == 2 ? RealType::F32 : RealType::F64; }

/// The parts on one of the ranks, as they come from its layers.
inline std::vector<solver::HaloPart> partsOf(int rank, const std::vector<Crossing>& crossings) {
  const auto colors = colorMap();
  std::vector<solver::HaloPart> parts;
  std::vector<std::size_t> regions(colors.size());
  for (const auto& crossing : crossings) {
    if (crossing.from != rank && crossing.to != rank) {
      continue;
    }
    const bool sent = crossing.from == rank;
    const auto writer = colors.colorId(
        {sent ? HaloType::Copy : HaloType::Ghost, crossing.writerConfig, crossing.writerCluster});
    const auto reader =
        colors.colorId({HaloType::Copy, crossing.readerConfig, crossing.readerCluster});
    const auto tag =
        colors.colorId({HaloType::Copy, crossing.writerConfig, crossing.writerCluster}) +
        colors.size() * reader;
    parts.push_back({.sent = sent,
                     .rank = sent ? crossing.to : crossing.from,
                     .writerCluster = crossing.writerCluster,
                     .readerCluster = crossing.readerCluster,
                     .writerConfig = crossing.writerConfig,
                     .readerConfig = crossing.readerConfig,
                     .datatype = realsOf(crossing.writerConfig),
                     .tag = tag,
                     .layer = writer,
                     .region = regions[writer]++,
                     .bytes = crossing.bytes});
  }
  return parts;
}

/// The memory of the layers of a rank, and the exchange of its halo.
struct Halo {
  std::vector<solver::HaloPart> parts;
  std::vector<std::size_t> sizes;
  std::vector<std::vector<std::uint8_t>> memory;
  solver::HaloCommunication exchanges;

  Halo(int rank, const std::vector<Crossing>& crossings, std::size_t before)
      : parts(partsOf(rank, crossings)), sizes(colorMap().size(), before) {
    solver::placeHaloParts(parts, sizes);
    std::vector<void*> begins;
    for (const auto size : sizes) {
      memory.emplace_back(size);
      begins.push_back(memory.back().data());
    }
    exchanges = solver::haloExchanges(parts, begins, colorMap());
  }

  [[nodiscard]] std::uint8_t* address(const solver::HaloPart& part) {
    return memory.at(part.home).data() + part.offset;
  }

  [[nodiscard]] const solver::HaloExchange* find(std::size_t local, std::size_t remote) const {
    const auto found = std::ranges::find_if(exchanges, [&](const auto& exchange) {
      return exchange.localCluster == local && exchange.remoteCluster == remote;
    });
    return found == exchanges.end() ? nullptr : &*found;
  }
};

/// Delivers the messages from `from` to `to` as MPI does, by their ranks and tags.
inline void deliver(int fromRank, const Halo& from, int toRank, const Halo& to) {
  for (const auto& receiving : to.exchanges) {
    for (const auto& ghost : receiving.regions.ghost) {
      if (ghost.rank != fromRank) {
        continue;
      }
      std::size_t matches = 0;
      for (const auto& sending : from.exchanges) {
        for (const auto& copy : sending.regions.copy) {
          if (copy.rank == toRank && copy.tag == ghost.tag) {
            ++matches;
            CHECK(copy.size == ghost.size);
            CHECK(copy.datatype == ghost.datatype);
            CHECK(sending.localCluster == receiving.remoteCluster);
            CHECK(sending.remoteCluster == receiving.localCluster);
            std::copy_n(static_cast<const std::uint8_t*>(copy.data),
                        copy.size * sizeOfRealType(copy.datatype),
                        static_cast<std::uint8_t*>(ghost.data));
          }
        }
      }
      CHECK(matches == 1);
    }
  }
}

} // namespace halomessages

TEST_CASE("One message takes what crosses to a rank for all configurations" *
          doctest::test_suite("solver")) {
  using namespace halomessages;
  // the ranks 0 and 1 exchange between the time clusters 0 and 1 and within 1, the rank 2 has one
  // configuration
  const std::vector<Crossing> crossings{{.from = 0,
                                         .to = 1,
                                         .writerCluster = 1,
                                         .writerConfig = 1,
                                         .readerCluster = 1,
                                         .readerConfig = 0,
                                         .bytes = 64},
                                        {.from = 0,
                                         .to = 1,
                                         .writerCluster = 1,
                                         .writerConfig = 0,
                                         .readerCluster = 1,
                                         .readerConfig = 1,
                                         .bytes = 192},
                                        {.from = 0,
                                         .to = 1,
                                         .writerCluster = 1,
                                         .writerConfig = 0,
                                         .readerCluster = 1,
                                         .readerConfig = 0,
                                         .bytes = 128},
                                        {.from = 0,
                                         .to = 1,
                                         .writerCluster = 1,
                                         .writerConfig = 2,
                                         .readerCluster = 1,
                                         .readerConfig = 0,
                                         .bytes = 320},
                                        {.from = 1,
                                         .to = 0,
                                         .writerCluster = 1,
                                         .writerConfig = 0,
                                         .readerCluster = 1,
                                         .readerConfig = 1,
                                         .bytes = 64},
                                        {.from = 1,
                                         .to = 0,
                                         .writerCluster = 1,
                                         .writerConfig = 1,
                                         .readerCluster = 1,
                                         .readerConfig = 0,
                                         .bytes = 64},
                                        {.from = 1,
                                         .to = 0,
                                         .writerCluster = 0,
                                         .writerConfig = 1,
                                         .readerCluster = 1,
                                         .readerConfig = 1,
                                         .bytes = 64},
                                        {.from = 0,
                                         .to = 1,
                                         .writerCluster = 1,
                                         .writerConfig = 1,
                                         .readerCluster = 0,
                                         .readerConfig = 1,
                                         .bytes = 256},
                                        {.from = 0,
                                         .to = 2,
                                         .writerCluster = 1,
                                         .writerConfig = 1,
                                         .readerCluster = 1,
                                         .readerConfig = 1,
                                         .bytes = 64},
                                        {.from = 2,
                                         .to = 0,
                                         .writerCluster = 1,
                                         .writerConfig = 1,
                                         .readerCluster = 1,
                                         .readerConfig = 1,
                                         .bytes = 64}};
  // the ranks find them in different orders, and have different things in front of them
  auto reversed = crossings;
  std::ranges::reverse(reversed);
  std::vector<Halo> halos;
  halos.emplace_back(0, crossings, 640);
  halos.emplace_back(1, reversed, 0);
  halos.emplace_back(2, reversed, 64);

  // The rank 0 sends within the cluster 1: a message in each of the two kinds of reals to the rank
  // 1, and one to the rank 2. Without joining the parts, they would be five.
  const auto* within = halos[0].find(1, 1);
  REQUIRE(within != nullptr);
  CHECK(within->regions.copy.size() == 3);
  CHECK(within->regions.ghost.size() == 2);
  const auto colors = colorMap();
  const auto sorted = [](std::vector<std::size_t> values) {
    std::ranges::sort(values);
    return values;
  };
  CHECK(sorted(within->copyLayers) == sorted({colors.colorId({HaloType::Copy, 0, 1}),
                                              colors.colorId({HaloType::Copy, 1, 1}),
                                              colors.colorId({HaloType::Copy, 2, 1})}));
  CHECK(sorted(within->ghostLayers) ==
        sorted({colors.colorId({HaloType::Ghost, 0, 1}), colors.colorId({HaloType::Ghost, 1, 1})}));
  const auto* between = halos[0].find(1, 0);
  REQUIRE(between != nullptr);
  CHECK(between->regions.copy.size() == 1);
  CHECK(between->regions.ghost.size() == 1);
  CHECK(halos[0].exchanges.size() == 2);

  // every part arrives where the other rank expects it
  const auto value = [](const solver::HaloPart& part, int sender) {
    const auto writer = (3 * part.writerCluster) + part.writerConfig;
    const auto reader = (3 * part.readerCluster) + part.readerConfig;
    return static_cast<std::uint8_t>(1 + sender + (3 * writer) + (27 * reader));
  };
  for (int rank = 0; rank < 3; ++rank) {
    for (const auto& part : halos[rank].parts) {
      if (part.sent) {
        std::fill_n(halos[rank].address(part), part.bytes, value(part, rank));
      }
    }
  }
  for (int from = 0; from < 3; ++from) {
    for (int to = 0; to < 3; ++to) {
      deliver(from, halos[from], to, halos[to]);
    }
  }
  for (auto& halo : halos) {
    for (const auto& part : halo.parts) {
      if (!part.sent) {
        CAPTURE(part.rank);
        CAPTURE(part.writerConfig);
        CAPTURE(part.readerConfig);
        CHECK(std::all_of(halo.address(part), halo.address(part) + part.bytes, [&](auto byte) {
          return byte == value(part, part.rank);
        }));
      }
    }
  }
}

TEST_CASE("The parts of the messages of the halo exchange do not overlap" *
          doctest::test_suite("solver")) {
  using namespace halomessages;
  std::vector<Crossing> crossings;
  for (const int other : {1, 2, 3}) {
    for (ConfigId writer = 0; writer < 3; ++writer) {
      for (ConfigId reader = 0; reader < 3; ++reader) {
        for (std::size_t cluster = 0; cluster < 3; ++cluster) {
          crossings.push_back({.from = 0,
                               .to = other,
                               .writerCluster = cluster,
                               .writerConfig = writer,
                               .readerCluster = (cluster + reader) % 3,
                               .readerConfig = reader,
                               .bytes = 64 * (1 + (writer + reader + cluster) % 4)});
          crossings.push_back(crossings.back());
          std::swap(crossings.back().from, crossings.back().to);
        }
      }
    }
  }
  constexpr std::size_t Before = 128;
  const Halo halo(0, crossings, Before);

  std::vector<std::vector<int>> used;
  used.reserve(halo.sizes.size());
  for (const auto size : halo.sizes) {
    used.emplace_back(size, 0);
  }
  for (const auto& part : halo.parts) {
    CHECK(part.offset >= Before);
    REQUIRE(part.offset + part.bytes <= used[part.home].size());
    for (std::size_t i = 0; i < part.bytes; ++i) {
      ++used[part.home][part.offset + i];
    }
  }
  for (const auto& layer : used) {
    // each byte behind what the layer had is part of one message
    CHECK(std::accumulate(layer.begin(), layer.begin() + Before, 0) == 0);
    CHECK(std::all_of(layer.begin() + Before, layer.end(), [](int count) { return count == 1; }));
  }
}

TEST_CASE("With one configuration, each region of a layer is a message of its own" *
          doctest::test_suite("solver")) {
  using namespace halomessages;
  std::vector<Crossing> crossings;
  for (const int other : {1, 2, 3}) {
    crossings.push_back({.from = 0,
                         .to = other,
                         .writerCluster = 1,
                         .writerConfig = 1,
                         .readerCluster = 1,
                         .readerConfig = 1,
                         .bytes = 64});
    crossings.push_back({.from = other,
                         .to = 0,
                         .writerCluster = 1,
                         .writerConfig = 1,
                         .readerCluster = 1,
                         .readerConfig = 1,
                         .bytes = 128});
  }
  const Halo halo(0, crossings, 64);
  REQUIRE(halo.exchanges.size() == 1);
  const auto& exchange = halo.exchanges.front();
  CHECK(exchange.regions.copy.size() == 3);
  CHECK(exchange.regions.ghost.size() == 3);
  CHECK(exchange.copyLayers.size() == 1);
  CHECK(exchange.ghostLayers.size() == 1);
  for (const auto& part : halo.parts) {
    CHECK(part.home == part.layer);
  }
}

} // namespace seissol::unit_test
