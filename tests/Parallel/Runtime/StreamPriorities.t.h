// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/ConfigRegistry.h"
#include "Initializer/BasicTypedefs.h"
#include "Memory/Tree/Colormap.h"
#include "Parallel/Runtime/Stream.h"

#include <cstddef>
#include <optional>
#include <vector>

namespace seissol::unit_test {

namespace streampriorities {

using parallel::runtime::StreamPriorityMode;

inline initializer::LayerIdentifier layer(HaloType halo, std::size_t lts) {
  return {halo, ConfigId{}, lts};
}

/// the priority of a layer with the given priorities set up; leaves none set up
inline std::optional<double>
    priorityWith(const char* value, std::size_t clusterCount, HaloType halo, std::size_t lts) {
  const auto priorities = parallel::runtime::streamPrioritiesFromString(value, clusterCount);
  REQUIRE(priorities.has_value());
  parallel::runtime::useStreamPriorities(priorities.value());
  const auto priority = parallel::runtime::streamPriorityOf(layer(halo, lts));
  parallel::runtime::useStreamPriorities({});
  return priority;
}

} // namespace streampriorities

TEST_CASE("Stream priorities read from SEISSOL_STREAM_PRIORITIES") {
  using parallel::runtime::streamPrioritiesFromString;
  using streampriorities::StreamPriorityMode;

  CHECK(streamPrioritiesFromString("", 3).value().mode == StreamPriorityMode::None);
  CHECK(streamPrioritiesFromString("none", 3).value().mode == StreamPriorityMode::None);
  CHECK(streamPrioritiesFromString("0", 3).value().mode == StreamPriorityMode::None);
  CHECK(streamPrioritiesFromString("Rate", 3).value().mode == StreamPriorityMode::Rate);
  CHECK(streamPrioritiesFromString("copy", 3).value().mode == StreamPriorityMode::Copy);
  CHECK(streamPrioritiesFromString("rate, copy", 3).value().mode == StreamPriorityMode::RateCopy);
  CHECK(streamPrioritiesFromString("copy,rate", 3).value().mode == StreamPriorityMode::RateCopy);

  const auto list = streamPrioritiesFromString("0:1,1:0.5,2-*:0.25", 4);
  REQUIRE(list.has_value());
  CHECK(list.value().mode == StreamPriorityMode::List);
  CHECK(list.value().perCluster == std::vector<double>{1.0, 0.5, 0.25, 0.25});

  // clusters left out get 0; clusters beyond the last one are ignored
  const auto range = streamPrioritiesFromString("1-2:0.75,7:1", 4);
  REQUIRE(range.has_value());
  CHECK(range.value().perCluster == std::vector<double>{0.0, 0.75, 0.75, 0.0});

  for (const char* invalid :
       {"1", "fast", "rate,", "0:2", "0:-1", "a:1", "0-:1", "0:", ":1", "0:1,"}) {
    CAPTURE(invalid);
    CHECK_FALSE(streamPrioritiesFromString(invalid, 4).has_value());
  }
}

TEST_CASE("Stream priorities of the layers") {
  using streampriorities::priorityWith;

  CHECK_FALSE(priorityWith("none", 3, HaloType::Copy, 0).has_value());

  // by the time step: cluster 0 the highest, the last one the lowest
  CHECK(priorityWith("rate", 3, HaloType::Interior, 0).value() == doctest::Approx(1.0));
  CHECK(priorityWith("rate", 3, HaloType::Copy, 1).value() == doctest::Approx(0.5));
  CHECK(priorityWith("rate", 3, HaloType::Interior, 2).value() == doctest::Approx(0.0));
  // a single cluster has nothing to come first
  CHECK_FALSE(priorityWith("rate", 1, HaloType::Interior, 0).has_value());

  CHECK(priorityWith("copy", 3, HaloType::Copy, 2).value() == doctest::Approx(1.0));
  CHECK(priorityWith("copy", 3, HaloType::Interior, 0).value() == doctest::Approx(0.0));

  // both: the copy layer of a cluster just above its interior layer, below the faster clusters
  CHECK(priorityWith("rate,copy", 2, HaloType::Copy, 0).value() == doctest::Approx(1.0));
  CHECK(priorityWith("rate,copy", 2, HaloType::Interior, 0).value() == doctest::Approx(2.0 / 3.0));
  CHECK(priorityWith("rate,copy", 2, HaloType::Copy, 1).value() == doctest::Approx(1.0 / 3.0));
  CHECK(priorityWith("rate,copy", 2, HaloType::Interior, 1).value() == doctest::Approx(0.0));

  CHECK(priorityWith("0:1,1-*:0.5", 3, HaloType::Interior, 2).value() == doctest::Approx(0.5));
  CHECK(priorityWith("1:1", 3, HaloType::Copy, 0).value() == doctest::Approx(0.0));
}

} // namespace seissol::unit_test
