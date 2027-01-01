// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Monitoring/DeviceTimeline.h"
#include "Core/Monitoring/DeviceTimer.h"
#include "Core/Monitoring/LoopStatistics.h"

#include <cstddef>

namespace seissol::unit_test {

TEST_CASE("The loops on a device that do not get timed" * doctest::test_suite("monitoring")) {
  LoopStatistics ls;
  ls.addRegion("work");
  const unsigned work = ls.getRegion("work");
  SampledLoops loops;
  constexpr double Short = DeviceTimeline::LongLoop / 10;
  constexpr double Long = DeviceTimeline::LongLoop * 3;

  // nothing is known about the first loops
  CHECK_FALSE(loops.areShort());
  for (std::size_t i = 0; i + 1 < SampledLoops::DecidingLoops; ++i) {
    loops.addTimed(Short, false);
    CHECK_FALSE(loops.areShort());
  }
  // (one loop that takes longer does not make them long)
  loops.addTimed(2 * DeviceTimeline::LongLoop, false);
  CHECK(loops.areShort());

  // the others count with the mean time of these
  const double mean = (15 * Short + 2 * DeviceTimeline::LongLoop) / 16;
  for (int i = 0; i < 100; ++i) {
    loops.addSkipped(50, 0);
  }
  CHECK(ls.regionTime(work) == 0.0);
  loops.finish(ls, work);
  CHECK(ls.regionTime(work) == doctest::Approx(100 * mean));

  // an epoch without any timed loop: they count in the next one
  CHECK(loops.areShort());
  loops.addSkipped(50, 0);
  loops.finish(ls, work);
  CHECK(ls.regionTime(work) == doctest::Approx(100 * mean));
  loops.addSkipped(50, 0);
  loops.addTimed(Short, true);
  loops.finish(ls, work);
  CHECK(ls.regionTime(work) == doctest::Approx(100 * mean + 2 * Short));
  loops.finish(ls, work);
  CHECK(ls.regionTime(work) == doctest::Approx(100 * mean + 2 * Short));

  // those in the windows stand for the others, not e.g. the first ones of a run
  loops.addTimed(Long, false);
  loops.addTimed(Short, true);
  loops.addTimed(3 * Short, true);
  loops.addSkipped(50, 0);
  loops.finish(ls, work);
  CHECK(ls.regionTime(work) == doctest::Approx(100 * mean + 4 * Short));
}

TEST_CASE("Whether loops on a device are short" * doctest::test_suite("monitoring")) {
  constexpr double Short = DeviceTimeline::LongLoop / 10;
  constexpr double Long = DeviceTimeline::LongLoop * 3;
  SampledLoops loops;
  const auto add = [&](double time) {
    const bool before = loops.areShort();
    for (std::size_t i = 0; i < SampledLoops::DecidingLoops; ++i) {
      CHECK(loops.areShort() == before);
      loops.addTimed(time, i % 2 == 0);
    }
  };

  // the first loops build graphs
  add(Long);
  CHECK_FALSE(loops.areShort());
  add(Short);
  CHECK(loops.areShort());
  // loops may get longer, e.g. with other work on the device
  add(Long);
  CHECK_FALSE(loops.areShort());
  add(Short);
  CHECK(loops.areShort());
}

} // namespace seissol::unit_test
