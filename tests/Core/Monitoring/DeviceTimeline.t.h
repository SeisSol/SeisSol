// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Monitoring/DeviceTimeline.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <random>
#include <utility>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("The busy time of the device counts each moment once" *
          doctest::test_suite("monitoring")) {
  using Intervals = std::vector<std::pair<double, double>>;
  CHECK(DeviceTimeline::unionLength({}) == doctest::Approx(0.0));
  CHECK(DeviceTimeline::unionLength(Intervals{{1.0, 3.0}}) == doctest::Approx(2.0));
  // apart, overlapping, contained, and touching; in any order
  CHECK(DeviceTimeline::unionLength(Intervals{{5.0, 6.0}, {1.0, 3.0}}) == doctest::Approx(3.0));
  CHECK(DeviceTimeline::unionLength(Intervals{{2.0, 4.0}, {1.0, 3.0}}) == doctest::Approx(3.0));
  CHECK(DeviceTimeline::unionLength(Intervals{{1.0, 5.0}, {2.0, 3.0}}) == doctest::Approx(4.0));
  CHECK(DeviceTimeline::unionLength(Intervals{{3.0, 4.0}, {1.0, 3.0}}) == doctest::Approx(3.0));
  CHECK(DeviceTimeline::unionLength(Intervals{{0.0, 1.0}, {0.5, 2.0}, {1.5, 3.0}, {4.0, 5.0}}) ==
        doctest::Approx(4.0));
}

TEST_CASE("Without timing on the device, an epoch has no device time" *
          doctest::test_suite("monitoring")) {
  DeviceTimeline timeline;
  CHECK_FALSE(timeline.active());
  timeline.beginEpoch(100);
  const auto activity = timeline.endEpoch();
  CHECK(activity.span == doctest::Approx(0.0));
  CHECK(activity.busy == doctest::Approx(0.0));
  CHECK(activity.computing == doctest::Approx(0.0));
}

TEST_CASE("The setting of the timing on the device" * doctest::test_suite("monitoring")) {
  using Timing = DeviceTimeline::Timing;
  for (const auto* on : {"sample", "1", "on", "Yes", " TRUE "}) {
    CHECK(DeviceTimeline::timingOf(on) == Timing::Sample);
  }
  for (const auto* off : {"0", "off", "no", "False"}) {
    CHECK(DeviceTimeline::timingOf(off) == Timing::Off);
  }
  CHECK(DeviceTimeline::timingOf("all") == Timing::All);
  CHECK_FALSE(DeviceTimeline::timingOf("").has_value());
  CHECK_FALSE(DeviceTimeline::timingOf("2").has_value());
  CHECK_FALSE(DeviceTimeline::timingOf("some").has_value());
}

TEST_CASE("The windows in which the device times short loops" * doctest::test_suite("monitoring")) {
  constexpr auto Ticks = DeviceTimeline::WindowTicks;
  constexpr auto Most = DeviceTimeline::MaxWindowDistance;
  constexpr auto Least = DeviceTimeline::MinWindows;

  // all of a short epoch, and a part of a long one
  CHECK(DeviceTimeline::windowDistance(0) == 1);
  CHECK(DeviceTimeline::windowDistance(Least * Ticks) == 1);
  CHECK(DeviceTimeline::windowDistance(5 * Least * Ticks) == 5);
  CHECK(DeviceTimeline::windowDistance(1000 * Most * Ticks) == Most);
  for (long tick = 0; tick < 10 * Ticks; ++tick) {
    CHECK(DeviceTimeline::windowAt(tick, 1) ==
          std::optional<std::size_t>{static_cast<std::size_t>(tick / Ticks)});
  }

  for (const long distance : {2L, 5L, Most}) {
    CAPTURE(distance);
    // a window in each turn, as a whole
    constexpr long Turns = 300;
    std::vector<long> begins;
    for (long tick = 0; tick < Turns * distance * Ticks; ++tick) {
      const auto window = DeviceTimeline::windowAt(tick, distance);
      if (window.has_value()) {
        REQUIRE(window.value() == static_cast<std::size_t>(tick / (distance * Ticks)));
        if (begins.size() == window.value()) {
          begins.push_back(tick);
        }
        REQUIRE(begins.size() == window.value() + 1);
        REQUIRE(tick - begins.back() < Ticks);
      }
      CHECK(window.has_value() == (!begins.empty() && tick - begins.back() < Ticks));
    }
    CHECK(begins.size() == Turns);
    // in which the steps of larger clusters are at all their stages about equally often
    for (const long stages : {2L, 3L, 4L, 12L}) {
      CAPTURE(stages);
      std::vector<long> count(stages, 0);
      for (const auto begin : begins) {
        CHECK(begin % Ticks == 0);
        ++count[begin / Ticks % stages];
      }
      const auto [least, most] = std::ranges::minmax(count);
      CHECK(static_cast<double>(least) > 0.5 * Turns / static_cast<double>(stages));
      CHECK(static_cast<double>(most) < 1.5 * Turns / static_cast<double>(stages));
    }
  }
}

TEST_CASE("A sample takes the first and the last loops of an epoch" *
          doctest::test_suite("monitoring")) {
  DeviceTimeline timeline;
  timeline.beginEpoch(1000);
  CHECK(timeline.isFirstOrLast(0));
  CHECK_FALSE(timeline.isFirstOrLast(1));
  CHECK_FALSE(timeline.isFirstOrLast(999));
  CHECK(timeline.isFirstOrLast(1000));
}

TEST_CASE("The busy time of the device from a sample of its work" *
          doctest::test_suite("monitoring")) {
  using Interval = DeviceTimeline::Interval;
  std::array<int, 4> clusters{};

  SUBCASE("Work that always gets timed counts as it is") {
    CHECK(DeviceTimeline::busyTime({}) == doctest::Approx(0.0));
    const std::vector<Interval> intervals{{.from = 1.0, .to = 3.0, .source = clusters.data()},
                                          {.from = 2.0, .to = 4.0, .source = &clusters[1]},
                                          {.from = 6.0, .to = 7.0, .source = clusters.data()}};
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(4.0));
  }

  SUBCASE("What ran in a window next to the other work goes for all time with work") {
    // busy from 10 to 40; a half of the time in the window from 50 to 60, and on top of the other
    // work in the one from 20 to 30; and the last work until 90
    std::vector<Interval> intervals{{.from = 10.0, .to = 40.0, .source = clusters.data()},
                                    {.from = 89.0, .to = 90.0, .source = &clusters[1]}};
    for (int i = 0; i < 10; ++i) {
      intervals.push_back({.from = 20.0 + i, .to = 20.5 + i, .source = &clusters[1], .window = 2});
      intervals.push_back({.from = 50.0 + i, .to = 50.5 + i, .source = &clusters[1], .window = 5});
    }
    // (the window ends with the last work in it, at 59.5)
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(31.0 + 49.0 * 5.0 / 9.5));
  }

  SUBCASE("Only the time in which all clusters are in their window tells") {
    // the second cluster is 5 behind the first one; each of them runs half of the time
    std::vector<Interval> intervals{{.from = 999.0, .to = 1000.0, .source = &clusters[1]}};
    for (int i = 0; i < 20; ++i) {
      intervals.push_back({.from = 0.0 + i, .to = 0.5 + i, .source = clusters.data(), .window = 0});
      intervals.push_back({.from = 5.5 + i, .to = 6.0 + i, .source = &clusters[1], .window = 0});
    }
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(1000.0));
  }

  SUBCASE("The estimate comes close to the time of all work") {
    // clusters that take one short loop after another, with pauses in between, each with longer
    // steps than the one before, and one with long loops; none of them at the start of the epoch or
    // at its end
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 rng(7);
    std::uniform_real_distribution<double> uniform(0.5, 1.5);
    constexpr double Begin = 0.05;
    constexpr double End = 0.9;
    constexpr double Long = 3e-3;
    constexpr double LongPause = 9e-3;
    struct Cluster {
      double loop;
      double pause;
    };
    for (const auto& [loop, pause] : {Cluster{.loop = 20e-6, .pause = 10e-6},
                                      Cluster{.loop = 20e-6, .pause = 60e-6},
                                      Cluster{.loop = 5e-6, .pause = 40e-6}}) {
      const double tick = loop + pause;
      const auto distance = DeviceTimeline::windowDistance(static_cast<long>((End - Begin) / tick));
      std::vector<std::pair<double, double>> all;
      std::vector<Interval> sample;
      for (std::size_t cluster = 0; cluster < clusters.size(); ++cluster) {
        const bool isLong = cluster == 3;
        const auto rate = static_cast<double>(1 + cluster);
        std::vector<std::pair<double, double>> loops;
        double time = Begin;
        while (time < End) {
          loops.emplace_back(time, time + (isLong ? Long : loop * rate) * uniform(rng));
          time = loops.back().second + (isLong ? LongPause : pause * rate) * uniform(rng);
        }
        for (const auto& [from, to] : loops) {
          const auto window =
              isLong ? std::nullopt
                     : DeviceTimeline::windowAt(static_cast<long>((from - Begin) / tick), distance);
          const bool isFirstOrLast = from == loops.front().first || from == loops.back().first;
          if (isLong || isFirstOrLast || window.has_value()) {
            sample.push_back(
                {.from = from, .to = to, .source = &clusters[cluster], .window = window});
          }
        }
        all.insert(all.end(), loops.begin(), loops.end());
      }
      const auto busy = DeviceTimeline::unionLength(all);
      CAPTURE(loop);
      CAPTURE(pause);
      CHECK(sample.size() < all.size() / 10);
      CHECK(DeviceTimeline::busyTime(sample) == doctest::Approx(busy).epsilon(0.03));
    }
  }
}

} // namespace seissol::unit_test
