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
#include <cmath>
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

  // the last ones are in no window, in an epoch whose end is in one
  constexpr auto Ticks = DeviceTimeline::WindowTicks;
  long ticks = 1000;
  const auto isInWindow = [&] {
    return DeviceTimeline::windowAt(ticks, DeviceTimeline::windowDistance(ticks)).has_value();
  };
  while (!isInWindow() || ticks % Ticks == 0) {
    ++ticks;
  }
  timeline.beginEpoch(ticks);
  CHECK(timeline.window(ticks - 1).has_value());
  CHECK_FALSE(timeline.window(ticks).has_value());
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
    // (a window that nothing tells the end of, as the last one of an epoch, ends with its last
    // work)
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(31.0 + 49.0 * 5.0 / 9.5));
    intervals.push_back({.from = 30.0, .to = 30.0, .source = &clusters[1], .window = 2});
    intervals.push_back({.from = 60.0, .to = 60.0, .source = &clusters[1], .window = 5});
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(31.0 + 49.0 / 2.0));
  }

  SUBCASE("The pause after the last step in a window counts as well") {
    // one of two steps
    const std::vector<Interval> intervals{
        {.from = 0.0, .to = 2.0, .source = clusters.data(), .window = 0},
        {.from = 8.0, .to = 10.0, .source = clusters.data(), .window = 0},
        {.from = 16.0, .to = 16.0, .source = clusters.data(), .window = 0},
        {.from = 158.0, .to = 160.0, .source = clusters.data()}};
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(2.0 + 158.0 / 4.0));
  }

  SUBCASE("A cluster that is late counts as if its work came at the beginning of the window") {
    // the second cluster is 5 behind the first one; each of them runs a quarter of the time, and
    // never both
    std::vector<Interval> intervals{{.from = 998.0, .to = 1000.0, .source = &clusters[1]}};
    for (int i = 0; i < 20; ++i) {
      intervals.push_back(
          {.from = 0.0 + i, .to = 0.25 + i, .source = clusters.data(), .window = 0});
      intervals.push_back({.from = 5.5 + i, .to = 5.75 + i, .source = &clusters[1], .window = 0});
    }
    intervals.push_back({.from = 20.0, .to = 20.0, .source = clusters.data(), .window = 0});
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(2.0 + 998.0 / 2.0));
  }

  SUBCASE("Work longer than a window") {
    const std::vector<Interval> intervals{
        {.from = 0.0, .to = 1.0, .source = clusters.data(), .window = 0},
        {.from = 2.0, .to = 2.0, .source = clusters.data(), .window = 0},
        {.from = 0.5, .to = 9.0, .source = &clusters[1], .window = 0},
        {.from = 99.0, .to = 100.0, .source = clusters.data()}};
    CHECK(DeviceTimeline::busyTime(intervals) == doctest::Approx(100.0));
  }
}

/// The loops of a process on its device in an epoch: all of them, and what a sample takes.
struct SimulatedEpoch {
  std::vector<std::pair<double, double>> all;
  std::vector<DeviceTimeline::Interval> sample;
  double span{0};
};

/// The steps of the clusters take `rates` ticks each, with one loop at their start and one at their
/// end. They keep the device busy for about `load` of the time: in turns, or next to each other,
/// each later than the one before.
inline SimulatedEpoch
    simulateEpoch(const std::vector<long>& rates, double load, bool concurrent, std::mt19937& rng) {
  constexpr double Loop = 30e-6;
  constexpr long Ticks = 9000;
  const auto distance = DeviceTimeline::windowDistance(Ticks);
  std::uniform_real_distribution<double> uniform(0.8, 1.2);
  double perTick = 0;
  for (const auto rate : rates) {
    perTick += 2 * Loop / static_cast<double>(rate);
  }
  const double tickTime = perTick / load;

  SimulatedEpoch epoch;
  epoch.span = static_cast<double>(Ticks) * tickTime;
  std::vector<std::optional<std::size_t>> windows(rates.size());
  // until when the device is busy
  std::vector<double> queues(concurrent ? rates.size() : 1, 0.0);
  const auto run = [&](std::size_t cluster, long tick) {
    auto& time = queues[concurrent ? cluster : 0];
    const auto late = concurrent ? 0.7 * static_cast<double>(cluster) : 0.0;
    time = std::max(time, (static_cast<double>(tick) + late) * tickTime);
    const auto* source = &rates[cluster];
    const bool isLongStep = rates[cluster] >= DeviceTimeline::WindowTicks;
    const auto window =
        isLongStep || tick == Ticks ? std::nullopt : DeviceTimeline::windowAt(tick, distance);
    if (windows[cluster].has_value() && window != windows[cluster]) {
      epoch.sample.push_back(
          {.from = time, .to = time, .source = source, .window = windows[cluster]});
    }
    windows[cluster] = window;
    const double end = time + Loop * uniform(rng);
    epoch.all.emplace_back(time, end);
    if (isLongStep || window.has_value() || tick == 0 || tick == Ticks) {
      epoch.sample.push_back({.from = time, .to = end, .source = source, .window = window});
    }
    time = end;
  };
  for (long tick = 0; tick <= Ticks; ++tick) {
    for (std::size_t cluster = 0; cluster < rates.size(); ++cluster) {
      // (the last step ends with the epoch)
      if (tick > 0 && (tick % rates[cluster] == 0 || tick == Ticks)) {
        run(cluster, tick);
      }
    }
    for (std::size_t cluster = 0; cluster < rates.size(); ++cluster) {
      if (tick < Ticks && tick % rates[cluster] == 0) {
        run(cluster, tick);
      }
    }
  }
  return epoch;
}

TEST_CASE("The estimate of the busy time of the device comes close to that of all work" *
          doctest::test_suite("monitoring")) {
  const std::vector<std::vector<long>> processes{
      {1, 2, 4, 8}, {1, 2, 4, 8, 16, 32}, {4, 8}, {8}, {8, 16, 32}, {1, 3, 9}};
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 rng(7);
  for (const auto& rates : processes) {
    for (const double load : {0.3, 0.6, 0.9}) {
      for (const bool concurrent : {false, true}) {
        CAPTURE(rates);
        CAPTURE(load);
        CAPTURE(concurrent);
        const auto epoch = simulateEpoch(rates, load, concurrent, rng);
        CHECK(epoch.sample.size() < epoch.all.size());
        const auto busy = DeviceTimeline::unionLength(epoch.all);
        CHECK(std::abs(DeviceTimeline::busyTime(epoch.sample) - busy) < 0.02 * epoch.span);
      }
    }
  }
}

} // namespace seissol::unit_test
