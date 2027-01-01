// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DeviceTimeline.h"

#include "Core/Parallel/Trace.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <utils/stringutils.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Parallel/Runtime/Stream.h"

#include <Device/AbstractAPI.h>
#include <Device/device.h>
#include <array>
#include <chrono>
#include <memory>
#include <utils/logger.h>
#endif

namespace seissol {

namespace {
#ifdef ACL_DEVICE
device::AbstractAPI& api() { return device::DeviceInstance::instance().api(); }
#endif

using Ranges = std::vector<std::pair<double, double>>;

/**
 * The part of a window in which all work of its sources is known. Each source is some time behind
 * the host, which decides what gets timed: its window lasts from its first work in it to the end
 * of its last one. The few pieces of work of a source that is slower than the others do not tell
 * where its window begins and ends, and the work that it lacks does not matter much either.
 */
std::pair<double, double> commonRange(const std::vector<DeviceTimeline::Interval>& intervals) {
  struct Source {
    double from{std::numeric_limits<double>::max()};
    double to{std::numeric_limits<double>::lowest()};
    std::size_t count{0};
  };
  std::map<const void*, Source> sources;
  Source all;
  for (const auto& interval : intervals) {
    for (auto* source : {&sources[interval.source], &all}) {
      source->from = std::min(source->from, interval.from);
      source->to = std::max(source->to, interval.to);
      ++source->count;
    }
  }
  constexpr std::size_t FewPieces = 4;
  auto common = std::pair{all.from, all.to};
  for (const auto& [_, source] : sources) {
    if (source.count >= FewPieces) {
      common.first = std::max(common.first, source.from);
      common.second = std::min(common.second, source.to);
    }
  }
  return common.first < common.second ? common : std::pair{all.from, all.to};
}
} // namespace

DeviceTimeline::~DeviceTimeline() { release(); }

std::optional<DeviceTimeline::Timing> DeviceTimeline::timingOf(const std::string& setting) {
  auto value = setting;
  utils::StringUtils::toLower(value);
  utils::StringUtils::trim(value);
  const auto isOneOf = [&](std::initializer_list<std::string_view> names) {
    return std::ranges::find(names, value) != names.end();
  };
  if (isOneOf({"sample", "1", "on", "yes", "true"})) {
    return Timing::Sample;
  }
  if (isOneOf({"0", "off", "no", "false"})) {
    return Timing::Off;
  }
  if (value == "all") {
    return Timing::All;
  }
  return {};
}

long DeviceTimeline::windowDistance(long ticks) {
  return std::clamp(ticks / (MinWindows * WindowTicks), 1L, MaxWindowDistance);
}

std::optional<std::size_t> DeviceTimeline::windowAt(long tick, long distance) {
  const long window = tick / WindowTicks;
  const long turn = window / distance;
  // the multiples of the golden ratio spread evenly, whatever the periods of the clusters are
  const double position = static_cast<double>(turn + 1) * std::numbers::phi;
  const auto taken =
      static_cast<long>((position - std::floor(position)) * static_cast<double>(distance));
  if (window % distance != taken) {
    return {};
  }
  return static_cast<std::size_t>(turn);
}

void DeviceTimeline::setUp(bool available, Timing timing) {
  available_ = available;
  timing_ = timing;
}

bool DeviceTimeline::sampling() const {
  return timing_ == Timing::Sample && windowDistance_ > 1 && !monitoring::Trace::recording();
}

void DeviceTimeline::startKernelTrace([[maybe_unused]] bool requested) {
#ifdef ACL_DEVICE
  if (!requested || !monitoring::Trace::recording()) {
    return;
  }
  // (from one thread of the device library: the tracks need no lock)
  const auto tracks = std::make_shared<std::map<int, std::uint32_t>>();
  const bool tracing = api().traceDevice([tracks](std::string_view name,
                                                  int queue,
                                                  std::chrono::steady_clock::time_point begin,
                                                  std::chrono::steady_clock::time_point end) {
    auto track = tracks->find(queue);
    if (track == tracks->end()) {
      // a key for each queue number that nothing else takes
      static std::array<char, 256> keys{};
      track = tracks
                  ->emplace(queue,
                            monitoring::Trace::track(&keys[static_cast<std::uint8_t>(queue)],
                                                     "device queue " + std::to_string(queue)))
                  .first;
    }
    monitoring::Trace::span(monitoring::Trace::name(name),
                            track->second,
                            monitoring::Trace::time(begin),
                            monitoring::Trace::time(end));
  });
  kernelTrace_ = tracing;
  if (tracing) {
    logInfo() << "The trace takes each kernel and wait of the device.";
  } else {
    logWarning() << "The device cannot trace its kernels (SEISSOL_TRACE_KERNELS needs HIP with "
                    "HSA queues).";
  }
#endif
}

void DeviceTimeline::stopKernelTrace() {
#ifdef ACL_DEVICE
  if (kernelTrace_) {
    api().traceDevice({});
    kernelTrace_ = false;
  }
#endif
}

void DeviceTimeline::beginEpoch(long ticks) {
  for (auto& intervals : intervals_) {
    intervals.clear();
  }
  ticks_ = ticks;
  windowDistance_ = windowDistance(ticks);
  if (!active()) {
    return;
  }
#ifdef ACL_DEVICE
  if (stream_ == nullptr) {
    // a stream of its own, idle whenever an event gets recorded on it: the event completes right
    // away; with HSA queues, on one of them as the events that it gets compared with (the device
    // times events of only one kind against each other)
    stream_ = parallel::runtime::hsaQueues().count > 0
                  ? api().createStreamOnHardwareQueue(parallel::runtime::TimelineHsaQueue)
                  : api().createStream();
    reference_ = api().createEvent(true);
    end_ = api().createEvent(true);
  }
  api().recordEventOnStream(reference_, stream_);
  if (monitoring::Trace::recording()) {
    // the event completes right away, so the host sees it at about the time the device has taken
    api().syncEventWithHost(reference_);
    traceBegin_ = monitoring::Trace::now();
  }
  inEpoch_ = true;
#endif
}

double DeviceTimeline::sinceBegin([[maybe_unused]] void* event) const {
#ifdef ACL_DEVICE
  return api().timespanEvents(reference_, event);
#else
  return 0;
#endif
}

void DeviceTimeline::add(Kind kind,
                         const Work& work,
                         std::uint32_t traceName,
                         std::uint32_t traceTrack) {
  if (!inEpoch_) {
    return;
  }
  const auto from = sinceBegin(work.start);
  const auto to = sinceBegin(work.end);
  intervals_[static_cast<std::size_t>(kind)].push_back(
      {.from = from, .to = to, .source = work.source, .window = work.window});
  if (monitoring::Trace::recording()) {
    monitoring::Trace::span(
        traceName, traceTrack, traceBegin_ + from * 1e6, traceBegin_ + to * 1e6);
  }
}

DeviceTimeline::Activity DeviceTimeline::endEpoch() {
  Activity activity;
  if (!inEpoch_) {
    return activity;
  }
  inEpoch_ = false;
#ifdef ACL_DEVICE
  api().recordEventOnStream(end_, stream_);
  api().syncEventWithHost(end_);
  activity.span = api().timespanEvents(reference_, end_);
#endif
  std::vector<Interval> all;
  for (std::size_t kind = 0; kind < KindCount; ++kind) {
    activity.busyBy[kind] = busyTime(intervals_[kind]);
    all.insert(all.end(), intervals_[kind].begin(), intervals_[kind].end());
  }
  activity.busy = busyTime(all);
  // an exchange may wait for another process on the device, which keeps the device busy without
  // computing
  const auto& exchanges = intervals_[static_cast<std::size_t>(Kind::Exchanges)];
  std::vector<Interval> computing;
  computing.reserve(all.size() - exchanges.size());
  for (const auto kind : {Kind::Loops, Kind::SuperSteps}) {
    const auto& intervals = intervals_[static_cast<std::size_t>(kind)];
    computing.insert(computing.end(), intervals.begin(), intervals.end());
  }
  activity.computing = busyTime(computing);
  return activity;
}

void DeviceTimeline::release() {
#ifdef ACL_DEVICE
  if (stream_ != nullptr) {
    api().destroyEvent(reference_);
    api().destroyEvent(end_);
    api().destroyGenericStream(stream_);
    stream_ = nullptr;
    reference_ = nullptr;
    end_ = nullptr;
  }
#endif
  inEpoch_ = false;
}

double DeviceTimeline::unionLength(std::vector<std::pair<double, double>> intervals) {
  std::ranges::sort(intervals);
  double length = 0;
  double coveredUntil = 0;
  bool first = true;
  for (const auto& [from, to] : intervals) {
    if (first || from > coveredUntil) {
      length += to - from;
      coveredUntil = to;
      first = false;
    } else if (to > coveredUntil) {
      length += to - coveredUntil;
      coveredUntil = to;
    }
  }
  return length;
}

double DeviceTimeline::busyTime(const std::vector<Interval>& intervals) {
  Ranges known;
  std::map<std::size_t, std::vector<Interval>> windows;
  double first = std::numeric_limits<double>::max();
  double last = std::numeric_limits<double>::lowest();
  for (const auto& interval : intervals) {
    first = std::min(first, interval.from);
    last = std::max(last, interval.to);
    if (interval.window.has_value()) {
      windows[interval.window.value()].push_back(interval);
    } else {
      known.emplace_back(interval.from, interval.to);
    }
  }
  const auto knownTime = unionLength(known);
  if (windows.empty()) {
    return knownTime;
  }

  // in the windows: the time without any of the work that always gets timed, and how much of it
  // the other work took
  double left = 0;
  double taken = 0;
  std::ranges::sort(known);
  for (const auto& [_, sampled] : windows) {
    const auto [begin, end] = commonRange(sampled);
    Ranges inside;
    const auto add = [&, begin = begin, end = end](double from, double to) {
      if (from < end && to > begin) {
        inside.emplace_back(std::max(from, begin), std::min(to, end));
      }
    };
    for (const auto& [from, to] : known) {
      if (from >= end) {
        break;
      }
      add(from, to);
    }
    const auto knownInside = unionLength(inside);
    for (const auto& interval : sampled) {
      add(interval.from, interval.to);
    }
    left += end - begin - knownInside;
    taken += unionLength(inside) - knownInside;
  }
  const double share = left > 0 ? taken / left : 0;
  return knownTime + share * (last - first - knownTime);
}

} // namespace seissol
