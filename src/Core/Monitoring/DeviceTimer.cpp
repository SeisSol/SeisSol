// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DeviceTimer.h"

#include "Core/Monitoring/DeviceTimeline.h"
#include "Core/Monitoring/LoopStatistics.h"
#include "Core/Parallel/Trace.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>

#ifdef ACL_DEVICE
#include "Core/Parallel/Runtime/Stream.h"

#include <Device/AbstractAPI.h>
#include <Device/device.h>
#include <mutex>
#endif

namespace seissol {

namespace {
#ifdef ACL_DEVICE
device::AbstractAPI& api() { return device::DeviceInstance::instance().api(); }
#endif
} // namespace

void SampledLoops::Timed::add(double loop) {
  ++count;
  time += loop;
}

void SampledLoops::addTimed(double time, bool inWindow) {
  all_.add(time);
  if (inWindow) {
    inWindows_.add(time);
  }
  if (all_.count == FirstLoops) {
    short_ = all_.mean() < DeviceTimeline::LongLoop;
  }
}

void SampledLoops::addSkipped(unsigned numIterations, unsigned subRegion) {
  ++skipped_;
  numIterations_ = numIterations;
  subRegion_ = subRegion;
}

void SampledLoops::finish(LoopStatistics& statistics, unsigned region) {
  // (the first loops of a run take longer than the others, and the first and the last ones of an
  // epoch have the device more to themselves)
  const auto& timed = inWindows_.count > 0 ? inWindows_ : all_;
  if (timed.count == 0) {
    return;
  }
  if (skipped_ > 0) {
    statistics.addUntimed(region, numIterations_, subRegion_, skipped_, timed.mean());
  }
  all_ = {};
  inWindows_ = {};
  skipped_ = 0;
}

DeviceTimer::~DeviceTimer() { release(); }

bool DeviceTimer::canTimeEvents() {
#ifdef ACL_DEVICE
  return api().isCapableOfEventTiming();
#else
  return false;
#endif
}

bool DeviceTimer::available() const { return timeline_ != nullptr && timeline_->available(); }

void DeviceTimer::release() {
#ifdef ACL_DEVICE
  collectAll();
  const std::scoped_lock lock(mutex_);
  for (const auto& [start, end] : free_) {
    api().destroyEvent(start);
    api().destroyEvent(end);
  }
  free_.clear();
#endif
}

DeviceTimer::Interval DeviceTimer::begin([[maybe_unused]] void* stream) {
  Interval interval;
  if (!available()) {
    interval.hostBegin = LoopStatistics::begin();
    return interval;
  }
#ifdef ACL_DEVICE
  if (!timeline_->enabled()) {
    interval.timed = false;
    return interval;
  }
  if (parallel::runtime::recordingOuterGraph()) {
    // the events would become part of the recording, and get recorded anew with each replay
    interval.timed = false;
    return interval;
  }
  {
    const std::scoped_lock lock(mutex_);
    if (!free_.empty()) {
      interval.events = free_.back();
      free_.pop_back();
    }
  }
  if (interval.events.first == nullptr) {
    interval.events = {api().createEvent(true), api().createEvent(true)};
  }
  api().recordEventOnStream(interval.events.first, stream);
#endif
  return interval;
}

SampledLoops& DeviceTimer::loopsOf(unsigned region) {
  if (loops_.size() <= region) {
    loops_.resize(region + 1);
  }
  return loops_[region];
}

DeviceTimer::Interval DeviceTimer::beginLoop(void* stream,
                                             [[maybe_unused]] unsigned region,
                                             [[maybe_unused]] long tick) {
#ifdef ACL_DEVICE
  if (available() && timeline_->sampling() && stepTicks_ < DeviceTimeline::WindowTicks &&
      !parallel::runtime::recordingOuterGraph()) {
    const auto areShort = [&] {
      const std::scoped_lock lock(mutex_);
      return loopsOf(region).areShort();
    }();
    if (areShort) {
      const auto window = timeline_->window(tick);
      if (!window.has_value() && !timeline_->isFirstOrLast(tick)) {
        Interval interval;
        interval.timed = false;
        interval.skipped = true;
        return interval;
      }
      auto interval = begin(stream);
      interval.window = window;
      return interval;
    }
  }
#endif
  return begin(stream);
}

void DeviceTimer::end(const Interval& interval,
                      void* stream,
                      unsigned region,
                      unsigned numIterations,
                      unsigned subRegion) {
  if (interval.skipped) {
    const std::scoped_lock lock(mutex_);
    loopsOf(region).addSkipped(numIterations, subRegion);
    return;
  }
  if (!interval.timed) {
    return;
  }
  if (!available()) {
    statistics_->end(region, numIterations, subRegion, interval.hostBegin);
    return;
  }
  push(interval,
       stream,
       {.events = interval.events,
        .stream = stream,
        .region = region,
        .numIterations = numIterations,
        .subRegion = subRegion,
        .total = nullptr,
        .window = interval.window});
}

void DeviceTimer::end(const Interval& interval, void* stream, double* total) {
  if (!available()) {
    // the time of the host would be that of the launches
    return;
  }
  if (!interval.timed) {
    return;
  }
  push(interval,
       stream,
       {.events = interval.events,
        .stream = stream,
        .region = 0,
        .numIterations = 0,
        .subRegion = 0,
        .total = total,
        .window = interval.window});
}

void DeviceTimer::push([[maybe_unused]] const Interval& interval,
                       [[maybe_unused]] void* stream,
                       [[maybe_unused]] Pending pending) {
#ifdef ACL_DEVICE
  api().recordEventOnStream(interval.events.second, stream);
  const std::scoped_lock lock(mutex_);
  pending_.push_back(pending);
#endif
}

void DeviceTimer::collect() {
#ifdef ACL_DEVICE
  if (parallel::runtime::recordingOuterGraph()) {
    // querying an event is not allowed while the streams get captured
    return;
  }
  const std::scoped_lock lock(mutex_);
  while (!pending_.empty() && api().isEventCompleted(pending_.front().events.second)) {
    add(pending_.front());
    pending_.pop_front();
  }
#endif
}

void DeviceTimer::collectAll() {
#ifdef ACL_DEVICE
  const std::scoped_lock lock(mutex_);
  while (!pending_.empty()) {
    api().syncEventWithHost(pending_.front().events.second);
    add(pending_.front());
    pending_.pop_front();
  }
  for (unsigned region = 0; region < loops_.size(); ++region) {
    loops_[region].finish(*statistics_, region);
  }
#endif
}

// (with the mutex held)
void DeviceTimer::add([[maybe_unused]] const Pending& pending) {
#ifdef ACL_DEVICE
  const auto& [start, end] = pending.events;
  const auto time = api().timespanEvents(start, end);
  if (pending.total != nullptr) {
    *pending.total += time;
  } else {
    statistics_->addTime(pending.region, pending.numIterations, pending.subRegion, time);
    loopsOf(pending.region).addTimed(time, pending.window.has_value());
  }
  const bool traced = monitoring::Trace::recording();
  timeline_->add(kind_,
                 {.start = start, .end = end, .source = this, .window = pending.window},
                 traced ? traceName(pending) : 0,
                 traced ? traceTrack(pending) : 0);
  free_.push_back(pending.events);
#endif
}

std::uint32_t DeviceTimer::traceName(const Pending& pending) {
  constexpr auto Unnamed = std::numeric_limits<std::uint32_t>::max();
  const bool loop = pending.total == nullptr && statistics_ != nullptr;
  // the regions of the loops, and then the other work
  const std::size_t index = loop ? pending.region : 0;
  auto& names = loop ? traceRegions_ : traceOther_;
  if (names.size() <= index) {
    names.resize(index + 1, Unnamed);
  }
  if (names[index] == Unnamed) {
    names[index] =
        monitoring::Trace::name(loop ? statistics_->regionName(pending.region) : traceWork_);
  }
  return names[index];
}

std::uint32_t DeviceTimer::traceTrack(const Pending& pending) {
  for (const auto& [stream, track] : traceStreams_) {
    if (stream == pending.stream) {
      return track;
    }
  }
  // each stream runs its work in order, so its spans follow each other
  const auto track = monitoring::Trace::track(
      pending.stream, "device: " + (traceTrack_ ? traceTrack_() : std::string("stream")));
  traceStreams_.emplace_back(pending.stream, track);
  return track;
}

} // namespace seissol
