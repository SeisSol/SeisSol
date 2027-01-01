// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MONITORING_DEVICETIMER_H_
#define SEISSOL_SRC_CORE_MONITORING_DEVICETIMER_H_

#include "Core/Monitoring/DeviceTimeline.h"
#include "Core/Monitoring/LoopStatistics.h"

#include <cstddef>
#include <cstdint>
#include <deque>
#include <functional>
#include <mutex>
#include <optional>
#include <string>
#include <time.h>
#include <utility>
#include <vector>

namespace seissol {

/**
 * The loops of a region in an epoch, which all take about the same, and of which only a part gets
 * timed if they are short (see DeviceTimeline::Timing).
 */
class SampledLoops {
  public:
  /// how many timed loops tell whether the loops are short: the last ones, each time that this many
  /// more got timed. The first loops of a run may take long, as they build the graphs of the
  /// device; until then, the loops count as long.
  static constexpr std::size_t DecidingLoops = 16;

  /// adds a loop that got timed; in a window, it stands for those outside of the windows
  void addTimed(double time, bool inWindow);

  /// adds a loop that did not get timed
  void addSkipped(unsigned numIterations, unsigned subRegion);

  /// whether the loops take less than DeviceTimeline::LongLoop on average, as far as known
  [[nodiscard]] bool areShort() const { return short_; }

  /// Ends the epoch: the loops that did not get timed count for the loop statistics with the mean
  /// time of those in the windows, or else of all others; or in the next epoch, if there were none.
  void finish(LoopStatistics& statistics, unsigned region);

  private:
  struct Timed {
    std::size_t count{0};
    double time{0};

    void add(double loop);
    [[nodiscard]] double mean() const { return time / static_cast<double>(count); }
  };

  bool short_{false};
  // since the last decision
  Timed latest_;
  // in the epoch
  Timed all_;
  Timed inWindows_;
  std::size_t skipped_{0};
  unsigned numIterations_{0};
  unsigned subRegion_{0};
};

/**
 * Times the work enqueued on a device stream: the loops of a cluster for the loop statistics, or
 * e.g. the replays of super-timesteps for a total. A pair of timing events goes around each piece
 * of work on the stream, and its time counts once the device is past it, also in the timeline of
 * the epoch (see DeviceTimeline). Taking the time never waits for the device; collect() adds the
 * work that is done.
 *
 * The time of the host, which only enqueues the work, would be the time of the launches. The SYCL
 * backend times its events only when the device library is built for profiling, or on devices with
 * profiling tags; elsewhere, the loops keep the time of the host. Nothing gets timed within a
 * recording of super-timesteps; the work replayed from it counts as the replay.
 *
 * The work may be timed on one thread while another collects the times (e.g. the halo exchange,
 * launched by the communication thread, collected by the main thread).
 */
class DeviceTimer {
  public:
  /// (`stepTicks`: how many steps of the smallest time cluster the step takes that the loops belong
  /// to, if they do)
  DeviceTimer(LoopStatistics* statistics,
              DeviceTimeline* timeline,
              DeviceTimeline::Kind kind,
              long stepTicks = 0)
      : statistics_(statistics), timeline_(timeline), kind_(kind), stepTicks_(stepTicks) {}
  ~DeviceTimer();

  DeviceTimer(const DeviceTimer&) = delete;
  DeviceTimer(DeviceTimer&&) = delete;
  DeviceTimer& operator=(const DeviceTimer&) = delete;
  DeviceTimer& operator=(DeviceTimer&&) = delete;

  /// whether the device library can time events; needs the device to be set up
  static bool canTimeEvents();

  /**
   * A piece of work being timed: by a pair of events, by the time of the host, or not at all
   * (within a recording of super-timesteps).
   */
  struct Interval {
    std::pair<void*, void*> events{nullptr, nullptr};
    timespec hostBegin{};
    bool timed{true};
    /// whether it is a short loop outside of the windows of a sample
    bool skipped{false};
    /// the window of a short loop in a sample
    std::optional<std::size_t> window{std::nullopt};
  };

  /**
   * Starts timing work that gets enqueued on `stream` from now on.
   */
  [[nodiscard]] Interval begin(void* stream);

  /**
   * Starts timing a loop of a region, that gets enqueued on `stream` from now on. In a sample, the
   * device only times a part of the short loops in short steps: those in the windows of the epoch,
   * and the first and the last ones (see DeviceTimeline::Timing). The first loop after a window
   * tells how long that took. `tick` is where the loop belongs in the epoch, in steps of the
   * smallest time cluster: a prediction at the start of its step, a correction at the end.
   */
  [[nodiscard]] Interval beginLoop(void* stream, unsigned region, long tick);

  /**
   * Ends timing a loop, enqueued on `stream` up to now; its time counts for the loop statistics
   * once the device is past it.
   */
  void end(const Interval& interval,
           void* stream,
           unsigned region,
           unsigned numIterations,
           unsigned subRegion);

  /**
   * Ends timing work, enqueued on `stream` up to now; its time gets added to `total` once the
   * device is past it.
   */
  void end(const Interval& interval, void* stream, double* total);

  /**
   * Adds the times of the work the device is past, in the order it was enqueued; without waiting,
   * and not while a recording of super-timesteps captures the streams.
   */
  void collect();

  /**
   * Waits until the device is past all work, and adds its times; e.g. at the end of an epoch.
   */
  void collectAll();

  /**
   * Adds the times of all work, and gives the events back; before the device goes away.
   */
  void release();

  /**
   * Names the work in a trace (see monitoring::Trace): `track` names the tracks of the streams,
   * once the trace records; the loops are spans named after their regions, the other work after
   * `name`.
   */
  void setTrace(std::function<std::string()> track, std::string name = "work") {
    traceTrack_ = std::move(track);
    traceWork_ = std::move(name);
  }

  private:
  /// Work between two events on a stream whose time has not been added yet, and what it counts for:
  /// a loop of the statistics, or a total.
  struct Pending {
    std::pair<void*, void*> events;
    void* stream{nullptr};
    unsigned region{0};
    unsigned numIterations{0};
    unsigned subRegion{0};
    // where the time goes instead of the loop statistics
    double* total{nullptr};
    std::optional<std::size_t> window{std::nullopt};
    // no work at all, but where the work goes on after the window: only the second event
    bool isEndOfWindow{false};
  };

  /// whether the device times the work (see DeviceTimeline::available()); without a timeline, the
  /// loops keep the time of the host
  [[nodiscard]] bool available() const;

  /// a pair of events that are free, or new ones
  [[nodiscard]] std::pair<void*, void*> takeEvents();

  /// records the end of the work, which counts as `pending` then
  void push(const Interval& interval, void* stream, Pending pending);

  /// records that the work goes on after a window
  void endWindow(void* stream, std::size_t window);

  /// adds the time of the oldest work
  void add(const Pending& pending);

  /// (with the mutex held)
  [[nodiscard]] SampledLoops& loopsOf(unsigned region);

  /// the name of the work in a trace, and the track of its stream
  [[nodiscard]] std::uint32_t traceName(const Pending& pending);
  [[nodiscard]] std::uint32_t traceTrack(const Pending& pending);

  LoopStatistics* statistics_;
  // the work pending and the events free, for whoever times or collects
  std::mutex mutex_;
  // (only with a device)
  [[maybe_unused]] DeviceTimeline* timeline_;
  [[maybe_unused]] DeviceTimeline::Kind kind_;
  [[maybe_unused]] long stepTicks_;
  std::deque<Pending> pending_;
  std::vector<std::pair<void*, void*>> free_;
  // by region
  std::vector<SampledLoops> loops_;
  // the window of the last short loop, if it was in one
  std::optional<std::size_t> window_;

  // (only with a device)
  [[maybe_unused]] std::function<std::string()> traceTrack_;
  [[maybe_unused]] std::string traceWork_{"work"};
  // the names of the regions and of the other work in a trace, and the tracks of the streams, once
  // known
  [[maybe_unused]] std::vector<std::uint32_t> traceRegions_;
  [[maybe_unused]] std::vector<std::uint32_t> traceOther_;
  [[maybe_unused]] std::vector<std::pair<void*, std::uint32_t>> traceStreams_;
};

} // namespace seissol

#endif // SEISSOL_SRC_CORE_MONITORING_DEVICETIMER_H_
