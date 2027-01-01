// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MONITORING_DEVICETIMELINE_H_
#define SEISSOL_SRC_CORE_MONITORING_DEVICETIMELINE_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace seissol {

/**
 * What the device did in an epoch, from the timing events around the work enqueued on it (see
 * DeviceTimer): the intervals in which it worked, by kind, as times relative to an event at the
 * start of the epoch. Their union tells how long the device was busy in the epoch, and with that,
 * how long it waited: e.g. for the host to enqueue the work, for other processes, or at the
 * synchronization point.
 *
 * The intervals of a kind may overlap (e.g. the loops of clusters that run concurrently); the
 * union counts each moment once.
 *
 * The two events around a loop take the device a few microseconds, as long as some of the loops of
 * small clusters themselves. So by default, the short loops of the clusters with small time steps
 * get timed only in windows of the simulated time of the epoch, the same ones for all clusters, and
 * the timeline estimates from these how long they kept the device busy (see busyTime()).
 */
class DeviceTimeline {
  public:
  /// The kinds of work that the time of the device gets split by (see Activity::busyBy).
  enum class Kind : std::uint8_t {
    /// the loops of the clusters
    Loops,
    /// the replays of recorded super-timesteps
    SuperSteps,
    /// the exchanges of the halo on device streams
    Exchanges
  };
  static constexpr std::size_t KindCount = 3;

  /// The loops on the device that get timed (SEISSOL_DEVICE_LOOP_STATISTICS).
  enum class Timing : std::uint8_t {
    /// none, nor any other work
    Off,
    /// the long ones and the rare ones, and the others in windows of the epoch
    Sample,
    /// all
    All
  };

  /// The timing that a setting asks for: "sample", "all", or a switch as of any other setting,
  /// where "on" takes a sample; nothing if it is none of them.
  [[nodiscard]] static std::optional<Timing> timingOf(const std::string& setting);

  /// What the loops of a cluster have to take on average, in seconds, for the device to time all of
  /// them in a sample.
  static constexpr double LongLoop = 500e-6;

  /// How many steps of the smallest time cluster (ticks) a window takes, in which a sample times
  /// the short loops. The clusters whose steps are as long have so few of them that they all get
  /// timed.
  static constexpr long WindowTicks = 16;

  /// A sample takes one window of as many, or of fewer in an epoch of less than MinWindows of
  /// these.
  static constexpr long MaxWindowDistance = 16;
  static constexpr long MinWindows = 2;

  /// Of how many windows a sample takes one in an epoch of `ticks` steps of the smallest cluster.
  [[nodiscard]] static long windowDistance(long ticks);

  /**
   * The window that a tick since the start of the epoch lies in, if a sample that takes one window
   * of `distance` takes it. Each time, it takes another one of these, so that it meets the steps
   * of the larger clusters at all their stages.
   */
  [[nodiscard]] static std::optional<std::size_t> windowAt(long tick, long distance);

  /**
   * The device time of an epoch.
   */
  struct Activity {
    /// from the start of the epoch until the device was done with all its work
    double span{0};
    /// the time in which the device worked on anything
    double busy{0};
    /// the time in which it computed: ran loops or replays of super-timesteps
    double computing{0};
    /// the time in which the device worked on each kind
    std::array<double, KindCount> busyBy{};

    [[nodiscard]] double busyWith(Kind kind) const {
      return busyBy[static_cast<std::size_t>(kind)];
    }

    /// adds the times of another epoch
    Activity& operator+=(const Activity& other) {
      span += other.span;
      busy += other.busy;
      computing += other.computing;
      for (std::size_t kind = 0; kind < KindCount; ++kind) {
        busyBy[kind] += other.busyBy[kind];
      }
      return *this;
    }
  };

  /// Work on the device between two events of the epoch, which have completed; or with the same
  /// event for both, where a source goes on after a window.
  struct Work {
    void* start{nullptr};
    void* end{nullptr};
    /// whose work it is (e.g. the timer of a cluster)
    const void* source{nullptr};
    /// the window that it got timed in, if its source has left out other work
    std::optional<std::size_t> window{std::nullopt};
  };

  /// The time that some work ran, relative to the start of the epoch.
  struct Interval {
    double from{0};
    double to{0};
    /// see Work
    const void* source{nullptr};
    std::optional<std::size_t> window{std::nullopt};
  };

  DeviceTimeline() = default;
  ~DeviceTimeline();

  DeviceTimeline(const DeviceTimeline&) = delete;
  DeviceTimeline(DeviceTimeline&&) = delete;
  DeviceTimeline& operator=(const DeviceTimeline&) = delete;
  DeviceTimeline& operator=(DeviceTimeline&&) = delete;

  /**
   * Sets up whether the device times the work (see DeviceTimer::canTimeEvents()), and which of it
   * it should (SEISSOL_DEVICE_LOOP_STATISTICS); before any work gets timed. It times nothing until
   * then.
   */
  void setUp(bool available, Timing timing);

  /// whether the device times the work; otherwise, the loops keep the time of the host
  [[nodiscard]] bool available() const { return available_; }

  /// whether the work on a device that times it gets timed; otherwise, it does not count at all.
  /// Each timed piece of work costs two records of events.
  [[nodiscard]] bool enabled() const { return timing_ != Timing::Off; }

  /// whether the work on the device gets timed
  [[nodiscard]] bool active() const { return available_ && enabled(); }

  /// whether the short loops only get timed within the windows now; not in short epochs, and not
  /// for a trace, which takes all of them
  [[nodiscard]] bool sampling() const;

  /// Lets the device time all loops from now on, also in a sample: for few loops that come at no
  /// regular times, such as those next to the replays of recorded super-timesteps.
  void timeAll();

  /// the window of the epoch at this tick, if the sample takes it; none at the end of the epoch,
  /// where all loops get timed, and end the window before
  [[nodiscard]] std::optional<std::size_t> window(long tick) const {
    return tick < ticks_ ? windowAt(tick, windowDistance_) : std::nullopt;
  }

  /// whether a tick is at the start or at the end of the epoch; a sample takes the loops there as
  /// well, which tell from when to when the device was at work
  [[nodiscard]] bool isFirstOrLast(long tick) const { return tick <= 0 || tick >= ticks_; }

  /**
   * With a trace (see monitoring::Trace) and SEISSOL_TRACE_KERNELS=1: lets the device put each of
   * its kernels and waits into it, on a track for each of its queues, where it can (see
   * device::AbstractAPI::traceDevice(); HIP with HSA queues). stopKernelTrace() waits until all of
   * them are in; call it before the trace gets written.
   */
  void startKernelTrace(bool requested);
  void stopKernelTrace();

  /**
   * Starts an epoch of `ticks` steps of the smallest time cluster; once the device is done with all
   * work before it.
   */
  void beginEpoch(long ticks);

  /**
   * Adds work of the current epoch; while a trace records (see monitoring::Trace), also as a span
   * with the given name on the given track.
   */
  void add(Kind kind, const Work& work, std::uint32_t traceName, std::uint32_t traceTrack);

  /**
   * Ends the epoch, once the device is done with all of its work, and all intervals have been
   * added.
   */
  [[nodiscard]] Activity endEpoch();

  /// gives back the events and the stream; before the device goes away
  void release();

  /// the length of the union of the intervals
  [[nodiscard]] static double unionLength(std::vector<std::pair<double, double>> intervals);

  /**
   * How long the device was busy with the work of an epoch: the length of the union of the
   * intervals, if all of it got timed. If some sources left out work outside of the windows, the
   * time from the first to the last interval in which nothing else ran gets split as within the
   * windows.
   *
   * A window lasts until the work goes on after it. Each source tells when it does, by an interval
   * without any length at the end of its work in the window. The end of its last work there would
   * leave out the pause that follows, one of only two if it takes two steps in a window.
   */
  [[nodiscard]] static double busyTime(const std::vector<Interval>& intervals);

  private:
  /// the time of a completed event of the epoch, relative to its start
  [[nodiscard]] double sinceBegin(void* event) const;

  bool available_{false};
  Timing timing_{Timing::Sample};

  // whether the device puts its kernels into the trace
  // (only with a device)
  [[maybe_unused]] bool kernelTrace_{false};
  [[maybe_unused]] void* stream_{nullptr};
  [[maybe_unused]] void* reference_{nullptr};
  [[maybe_unused]] void* end_{nullptr};
  bool inEpoch_{false};
  // the length of the epoch in ticks, and of how many windows a sample takes one
  long ticks_{0};
  long windowDistance_{1};
  // in a trace: the time of the start of the epoch on the host, in microseconds since its origin
  [[maybe_unused]] double traceBegin_{0};
  std::array<std::vector<Interval>, KindCount> intervals_;
};

} // namespace seissol

#endif // SEISSOL_SRC_CORE_MONITORING_DEVICETIMELINE_H_
