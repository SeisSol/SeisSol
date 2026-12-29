// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATE_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATE_H_

#include "Core/Parallel/Runtime/Event.h"

#include <atomic>
#include <cstdint>
#include <limits>
#include <mutex>
#include <string>
#include <utility>

namespace seissol::solver {

/**
 * An event that completes with the device work of an action, as it gets handed from a cluster to
 * the ones that wait for it. While a super-timestep gets recorded, it is the node of the recording
 * that the work ends with (see parallel::runtime::Event).
 *
 * While it is held, an event from an event pool stays reserved: the pool does not hand it out to be
 * recorded anew (see parallel::runtime::EventRef). The events of the clusters, of the halo exchange
 * and of the recorder of super-timesteps all come from pools. So whoever keeps an event to wait for
 * it later -- a halo exchange that starts once the data is there, a copy layer that waits for the
 * exchange, or a replay that has to come after the work before it -- keeps the event itself, even
 * across synchronization points. An event that does not come from a pool is not reserved; whoever
 * hands it out has to keep it valid, and must not record it anew, while anybody may wait for it.
 */
using ActorEvent = parallel::runtime::Event;

/**
 * What the device work of an action does with the data that the clusters share: the buffers and
 * derivatives of the cells, the data of the faces, and the ghost layers. Work that reads shared
 * data waits for the latest writes of the neighbors, work that writes it for their latest reads
 * (see ActorProgress).
 */
enum class DataAccess : std::uint8_t { None = 0, Read = 1, Write = 2, ReadWrite = 3 };

inline bool reads(DataAccess access) { return (static_cast<unsigned>(access) & 1U) != 0; }
inline bool writes(DataAccess access) { return (static_cast<unsigned>(access) & 2U) != 0; }

/**
 * The progress of a cluster since the last synchronization point, as seen by the other clusters.
 *
 * Only the cluster itself writes its progress, after each of its actions; its neighbors read it,
 * possibly from other threads. The step counters are written last with release semantics, so that
 * a neighbor which has read them also sees the data of the steps they count.
 */
struct ActorProgress {
  std::atomic<long> predictionsSinceLastSync{0};
  std::atomic<long> stepsSinceLastSync{0};
  std::atomic<long> stepsUntilSync{0};
  std::atomic<double> predictionTime{0.0};
  std::atomic<double> correctionTime{0.0};

  /// whether the latest action samples outputs (see AbstractTimeCluster::samplesOutputs())
  std::atomic<bool> outputs{false};

  /**
   * Makes `event` the one that completes with the device work of the latest action, and of the
   * latest one that read or wrote shared data, as `access` says. Before the step counters of the
   * action, so that a neighbor which has seen the action also sees its event (or a later one).
   */
  void publishEvent(ActorEvent event, DataAccess access = DataAccess::ReadWrite) {
    const std::scoped_lock lock(eventMutex_);
    if (reads(access)) {
      reader_ = event;
    }
    if (writes(access)) {
      writer_ = event;
    }
    event_ = std::move(event);
  }

  /**
   * The event that completes with the device work of the latest action; empty without concurrent
   * clusters. The copy keeps the event reserved while it is held.
   */
  [[nodiscard]] ActorEvent event() const {
    const std::scoped_lock lock(eventMutex_);
    return event_;
  }

  /// the event of the latest action that read shared data: what work that overwrites it waits for
  [[nodiscard]] ActorEvent readerEvent() const {
    const std::scoped_lock lock(eventMutex_);
    return reader_;
  }

  /// the event of the latest action that wrote shared data: what work that reads it waits for
  [[nodiscard]] ActorEvent writerEvent() const {
    const std::scoped_lock lock(eventMutex_);
    return writer_;
  }

  private:
  mutable std::mutex eventMutex_;
  ActorEvent event_;
  ActorEvent reader_;
  ActorEvent writer_;
};

/// Where a cluster stands between two actions: its last step corrected, its next step predicted, or
/// at the synchronization point.
enum class ActorState { Corrected, Predicted, Synced };

/// What a cluster can do next (see AbstractTimeCluster::getNextLegalAction()): `Nothing` while it
/// has to wait for a neighbor or stays at the synchronization point, `RestartAfterSync` once it has
/// been reset for the next one.
enum class ActorAction { Nothing, Correct, Predict, Sync, RestartAfterSync };

std::string actorStateToString(ActorState state);

/// How far a cluster is: its own times, or what it knows of those of a neighbor. The times are in
/// seconds, the steps in ticks (steps of the smallest time cluster), of which a step of the cluster
/// takes `timeStepRate`.
struct ClusterTimes {
  /**
   * The tolerance, in ticks (steps of the smallest time cluster), below which a remainder of time
   * before a synchronization point does not count as a tick of its own: the step before ends at the
   * synchronization point instead. It matches the tolerance with which the simulator compares its
   * times (TimeManager::getTimeTolerance()), and covers the rounding in the times of the clusters.
   */
  static constexpr double TickTolerance = 1e-5;

  double predictionTime = 0.0;
  double correctionTime = 0.0;
  double maxTimeStepSize = std::numeric_limits<double>::infinity();
  long stepsUntilSync = 0;
  long stepsSinceLastSync = 0;
  long predictionsSinceLastSync = 0;
  long predictionsSinceStart = 0;
  long stepsSinceStart = 0;
  long timeStepRate = -1;

  [[nodiscard]] double nextCorrectionTime(double syncTime) const;

  [[nodiscard]] long nextCorrectionSteps() const;

  /**
   * Whether the step that starts `steps` ticks after the last synchronization point is the last
   * one before the next.
   */
  [[nodiscard]] bool isLastStep(long steps) const { return steps + timeStepRate >= stepsUntilSync; }

  /**
   * The size of the step that starts at `time`, `steps` ticks after the last synchronization point.
   * The step counts decide which step is the last one before the synchronization point; that one
   * ends exactly there, all others are the maximum time step size.
   */
  [[nodiscard]] double timeStepSize(double time, long steps, double syncTime) const;

  //! The size of the step that starts at the correction time.
  [[nodiscard]] double timeStepSize(double syncTime) const;

  /**
   * The number of ticks from one synchronization point to the next, rounded up, but within the
   * tolerance (TickTolerance). All clusters count between the same synchronization times, not from
   * their own times, which may differ from them in the last bits: so they all agree on the number.
   */
  [[nodiscard]] long computeStepsUntilSyncTime(double oldSyncTime, double newSyncTime) const;

  //  [[nodiscard]] double& getTimeStepSize();

  [[nodiscard]] double getTimeStepSize() const { return maxTimeStepSize; }

  void setTimeStepSize(double newTimeStepSize) { maxTimeStepSize = newTimeStepSize; }
};

/**
 * When the data that a cluster provides for one of its steps becomes available to its neighbors.
 * Cell clusters (and the ghost clusters that stand in for remote ones) provide their data with
 * the prediction; face clusters provide theirs with their correction.
 */
enum class DataReadiness { AfterPrediction, AfterCorrection };

/**
 * What a cluster knows about one of the clusters it waits for.
 */
struct NeighborCluster {
  /// The times of the neighbor; the progress is taken over from `progress` before each decision.
  ClusterTimes ct;

  /// The progress the neighbor publishes.
  const ActorProgress* progress{nullptr};

  /// When the data of the neighbor for a step becomes available.
  DataReadiness dataReadiness{DataReadiness::AfterPrediction};

  NeighborCluster(double maxTimeStepSize, int timeStepRate);
};

/// What AbstractTimeCluster::act() did: nothing if the state has not changed, as every action
/// changes it.
struct ActResult {
  bool isStateChanged = false;
};

/// Which clusters the time manager prefers among those that can act: those of the copy layers and
/// of the faces next to ghost cells have `High`, so that the halo is exchanged early.
enum class ActorPriority { Low, High };

/**
 * What the host part of an action has decided about its device part.
 */
struct StepWork {
  /// the device part takes output samples in addition to the regular work of the step
  bool outputs{false};

  /// the cluster computes on the host
  bool hostWork{false};

  /// such a step cannot be replayed from a recording of regular steps
  [[nodiscard]] bool irregular() const { return outputs || hostWork; }
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATE_H_
