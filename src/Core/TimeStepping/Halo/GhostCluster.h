// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_HALO_GHOSTCLUSTER_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_HALO_GHOSTCLUSTER_H_

#include "Core/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Halo/HaloTransport.h"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace seissol::solver {

/**
 * Stands in for one remote time cluster next to a local one: it follows the progress of the copy
 * layers of the local time cluster (one per configuration, connected to this cluster), decides when
 * the halo data is exchanged, and lets the transport move it.
 *
 * Receiving and sending progress independently of each other. The progress of the receives is
 * published as the predictions of this cluster: the ghost data is in place up to there, and the
 * copy layers may correct up to there. The progress of the sends is published as its corrections:
 * the copy data is out up to there, and the copy layers may predict beyond. Both advance in steps
 * of the exchange period, the larger one of the two time step rates, and end with the last step
 * of this cluster before the synchronization point.
 *
 * As a message takes the data of all copy layers, an exchange starts once all of them have come to
 * it: a send once all have predicted, a receive once all have read what came before.
 */
class GhostCluster : public AbstractTimeCluster {
  public:
  GhostCluster(double maxTimeStepSize,
               std::uint64_t timeStepRate,
               std::string displayName,
               std::string otherDisplayName,
               const RemoteClusterPair& regions,
               std::unique_ptr<HaloTransport> transport);

  void reset() override;
  ActResult act() override;
  void finalize() override;

  [[nodiscard]] std::string description() const override;

  /// Number of messages sent so far, one per copy region and exchange.
  [[nodiscard]] std::size_t sentMessages() const;

  /// Number of messages received so far, one per ghost region and exchange.
  [[nodiscard]] std::size_t receivedMessages() const;

  /// The progress the latest receive completes; in steps of the smallest cluster.
  [[nodiscard]] long receiveTarget() const { return receiveTarget_; }

  /// The progress the latest send completes; in steps of the smallest cluster.
  [[nodiscard]] long sendTarget() const { return sendTarget_; }

  void reportState() override;

  protected:
  void start() override;
  void predict() override {}
  void correct() override {}
  void handleNeighborPrediction(const NeighborCluster& neighbor) override;
  void handleNeighborCorrection(const NeighborCluster& neighbor) override;

  [[nodiscard]] bool timeoutFail() const override;

  private:
  void sendCopyLayers(long target, const std::vector<ActorEvent>& after = {});
  void receiveGhostLayers(long target, const std::vector<ActorEvent>& after = {});

  /// ordered on the device: publishes the event of the latest exchange for the copy layers
  void publishTransportEvent();
  bool testForCopyLayerSends();
  bool testForGhostLayerReceives();

  /**
   * With concurrent clusters, starts the sends and receives whose copy layer work has completed on
   * the device.
   */
  void startDeferred();

  /// The progress that all copy layers have made: up to where all have predicted, or corrected.
  [[nodiscard]] long commonProgress(long ClusterTimes::* progress) const;

  /// Whether that is up to the synchronization point.
  [[nodiscard]] bool reachesSync(long progress) const;

  /// The latest work on the device that writes the copy layers, or that reads the ghost layers.
  [[nodiscard]] std::vector<ActorEvent> writesOfCopyLayers() const;
  [[nodiscard]] std::vector<ActorEvent> readsOfCopyLayers() const;

  /// Records the send or the receive that has just completed in a trace (see monitoring::Trace).
  void traceTransfer(bool send);

  /// Moves the receive progress (and the prediction time) forward to `target`.
  void advanceReceived(long target);

  /// Moves the send progress (and the correction time) forward to `target`.
  void advanceSent(long target);

  /// The progress at the synchronization point: the end of the last step before it.
  [[nodiscard]] long finalSteps() const;

  /// The number of steps between two exchanges.
  [[nodiscard]] long exchangePeriod() const;

  std::unique_ptr<HaloTransport> transport_;
  std::size_t copyRegionCount_;
  std::size_t ghostRegionCount_;
  std::size_t sentMessages_{0};
  std::size_t receivedMessages_{0};

  std::string displayName_;
  std::string otherDisplayName_;
  // the ranks of the regions, for the names of the tracks of the trace (" ranks 3,5")
  std::string traceRanks_;

  bool receiving_{false};
  bool sending_{false};
  long receiveTarget_{0};
  long sendTarget_{0};
  // in a trace: where the send and the receive in flight began
  double sendTraceBegin_{-1};
  double receiveTraceBegin_{-1};

  /**
   * With concurrent clusters, a send or receive waits for the device work of the copy layer actions
   * that started it: the send for the data to be written, the receive for the ghost data to be
   * read.
   */
  struct DeferredTransfer {
    using Clock = std::chrono::steady_clock;

    bool waiting{false};
    long target{0};
    // what has not been found completed yet
    std::vector<ActorEvent> events;
    Clock::time_point since;
    Clock::time_point nextLook;

    void defer(long newTarget, std::vector<ActorEvent> newEvents);

    /// Whether the transfer may start now; it waits no longer then.
    bool ready();
  };
  DeferredTransfer deferredSend_;
  DeferredTransfer deferredReceive_;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_HALO_GHOSTCLUSTER_H_
