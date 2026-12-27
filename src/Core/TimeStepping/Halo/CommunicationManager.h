// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_HALO_COMMUNICATIONMANAGER_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_HALO_COMMUNICATIONMANAGER_H_

#include "Core/Parallel/HelperThread.h"
#include "Core/Parallel/Pin.h"
#include "Core/TimeStepping/Halo/GhostCluster.h"
#include "Core/TimeStepping/Halo/TaskHaloTransport.h"

#include <atomic>
#include <memory>
#include <thread>
#include <vector>

namespace seissol::solver {
/// Owns the ghost clusters of a rank, and keeps their halo exchanges going while the time manager
/// advances the other clusters; the kinds differ in the thread that does so.
class AbstractCommunicationManager {
  public:
  using GhostClustersT = std::vector<std::unique_ptr<GhostCluster>>;
  /// Called by the main thread between the actions of the other clusters; lets the ghost clusters
  /// act, unless a thread of their own does.
  virtual void progression() = 0;
  /// Whether all ghost clusters have reached the synchronization point.
  [[nodiscard]] virtual bool checkIfFinished() const = 0;
  /// Once all ghost clusters have reached the synchronization point, sets their next one, in
  /// seconds; from then on, they may act again.
  virtual void reset(double newSyncTime);

  /**
   * With a task graph on the host: called by the main thread once it has created all tasks of the
   * epoch, before it waits for them. Keeps the exchanges going until all have completed, unless a
   * thread of its own does.
   */
  virtual void awaitExchanges() {}

  virtual ~AbstractCommunicationManager() = default;

  GhostClustersT* getGhostClusters();

  protected:
  explicit AbstractCommunicationManager(GhostClustersT ghostClusters);
  bool poll();
  GhostClustersT ghostClusters_;
};

/// The main thread acts for the ghost clusters, whenever it calls progression().
class SerialCommunicationManager : public AbstractCommunicationManager {
  public:
  explicit SerialCommunicationManager(GhostClustersT ghostClusters);
  void progression() override;
  [[nodiscard]] bool checkIfFinished() const override;
};

/// A helper thread acts for the ghost clusters from reset() on, until all of them have reached the
/// synchronization point; nobody else may act for them meanwhile.
class ThreadedCommunicationManager : public AbstractCommunicationManager {
  public:
  ThreadedCommunicationManager(GhostClustersT ghostClusters, const parallel::Pinning* pinning);
  void progression() override;
  [[nodiscard]] bool checkIfFinished() const override;
  void reset(double newSyncTime) override;

  private:
  seissol::parallel::HelperThread helper_;
};

/**
 * The halo exchange in a task graph on the host (see TaskHaloTransport). The main thread acts for
 * the ghost clusters, so that the tasks of the exchanges come in line with the tasks of the
 * clusters; their exchanges get started and tested by a thread of their own, or else by the main
 * thread, between the tasks it takes.
 */
class TaskCommunicationManager : public AbstractCommunicationManager {
  public:
  TaskCommunicationManager(GhostClustersT ghostClusters,
                           TaskHaloEngine& engine,
                           const parallel::Pinning* pinning,
                           bool thread);
  void progression() override;
  [[nodiscard]] bool checkIfFinished() const override;
  void reset(double newSyncTime) override;
  void awaitExchanges() override;

  private:
  TaskHaloEngine& engine_;
  // the main thread has created all tasks of the epoch
  std::atomic<bool> allCreated_{false};
  std::unique_ptr<seissol::parallel::HelperThread> helper_;
};

} // end namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_HALO_COMMUNICATIONMANAGER_H_
