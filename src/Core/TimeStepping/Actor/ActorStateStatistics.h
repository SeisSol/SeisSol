// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATESTATISTICS_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATESTATISTICS_H_

#include "Core/Monitoring/LoopStatistics.h"
#include "Core/TimeStepping/Actor/ActorState.h"

#include <list>
#include <optional>
#include <unordered_map>

namespace seissol {
/// Adds the times that a cluster spends in each of its states to the loop statistics, in the
/// regions named after the states; the time of an action counts for the state it ends.
class ActorStateStatistics {
  public:
  ActorStateStatistics(unsigned globalClusterId, LoopStatistics& loopStatistics);

  void enter(solver::ActorState actorState);
  void exit();

  private:
  /// The stay of the cluster in one state, from the construction to finish().
  struct Sample {
    explicit Sample(seissol::solver::ActorState state);
    void finish();
    seissol::solver::ActorState state;
    timespec begin{};
    std::optional<timespec> end;
    int numEnteredRegion;
    Sample() = delete;
  };

  Sample currentSample_;

  unsigned globalClusterId_;
  LoopStatistics& loopStatistics_;
};

/// Makes and keeps the ActorStateStatistics of the clusters of a run; finish() ends the states they
/// are in, before the loop statistics get printed.
class ActorStateStatisticsManager {
  public:
  explicit ActorStateStatisticsManager(LoopStatistics& loopStatistics);
  /// The statistics of a further cluster, which live as long as the manager; `globalClusterId`
  /// becomes the sub-region of their samples (the time manager gives the id of the layer).
  ActorStateStatistics& addCluster(unsigned globalClusterId);

  void finish();

  private:
  // for now, use an std::list, as this is merely a storage for all ActorStateStatistics objects
  std::list<ActorStateStatistics> stateStatistics_;
  LoopStatistics& loopStatistics_;
};
} // namespace seissol

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATESTATISTICS_H_
