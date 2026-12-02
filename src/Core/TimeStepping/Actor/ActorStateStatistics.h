// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATESTATISTICS_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATESTATISTICS_H_

#include "Core/Monitoring/LoopStatistics.h"
#include "Core/TimeStepping/ActorState.h"

#include <list>
#include <optional>
#include <unordered_map>

namespace seissol {
class ActorStateStatistics {
  public:
  ActorStateStatistics(unsigned globalClusterId, LoopStatistics& loopStatistics);

  void enter(time_stepping::ActorState actorState);
  void exit();

  private:
  struct Sample {
    explicit Sample(seissol::time_stepping::ActorState state);
    void finish();
    seissol::time_stepping::ActorState state;
    timespec begin{};
    std::optional<timespec> end;
    int numEnteredRegion;
    Sample() = delete;
  };

  Sample currentSample_;

  unsigned globalClusterId_;
  LoopStatistics& loopStatistics_;
};

class ActorStateStatisticsManager {
  public:
  explicit ActorStateStatisticsManager(LoopStatistics& loopStatistics);
  ActorStateStatistics& addCluster(unsigned globalClusterId);

  void finish();

  private:
  // for now, use an std::list, as this is merely a storage for all ActorStateStatistics objects
  std::list<ActorStateStatistics> stateStatistics_;
  LoopStatistics& loopStatistics_;
};
} // namespace seissol

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_ACTORSTATESTATISTICS_H_
