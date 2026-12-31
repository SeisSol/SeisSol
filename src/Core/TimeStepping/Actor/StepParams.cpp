// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "StepParams.h"

#include "Core/Memory/LtsSetup.h"
#include "Core/TimeStepping/Actor/ActorState.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <vector>

namespace seissol::solver {

StepContext computeStepContext(const ClusterTimes& times,
                               const std::vector<NeighborCluster>& neighbors) {
  StepContext context{};
  context.largestTimeStepSize = times.maxTimeStepSize;
  context.smallestTimeStepSize = times.maxTimeStepSize;
  for (const auto& neighbor : neighbors) {
    context.largestTimeStepSize =
        std::max(context.largestTimeStepSize, neighbor.ct.maxTimeStepSize);
    context.smallestTimeStepSize =
        std::min(context.smallestTimeStepSize, neighbor.ct.maxTimeStepSize);
    if (neighbor.ct.timeStepRate > times.timeStepRate) {
      // neighboring clusters differ by at most one cluster index, so all larger neighbors share
      // one update rate
      assert(context.largerNeighborRate == 0 ||
             context.largerNeighborRate == neighbor.ct.timeStepRate);
      context.largerNeighborRate = neighbor.ct.timeStepRate;
    } else if (neighbor.ct.timeStepRate < times.timeStepRate) {
      assert(context.smallerNeighborRate == 0 ||
             context.smallerNeighborRate == neighbor.ct.timeStepRate);
      context.smallerNeighborRate = neighbor.ct.timeStepRate;
    }
  }
  return context;
}

StepParams
    computeStepParams(const ClusterTimes& times, double syncTime, const StepContext& context) {
  StepParams params{};
  params.time = times.correctionTime;
  params.timeStepSize = times.timeStepSize(syncTime);
  params.neighborTimeStepSize = params.timeStepSize;
  params.recurring = params.timeStepSize == times.maxTimeStepSize;

  if (context.largerNeighborRate > 0) {
    assert(times.timeStepRate > 0);
    assert(context.largerNeighborRate % times.timeStepRate == 0);

    // both clusters restart their step counts at each synchronization point, so the position
    // inside the neighbor's step follows from the own step count alone
    const auto ticksIntoStep = times.stepsSinceLastSync % context.largerNeighborRate;
    const auto substep = ticksIntoStep / times.timeStepRate;
    if (context.largerNeighborRate <= static_cast<long>(MaxSubsteps) * times.timeStepRate) {
      params.substep = static_cast<std::size_t>(substep);
    }
    params.subTimeStart = static_cast<double>(substep) * times.maxTimeStepSize;
    params.resetBuffers = substep == 0;

    // the neighbor's step is cut off at the synchronization point as well
    ClusterTimes neighbor = times;
    neighbor.maxTimeStepSize = context.largestTimeStepSize;
    neighbor.timeStepRate = context.largerNeighborRate;
    params.neighborTimeStepSize = neighbor.timeStepSize(
        params.time - params.subTimeStart, times.stepsSinceLastSync - ticksIntoStep, syncTime);
    params.recurring =
        params.recurring && params.neighborTimeStepSize == context.largestTimeStepSize;
  }

  if (context.smallerNeighborRate > 0) {
    assert(times.timeStepRate % context.smallerNeighborRate == 0);

    const auto substeps =
        static_cast<std::size_t>(times.timeStepRate / context.smallerNeighborRate);
    params.neighborSubstepCount = substeps <= MaxSubsteps ? substeps : 0;

    // the steps as the neighbor makes them, see above
    ClusterTimes neighbor = times;
    neighbor.maxTimeStepSize = context.smallestTimeStepSize;
    neighbor.timeStepRate = context.smallerNeighborRate;
    for (std::size_t substep = 0; substep < params.neighborSubstepCount; ++substep) {
      const auto ticks =
          times.stepsSinceLastSync + static_cast<long>(substep) * neighbor.timeStepRate;
      if (ticks < times.stepsUntilSync) {
        const auto start = static_cast<double>(substep) * neighbor.maxTimeStepSize;
        params.neighborSubsteps[substep] = {
            .start = start,
            .end = start + neighbor.timeStepSize(params.time + start, ticks, syncTime)};
      }
    }
  }

  return params;
}

} // namespace seissol::solver
