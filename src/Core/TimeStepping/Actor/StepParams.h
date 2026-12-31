// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_STEPPARAMS_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_STEPPARAMS_H_

#include "Core/Memory/LtsSetup.h"
#include "Core/TimeStepping/Actor/ActorState.h"

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::solver {

/**
 * The part of a cluster's neighborhood that its step parameters depend on.
 *
 * Only configuration enters here (update rates and maximum time step sizes), never the progress
 * of a neighbor. That is what makes the step parameters independent of the order in which the
 * clusters are scheduled.
 */
struct StepContext {
  /// Update rate of the next-larger neighboring cluster, or 0 if there is none.
  long largerNeighborRate{0};

  /// Largest maximum time step size among the cluster and its neighbors.
  double largestTimeStepSize{0};

  /// Update rate of the next-smaller neighboring cluster, or 0 if there is none.
  long smallerNeighborRate{0};

  /// Smallest maximum time step size among the cluster and its neighbors.
  double smallestTimeStepSize{0};
};

/**
 * Everything a single step of a cluster depends on, apart from the cell data.
 *
 * The step parameters are a function of the cluster's own times, the synchronization time and the
 * StepContext alone.
 *
 * On `subTimeStart`: a cluster with a next-larger neighbor integrates the derivatives of that
 * neighbor over its own step. These derivatives are expanded around the start of the neighbor's
 * step. Take a neighbor with a five times larger step:
 *
 *   neighbor:  |-------------------------------------------------------------|
 *   cluster:   |-----------|-----------|+++++++++++|-----------|-----------|
 *              0           dt          2dt         3dt         4dt         5dt
 *
 * For the step marked by `+`, the derivatives are integrated over [2dt, 3dt], i.e. `subTimeStart`
 * is 2dt. Since only the last step before a synchronization point is cut off, and that step also
 * ends the neighbor's step, all preceding steps inside the neighbor's step are complete; hence
 * `subTimeStart` is always a whole multiple of the cluster's maximum time step size.
 *
 * The neighbor can integrate over [2dt, 3dt] as well, and over the other steps of the cluster
 * (BufferType::SubstepIntegrals): it knows them as `neighborSubsteps`, and the cluster finds what
 * is for one of its steps by the number `substep`.
 */
struct StepParams {
  /// A part of the step, from `start` to `end`, relative to the start of the step.
  struct Part {
    double start{0};
    double end{0};
  };

  /// Start time of the step.
  double time{0};

  /// Size of the step; the last step before the synchronization time ends there.
  double timeStepSize{0};

  /// Which one of the steps inside the enclosing step of the next-larger neighbor this is, from 0
  /// on; 0 if there is no such neighbor, or if these are more than MaxSubsteps.
  std::size_t substep{0};

  /// Start of the step relative to the start of the enclosing step of the next-larger neighbor;
  /// 0 if there is no such neighbor.
  double subTimeStart{0};

  /// Size of the enclosing step of the next-larger neighbor, which the space-time predictor scales
  /// its time basis with; as `timeStepSize`, it is the one that is left before the synchronization
  /// time. The size of the step itself if there is no such neighbor.
  double neighborTimeStepSize{0};

  /// Whether the integrals accumulated for the next-larger neighbor start anew with this step.
  /// That is the case for the first step inside each step of the neighbor, and always if there is
  /// no such neighbor.
  bool resetBuffers{true};

  /// Whether the step comes again with the same sizes, and the same start within the step of the
  /// next-larger neighbor: neither its own step nor that of the neighbor is cut off at the
  /// synchronization time. So a graph recorded for it pays off.
  bool recurring{false};

  /// How many steps the next-smaller neighbors take inside a whole step of the cluster; 0 if there
  /// are no such neighbors, or if these are more than MaxSubsteps.
  std::size_t neighborSubstepCount{0};

  /// These steps inside this one; empty for those that a synchronization point cuts off, and the
  /// last one before it ends there.
  std::array<Part, MaxSubsteps> neighborSubsteps{};
};

/**
 * Extracts the StepContext of a cluster from its own times and its neighbors.
 */
StepContext computeStepContext(const ClusterTimes& times,
                               const std::vector<NeighborCluster>& neighbors);

/**
 * Computes the parameters of the step that starts at `times.correctionTime`.
 */
StepParams
    computeStepParams(const ClusterTimes& times, double syncTime, const StepContext& context);

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_ACTOR_STEPPARAMS_H_
