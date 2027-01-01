// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERCOSTMODEL_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERCOSTMODEL_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace seissol::initializer {

/// What one time cluster costs, per unit of simulated time and up to a factor of the base
/// timestep.
///
/// SeisSol has always counted cell updates: a cluster carrying weight W that updates every
/// n-th base timestep costs W/n. That is exactly this model with `launchCost == 0` and
/// `fillThreshold == 0` -- not an approximation of it, the same expression, so a search
/// configured that way reproduces the old objective bit for bit.
///
/// The two extra terms cover what update counting misses:
///   launchCost     paid per cluster update no matter how little work it carries (kernel
///                  launches, the scheduler round trip, the communication handshake)
///   fillThreshold  work below which an update takes as long as one carrying exactly that
///                  much work, because the device never saturates
///
/// Both make a cluster that holds almost nothing expensive, which is what makes splitting a
/// ladder ever stop being free.
struct ClusterCostModel {
  double updateCost{1.0};
  double launchCost{0.0};
  double fillThreshold{0.0};

  /// The parameter file gives the two extra terms for one rank, and counts them in cells. This is
  /// the same model for the weights of whole clusters, which are sums over all ranks and count a
  /// cell as `cellWeight`: every rank launches kernels of its own, and has a device of its own to
  /// fill.
  [[nodiscard]] ClusterCostModel forRanks(std::size_t ranks, double cellWeight) const {
    const auto scale = static_cast<double>(ranks) * cellWeight;
    return ClusterCostModel{.updateCost = updateCost,
                            .launchCost = launchCost * scale,
                            .fillThreshold = fillThreshold * scale};
  }

  /// Contribution of one cluster, still to be divided by the base timestep.
  [[nodiscard]] double clusterTerm(double weight, std::uint64_t updateFactor) const {
    return (launchCost + updateCost * std::max(weight, fillThreshold)) /
           static_cast<double>(updateFactor);
  }

  /// True if an update costs more beside its cells than `weight`, the cells of the whole mesh, do.
  /// Then hardly any further cluster pays off, and the cells take far smaller time steps than they
  /// could.
  [[nodiscard]] bool outweighs(double weight) const {
    return launchCost > updateCost * weight || fillThreshold > weight;
  }

  /// True if this is the pure update-count objective.
  [[nodiscard]] bool isUpdateCount() const {
    return launchCost == 0.0 && fillThreshold == 0.0 && updateCost == 1.0;
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERCOSTMODEL_H_
