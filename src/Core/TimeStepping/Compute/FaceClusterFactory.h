// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_FACECLUSTERFACTORY_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_FACECLUSTERFACTORY_H_

#include "Core/TimeStepping/Compute/ComputeCluster.h"
#include "Core/TimeStepping/Compute/FaceCluster.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"

#include <cstddef>
#include <memory>
#include <vector>

namespace seissol::solver {

/// A layer of cells of this rank that some faces of a layer of faces lie at.
struct AdjacentCells {
  /// the layer of the cells
  std::size_t layerId{};
  /// whether one of these faces has a ghost cell on its other side, which it reads
  bool acrossGhost{false};
};

/**
 * Makes the clusters of a feature whose work lies on faces between cells, such as the dynamic
 * rupture: at most one per layer of the cells, as the layers of its faces have the colors of the
 * cells. The faces of a layer lie at cells of the time cluster of the layer, of the layers that
 * adjacentCells() lists, which can compute in another configuration than the faces do. The time
 * manager connects the clusters accordingly.
 */
class FaceClusterFactory {
  public:
  FaceClusterFactory() = default;
  virtual ~FaceClusterFactory() = default;

  FaceClusterFactory(const FaceClusterFactory&) = delete;
  FaceClusterFactory(FaceClusterFactory&&) = delete;
  auto operator=(const FaceClusterFactory&) = delete;
  auto operator=(FaceClusterFactory&&) = delete;

  /// the faces of the layer `layerId`; a layer without faces gets no cluster
  [[nodiscard]] virtual std::size_t faceCount(std::size_t layerId) const = 0;

  /// the layers of the cells of this rank that the faces of the layer `layerId` lie at. Their
  /// cluster waits for the halo of the layers with `acrossGhost`: those that the faces of a copy
  /// layer lie at, and those of an interior layer that took the faces of its copy layer
  [[nodiscard]] virtual std::vector<AdjacentCells> adjacentCells(std::size_t layerId) const = 0;

  /// before the clusters get made, with their time steps; on all ranks together
  virtual void prepare(const initializer::ClusterLayout& /*clusterLayout*/) {}

  /// the cluster of the faces of the layer `layerId`, which has faces; it takes the time steps of
  /// its time cluster in `clusterLayout`
  virtual std::unique_ptr<FaceCluster> makeCluster(std::size_t layerId,
                                                   const initializer::ClusterLayout& clusterLayout,
                                                   const ClusterMonitoring& monitoring) = 0;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_FACECLUSTERFACTORY_H_
