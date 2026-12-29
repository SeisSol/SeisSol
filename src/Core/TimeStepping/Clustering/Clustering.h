// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERING_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERING_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Core/TimeStepping/LtsParameters.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace seissol::initializer {

/// What a Clustering starts from besides the LtsParameters: the rates of the parameter file, what a
/// time step of a cell costs (relative to each other: a base, and more for each face of dynamic
/// rupture and of a free surface with gravity), and how to read the boundary tags. The `faceMap`
/// has to outlive the Clustering.
struct ClusteringConfig {
  std::vector<std::uint64_t> rate;
  std::uint64_t vertexWeightElement{};
  std::uint64_t vertexWeightDynamicRupture{};
  std::uint64_t vertexWeightFreeSurfaceWithGravity{};
  const FaceMap* faceMap{nullptr};
  /// The cost of a cell of each configuration relative to vertexWeightElement, indexed by the id of
  /// the configuration; empty if a cell costs the same in all of them.
  std::vector<double> configCostFactors;
  /// What a face of dynamic rupture costs a cell at it, relative to vertexWeightElement, indexed by
  /// the id of the configuration of the cell (see solver::ruptureFaceCostFactors); empty if a face
  /// weighs vertexWeightDynamicRupture in all of them.
  std::vector<double> ruptureFaceCostFactors;
  /// What a weight-adjusted cell of each configuration adds to the cost of a cell of it, in
  /// proportion to the work of a cell whose faces are all regular, indexed by the id of the
  /// configuration (see WeightAdjustable); empty where no cell can be weight-adjusted.
  std::vector<double> weightAdjustedCostShares;
  /// The material of a configuration of the run that does not support local time stepping, if any
  /// (see initializer::ltsUnsupportedMaterial); then all cells advance with the same time step.
  std::string ltsUnsupportedMaterial;
};

/// Everything the clustering decided.
///
/// This is the whole interface between deciding the clustering and using it: the partitioner
/// weights are derived from it, the mesh reader carries it, and the ladder plus the wiggle
/// factor travel through it to ClusterLayout. Nothing downstream may re-derive any of it from
/// the parameter file, because a search is allowed to have changed both.
struct ClusteringResult {
  /// Cluster id per cell, in the order the mesh had before partitioning.
  std::vector<std::size_t> clusterIds;
  /// The ladder, complete: one ratio per cluster boundary, never abbreviated.
  std::vector<std::uint64_t> ratios;
  double wiggleFactor{1.0};
  /// Per-cell cost the clustering was scored with; also the base of the vertex weights.
  std::vector<std::uint64_t> cellCosts;
  /// The cost of a cell of the reference configuration (vertexWeightElement), without any faces
  /// that cost more.
  std::uint64_t elementCost{1};
  /// The configuration each cell computes in, and how many faces of dynamic rupture it has.
  std::vector<ConfigId> configs;
  std::vector<std::uint8_t> ruptureFaces;
  GlobalTimestep timesteps;

  [[nodiscard]] std::size_t clusterCount() const { return ratios.size() + 1; }
};

/// Decides which cell belongs to which time cluster.
///
/// Everything about *how* that decision is reached -- the ladder, the histograms, the
/// smoothing, the search -- lives behind this class. What comes out is a ClusteringResult;
/// turning that into partitioner weights is a separate concern, see VertexWeightModel.
class Clustering {
  public:
  /// `runConfigs` are the configurations the cells compute in, `lts` how they are clustered;
  /// `timesteps` computes the time steps of the cells, which the clustering starts from.
  Clustering(const ClusteringConfig& config,
             parameters::RunConfigs runConfigs,
             parameters::LtsParameters lts,
             TimestepFunction timesteps);

  /// The arrays are those PUMLReader::read read with the cells of either mesh. vertexOrders is the
  /// canonical vertex order of every cell, the one the simulation uses later (see
  /// geometry::canonicalVertexOrders); the time steps are computed in it. Collective.
  const ClusteringResult& compute(const geometry::PumlMesh& meshTopology,
                                  const geometry::PumlCellArrays& topologyArrays,
                                  const geometry::PumlMesh& meshGeometry,
                                  const geometry::PumlCellArrays& geometryArrays,
                                  const std::vector<geometry::VertexOrder>& vertexOrders);

  [[nodiscard]] const ClusteringResult& result() const { return result_; }

  private:
  /// What the cells cost per time step, and what of them that depends on.
  struct CellCosts {
    std::vector<std::uint64_t> costs;
    std::vector<ConfigId> configs;
    std::vector<std::uint8_t> ruptureFaces;
  };

  /// The cost of every cell per time step: of an element of its configuration, of its faces that
  /// cost more, and what a weight-adjusted cell (as `timesteps` says it is) adds.
  [[nodiscard]] CellCosts computeCostsPerTimestep(const geometry::PumlMesh& mesh,
                                                  const geometry::PumlCellArrays& arrays,
                                                  const GlobalTimestep& timesteps) const;

  parameters::RunConfigs runConfigs_;
  parameters::LtsParameters lts_;
  TimestepFunction timesteps_;
  std::vector<std::uint64_t> rate_;
  std::uint64_t vertexWeightElement_{};
  std::uint64_t vertexWeightDynamicRupture_{};
  std::uint64_t vertexWeightFreeSurfaceWithGravity_{};
  const FaceMap* faceMap_{nullptr};
  std::vector<double> configCostFactors_;
  std::vector<double> ruptureFaceCostFactors_;
  std::vector<double> weightAdjustedCostShares_;
  std::string ltsUnsupportedMaterial_;

  ClusteringResult result_;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_CLUSTERING_CLUSTERING_H_
