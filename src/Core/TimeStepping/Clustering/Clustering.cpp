// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/TimeStepping/Clustering/Clustering.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Clustering/ClusterLadder.h"
#include "Core/TimeStepping/Clustering/ClusterSmoother.h"
#include "Core/TimeStepping/Clustering/ClusteringCost.h"
#include "Core/TimeStepping/Clustering/ClusteringEvaluator.h"
#include "Core/TimeStepping/Clustering/GridLadderSearch.h"
#include "Core/TimeStepping/Clustering/LadderSearch.h"
#include "Core/TimeStepping/Clustering/LatticeDpSearch.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Core/TimeStepping/LtsParameters.h"

#include <PUML/Downward.h>
#include <PUML/Types.h>
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

Clustering::Clustering(const ClusteringConfig& config,
                       parameters::RunConfigs runConfigs,
                       parameters::LtsParameters lts,
                       TimestepFunction timesteps)
    : runConfigs_(std::move(runConfigs)), lts_(std::move(lts)), timesteps_(std::move(timesteps)),
      rate_(config.rate), vertexWeightElement_(config.vertexWeightElement),
      vertexWeightDynamicRupture_(config.vertexWeightDynamicRupture),
      vertexWeightFreeSurfaceWithGravity_(config.vertexWeightFreeSurfaceWithGravity),
      faceMap_(config.faceMap), configCostFactors_(config.configCostFactors),
      ruptureFaceCostFactors_(config.ruptureFaceCostFactors),
      weightAdjustedCostShares_(config.weightAdjustedCostShares),
      ltsUnsupportedMaterial_(config.ltsUnsupportedMaterial) {}

const ClusteringResult&
    Clustering::compute(const seissol::geometry::PumlMesh& meshTopology,
                        const seissol::geometry::PumlCellArrays& topologyArrays,
                        const seissol::geometry::PumlMesh& meshGeometry,
                        const seissol::geometry::PumlCellArrays& geometryArrays,
                        const std::vector<seissol::geometry::VertexOrder>& vertexOrders) {
  bool continueComputation = true;
  if (!ltsUnsupportedMaterial_.empty()) {
    logInfo() << "The material" << ltsUnsupportedMaterial_
              << "does not support LTS. Switching to GTS.";
    continueComputation = false;
  }
  if (rate_.empty() || (rate_.size() == 1 && rate_[0] == 1)) {
    logInfo() << "GTS has been selected.";
    continueComputation = false;
  }

  logInfo() << "Computing LTS weights.";

  auto cells = CellToVertexArray::fromPUML(meshGeometry, geometryArrays, vertexOrders);
  cells.atFault = [this, boundaryTags = geometry::boundaryTagsOf(meshTopology, topologyArrays)](
                      std::size_t cell) {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (decodeFaceType(boundaryTags, cell, face, *faceMap_) == FaceType::DynamicRupture) {
        return true;
      }
    }
    return false;
  };
  cells.averageOverNeighbors = [&](std::vector<double>& values) {
    ClusterSmoother(meshTopology, topologyArrays, *faceMap_).averageOverNeighbors(values);
  };
  auto details = timesteps_(cells);
  auto [cellCosts, cellConfigs, ruptureFaces] =
      computeCostsPerTimestep(meshTopology, topologyArrays, details);

  const auto& ltsParameters = lts_;
  // getMaxNumberOfClusters() is validated to be positive, so the decrement cannot wrap
  auto maxClusterIdToEnforce = static_cast<std::size_t>(ltsParameters.getMaxNumberOfClusters()) - 1;

  if (!continueComputation) {
    // enforce GTS
    maxClusterIdToEnforce = 0;
  }

  // Scoped: the evaluator borrows `details` and `cellCosts`, which are moved into the result
  // once it is gone.
  ClusteringEvaluator evaluator(meshTopology,
                                topologyArrays,
                                *faceMap_,
                                details,
                                cellCosts,
                                rate_,
                                ltsParameters.getWiggleFactorEnforceMaximumDifference());

  std::size_t finalNumberOfReductions = 0;
  double wiggleFactor = 1.0;
  std::optional<std::vector<std::uint64_t>> searchRatios;

  const auto usesLatticeSearch = ltsParameters.getClusteringSearch() ==
                                 seissol::initializer::parameters::LtsClusteringSearch::Lattice;

  if (usesLatticeSearch && ltsParameters.isAutoMergeUsed()) {
    logWarning() << "The lattice clustering search chooses the number of clusters itself;"
                 << "ltsAutoMergeClusters and its baseline setting have no effect.";
  }

  if ((ltsParameters.isWiggleFactorUsed() || ltsParameters.isAutoMergeUsed() ||
       usesLatticeSearch) &&
      continueComputation) {
    auto autoMergeBaseline = ltsParameters.getAutoMergeCostBaseline();
    if (!(ltsParameters.isWiggleFactorUsed() && ltsParameters.isAutoMergeUsed())) {
      // Cost models only change things if both wiggle factor and auto merge are on.
      // In all other cases, choose the cheapest cost model.
      autoMergeBaseline = seissol::initializer::parameters::AutoMergeCostBaseline::MaxWiggleFactor;
    }

    const SearchConstraints constraints{
        .minWiggleFactor = ltsParameters.getWiggleFactorMinimum(),
        .wiggleFactorStepsize = ltsParameters.getWiggleFactorStepsize(),
        .maxClusterId = maxClusterIdToEnforce,
        .autoMerge = ltsParameters.isAutoMergeUsed(),
        .allowedPerformanceLossRatio = ltsParameters.getAllowedPerformanceLossRatioAutoMerge(),
        .autoMergeBaseline = autoMergeBaseline,
        .costModel = ltsParameters.getClusterCostModel().forRanks(
            static_cast<std::size_t>(Mpi::mpi.size()), static_cast<double>(vertexWeightElement_)),
        .maxRatio = ltsParameters.getMaxRate()};

    std::unique_ptr<LadderSearch> search;
    if (usesLatticeSearch) {
      search = std::make_unique<LatticeDpSearch>();
    } else {
      search = std::make_unique<GridLadderSearch>();
    }
    const auto searchResult = search->run(evaluator, constraints);

    wiggleFactor = searchResult.wiggleFactor;
    searchRatios = searchResult.ratios;
    if (ltsParameters.isAutoMergeUsed()) {
      maxClusterIdToEnforce = std::min(maxClusterIdToEnforce, searchResult.maxClusterId);
    }
  }

  // Normalize once, here: from this point on nothing may re-derive the ladder from the
  // parameter file, because the search is allowed to have changed it.
  auto effectiveRates = searchRatios.value_or(
      ClusterLadder::forBinning(
          rate_, details.globalMinTimeStep, wiggleFactor, details.globalMaxTimeStep)
          .ratios());

  finalNumberOfReductions += evaluator.realize(effectiveRates, wiggleFactor);

  if (!ltsParameters.getWiggleFactorEnforceMaximumDifference()) {
    finalNumberOfReductions += evaluator.smoothCurrent();
  }

  auto clusterIds = evaluator.clusterIds();

  logInfo() << "Limiting number of clusters to" << maxClusterIdToEnforce + 1;
  clusterIds = enforceMaxClusterId(clusterIds, maxClusterIdToEnforce);

  logInfo() << "Computing LTS weights. Done. " << utils::nospace << '(' << finalNumberOfReductions
            << " reductions)";
  logInfo() << "Cluster rates:" << effectiveRates;

  result_ = ClusteringResult{.clusterIds = std::move(clusterIds),
                             .ratios = std::move(effectiveRates),
                             .wiggleFactor = wiggleFactor,
                             .cellCosts = std::move(cellCosts),
                             .elementCost = vertexWeightElement_,
                             .configs = std::move(cellConfigs),
                             .ruptureFaces = std::move(ruptureFaces),
                             .timesteps = std::move(details)};
  return result_;
}

Clustering::CellCosts
    Clustering::computeCostsPerTimestep(const seissol::geometry::PumlMesh& mesh,
                                        const seissol::geometry::PumlCellArrays& arrays,
                                        const GlobalTimestep& timesteps) const {
  const auto& cells = mesh.cells();

  // the weight of a cell of each configuration
  std::vector<std::uint64_t> elementWeights(builtConfigCount(), vertexWeightElement_);
  for (std::size_t config = 0; config < configCostFactors_.size(); ++config) {
    const auto weight =
        std::llround(static_cast<double>(vertexWeightElement_) * configCostFactors_[config]);
    elementWeights[config] = static_cast<std::uint64_t>(std::max<long long>(1, weight));
  }
  // what a face of dynamic rupture adds to a cell of each configuration
  std::vector<std::uint64_t> ruptureWeights(builtConfigCount(), vertexWeightDynamicRupture_);
  for (std::size_t config = 0; config < ruptureFaceCostFactors_.size(); ++config) {
    const auto weight =
        std::llround(static_cast<double>(vertexWeightElement_) * ruptureFaceCostFactors_[config]);
    ruptureWeights[config] = static_cast<std::uint64_t>(std::max<long long>(0, weight));
  }
  // and what a weight-adjusted cell of it adds, in proportion to that
  std::vector<std::uint64_t> weightAdjustedWeights(builtConfigCount(), 0);
  for (std::size_t config = 0; config < weightAdjustedCostShares_.size(); ++config) {
    weightAdjustedWeights[config] = static_cast<std::uint64_t>(std::llround(
        static_cast<double>(elementWeights[config]) * weightAdjustedCostShares_[config]));
  }
  assert(timesteps.weightAdjusted.empty() || timesteps.weightAdjusted.size() == cells.size());

  const auto& runConfigs = runConfigs_;
  CellCosts cellCosts{.costs = std::vector<std::uint64_t>(cells.size()),
                      .configs = std::vector<ConfigId>(cells.size()),
                      .ruptureFaces = std::vector<std::uint8_t>(cells.size())};
  const auto groups = mesh.data(arrays.group);
  const auto boundaryTags = seissol::geometry::boundaryTagsOf(mesh, arrays);
#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    std::uint64_t dynamicRupture = 0;
    std::uint64_t freeSurfaceWithGravity = 0;

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto faceType = decodeFaceType(boundaryTags, cell, face, *faceMap_);
      dynamicRupture += (faceType == FaceType::DynamicRupture) ? 1 : 0;
      freeSurfaceWithGravity += (faceType == FaceType::FreeSurfaceGravity) ? 1 : 0;
    }

    // the configuration the cell computes in: a companion of the one of its group where it needs
    // one itself (its neighbours may ask for more once the mesh is partitioned), or a lower order
    const std::uint8_t variant = timesteps.variants.empty() ? 0 : timesteps.variants[cell];
    const auto config = runConfigs.configOfCell(groups[cell], variant & 3U, variant >> 3U);
    const auto costDynamicRupture = ruptureWeights[config] * dynamicRupture;
    const auto costDisplacement = vertexWeightFreeSurfaceWithGravity_ * freeSurfaceWithGravity;
    const auto costElement = elementWeights[config];
    const auto costWeight = !timesteps.weightAdjusted.empty() && timesteps.weightAdjusted[cell] != 0
                                ? weightAdjustedWeights[config]
                                : 0;
    cellCosts.costs[cell] = costElement + costDynamicRupture + costDisplacement + costWeight;
    cellCosts.configs[cell] = static_cast<ConfigId>(config);
    cellCosts.ruptureFaces[cell] = static_cast<std::uint8_t>(dynamicRupture);
  }
  return cellCosts;
}

} // namespace seissol::initializer
