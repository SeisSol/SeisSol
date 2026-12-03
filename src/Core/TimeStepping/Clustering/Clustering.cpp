// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/TimeStepping/Clustering/Clustering.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/TimeStepping/Clustering/ClusterLadder.h"
#include "Core/TimeStepping/Clustering/ClusterSmoother.h"
#include "Core/TimeStepping/Clustering/ClusteringCost.h"
#include "Core/TimeStepping/Clustering/ClusteringEvaluator.h"
#include "Core/TimeStepping/Clustering/GridLadderSearch.h"
#include "Core/TimeStepping/Clustering/LadderSearch.h"
#include "Core/TimeStepping/Clustering/LatticeDpSearch.h"
#include "Core/TimeStepping/Layout/GlobalTimestep.h"
#include "Simulation/ParameterDB.h"
#include "Simulation/Parameters/LtsParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Solver.h"

#include <PUML/Downward.h>
#include <algorithm>
#include <array>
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

namespace {
/// What a weight-adjusted and a curved cell add to the work of a cell whose faces are all regular,
/// in proportion to it, as the time clusters count the work (TimeCluster::computeFlops).
auto extraWorkOfCells() -> std::pair<double, double> {
  const kernels::Spacetime spacetime{};
  const kernels::Local local{};
  const kernels::Neighbor neighbor{};
  std::array<FaceType, Cell::NumFaces> faceTypes{};
  faceTypes.fill(FaceType::Regular);
  const std::array<CellDRMapping, Cell::NumFaces> drMapping{};
  const auto regular =
      spacetime.metrics() + local.metrics(faceTypes) + neighbor.metrics(faceTypes, drMapping).first;
  const auto share = [&](const PerformanceEstimate& extra) {
    return regular.hardwareFlop == 0 ? 0.0
                                     : static_cast<double>(extra.hardwareFlop) /
                                           static_cast<double>(regular.hardwareFlop);
  };
  return {share(neighbor.weightAdjustMetrics()), share(local.curvedMetrics(faceTypes))};
}
} // namespace

Clustering::Clustering(const ClusteringConfig& config, seissol::SeisSol& seissolInstance)
    : seissolInstance_(seissolInstance), rate_(config.rate),
      vertexWeightElement_(config.vertexWeightElement),
      vertexWeightDynamicRupture_(config.vertexWeightDynamicRupture),
      vertexWeightFreeSurfaceWithGravity_(config.vertexWeightFreeSurfaceWithGravity),
      boundaryFormat_(config.boundaryFormat), faceMap_(config.faceMap) {
  const auto [weightAdjusted, curved] = extraWorkOfCells();
  const auto element = static_cast<double>(vertexWeightElement_);
  vertexWeightWeightAdjusted_ = static_cast<std::uint64_t>(std::llround(element * weightAdjusted));
  vertexWeightCurved_ = static_cast<std::uint64_t>(std::llround(element * curved));
  if (vertexWeightWeightAdjusted_ > 0 || vertexWeightCurved_ > 0) {
    logInfo() << "A weight-adjusted cell weighs" << vertexWeightWeightAdjusted_ << "more than the"
              << vertexWeightElement_ << "of an element, and a curved one" << vertexWeightCurved_
              << "more on top.";
  }
}

const ClusteringResult&
    Clustering::compute(const seissol::geometry::PumlMesh& meshTopology,
                        const seissol::geometry::PumlMesh& meshGeometry,
                        const std::vector<seissol::geometry::VertexOrder>& vertexOrders) {
  bool continueComputation = true;
  if (!model::MaterialT::SupportsLTS) {
    logInfo() << "The material" << model::MaterialT::Text
              << "does not support LTS. Switching to GTS.";
    continueComputation = false;
  }
  if (rate_.empty() || (rate_.size() == 1 && rate_[0] == 1)) {
    logInfo() << "GTS has been selected.";
    continueComputation = false;
  }

  logInfo() << "Computing LTS weights.";

  auto details = computeTimesteps(CellToVertexArray::fromPUML(meshGeometry, vertexOrders),
                                  seissolInstance_.parameters());
  auto cellCosts = computeCostsPerTimestep(meshTopology, details);

  const auto& ltsParameters = seissolInstance_.parameters().timeStepping.lts;
  // getMaxNumberOfClusters() is validated to be positive, so the decrement cannot wrap
  auto maxClusterIdToEnforce = static_cast<std::size_t>(ltsParameters.getMaxNumberOfClusters()) - 1;

  if (!continueComputation) {
    // enforce GTS
    maxClusterIdToEnforce = 0;
  }

  // Scoped: the evaluator borrows `details` and `cellCosts`, which are moved into the result
  // once it is gone.
  ClusteringEvaluator evaluator(meshTopology,
                                boundaryFormat_,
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

    const SearchConstraints constraints{ltsParameters.getWiggleFactorMinimum(),
                                        ltsParameters.getWiggleFactorStepsize(),
                                        maxClusterIdToEnforce,
                                        ltsParameters.isAutoMergeUsed(),
                                        ltsParameters.getAllowedPerformanceLossRatioAutoMerge(),
                                        autoMergeBaseline,
                                        ltsParameters.getClusterCostModel(),
                                        ltsParameters.getMaxRate()};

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

  result_ = ClusteringResult{std::move(clusterIds),
                             std::move(effectiveRates),
                             wiggleFactor,
                             std::move(cellCosts),
                             std::move(details)};
  return result_;
}

std::vector<std::uint64_t>
    Clustering::computeCostsPerTimestep(const seissol::geometry::PumlMesh& mesh,
                                        const GlobalTimestep& timesteps) const {
  const auto& cells = mesh.cells();
  assert(timesteps.weightAdjusted.size() == cells.size());
  assert(timesteps.curved.size() == cells.size());

  std::vector<std::uint64_t> cellCosts(cells.size());
  const void* boundaryCond = seissol::geometry::boundaryTagsOf(mesh, boundaryFormat_);
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    std::uint64_t dynamicRupture = 0;
    std::uint64_t freeSurfaceWithGravity = 0;

    PUML::LocalId faceids[Cell::NumFaces];
    PUML::Downward::faces(mesh, cells[cell], faceids);

    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto faceType = decodeFaceType(boundaryCond, cell, face, boundaryFormat_, *faceMap_);
      dynamicRupture += (faceType == FaceType::DynamicRupture) ? 1 : 0;
      freeSurfaceWithGravity += (faceType == FaceType::FreeSurfaceGravity) ? 1 : 0;
    }

    const auto costDynamicRupture = vertexWeightDynamicRupture_ * dynamicRupture;
    const auto costDisplacement = vertexWeightFreeSurfaceWithGravity_ * freeSurfaceWithGravity;
    // a curved cell is weight-adjusted as well
    const auto costWeight =
        (timesteps.weightAdjusted[cell] != 0 ? vertexWeightWeightAdjusted_ : 0) +
        (timesteps.curved[cell] != 0 ? vertexWeightCurved_ : 0);
    cellCosts[cell] = vertexWeightElement_ + costDynamicRupture + costDisplacement + costWeight;
  }
  return cellCosts;
}

} // namespace seissol::initializer
