// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "InitLayout.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Json.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/Layout/CellLayout.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Core/TimeStepping/Layout/NeighborLinks.h"
#include "Simulation/Estimator.h"
#include "Simulation/InitProcedure/Features.h"
#include "Simulation/InitProcedure/Internal/Boundary.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/Buckets.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WaveClusterFactory.h"

#include <algorithm>
#include <cassert>
#include <charconv>
#include <cstddef>
#include <memory>
#include <mpi.h>
#include <numeric>
#include <string>
#include <system_error>
#include <utils/env.h>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>

namespace seissol::initializer::initprocedure {

namespace {

//! @brief The clusters of the run, for its summary.
json::Value ltsSection(const ClusterLayout& layout) {
  json::Value section;
  section["minimumTimestep"] = layout.minimumTimestep;
  section["rates"] = json::Value::arrayOf(layout.rates);
  if (layout.report.has_value()) {
    section["minimumCellTimestep"] = layout.report->minimumCellTimestep;
    section["wiggleFactor"] = layout.report->wiggleFactor;
    section["theoreticalSpeedup"]["elementwise"] = layout.report->elementwiseSpeedup;
    section["theoreticalSpeedup"]["clustered"] = layout.report->clusteredSpeedup;
  }
  auto& clusters = section["clusters"] = json::Value::array();
  for (std::size_t id = 0; id < layout.globalClusterCount; ++id) {
    auto& cluster = clusters.push(json::Value::object());
    cluster["id"] = id;
    cluster["timestep"] = layout.timestepRate(id);
    cluster["updateFactor"] = layout.clusterRate(id);
    if (layout.report.has_value()) {
      cluster["cells"] = layout.report->cells.at(id);
      cluster["dynamicRuptureFaces"] = layout.report->dynamicRuptureFaces.at(id);
    }
  }
  return section;
}

/**
 * SEISSOL_ICCOMBINE=auto: combines the copy and the interior cells of each time cluster where one
 * layer of both saves more per step than the halo exchange takes that the interior cells would
 * otherwise overlap: apart, the interior cells compute while the copy cells wait for the halo; in
 * one layer, all of them wait. What a layer costs comes from the proxy, for each configuration of
 * the run (see solver::measureLayerCost); how long the halo takes, from the links to the neighbor
 * ranks (see measureNeighborLinks) and the size of the trace of an integral of a ghost cell. A
 * saving counts only beyond the noise of the measurements, a few percent of the time of the
 * combined layer. The choice is the rank's own: combining leaves the halo as it is. Records the
 * measurements in `summary`. Collective.
 */
CombinedLayers combineByMeasurement(MeshLayout& layout,
                                    const LTSColorMap& colorMap,
                                    const std::vector<ConfigId>& configs,
                                    std::size_t copyCount,
                                    utils::Env& env,
                                    json::Value& summary) {
  if (!isDeviceOn() && useHostTaskGraph(env)) {
    logInfo() << "SEISSOL_ICCOMBINE=auto combines nothing in a task graph on the host "
                 "(SEISSOL_HOST_TASK_GRAPH): the proxy times the layers in parallel loops, whose "
                 "fixed part a task graph does not have.";
    return CombinedLayers{.copyLayers = std::vector<bool>(layout.size(), false), .moved = 0};
  }

  std::vector<solver::LayerCost> costs(builtConfigCount());
  for (const auto config : configs) {
    costs[config] = solver::measureLayerCost(config);
    const auto& points = costs[config].points();
    const auto& middle = points[points.size() / 2];
    const auto name = configName(configValue(config));
    logInfo() << "A step of a layer of" << name << "takes" << points.front().second * 1e6
              << "us with" << points.front().first << "cells," << middle.second * 1e6 << "us with"
              << middle.first << "and" << points.back().second * 1e6 << "us with"
              << points.back().first << "(median over the ranks).";
    auto& curve = summary["layerCost"][name] = json::Value::array();
    for (const auto& [cells, time] : points) {
      auto& point = curve.push(json::Value::object());
      point["cells"] = cells;
      point["time"] = time;
    }
  }

  const auto links = measureNeighborLinks(layout);
  // a ghost cell sends the trace of its integral on a face at least, of each copy of the cells
  std::vector<std::size_t> bytesPerCell(colorMap.size(), 0);
  for (std::size_t color = 0; color < colorMap.size(); ++color) {
    bytesPerCell[color] = dispatchConfig(colorMap.argument(color).config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      return kernels::SolverOf<Cfg>::FaceTraceSize * sizeof(Real<Cfg>) * copyCount;
    });
  }
  const auto halo = haloTimes(layout, colorMap, links, bytesPerCell);
  // per rank: the slowest of its neighbor ranks, and the longest halo of its clusters
  double latency = 0;
  for (const auto& [rank, link] : links) {
    latency = std::max(latency, link.latency);
  }
  const auto latencyOverRanks = statistics::parallelSummary(latency);
  const auto haloOverRanks =
      statistics::parallelSummary(halo.empty() ? 0.0 : *std::ranges::max_element(halo));
  summary["neighborLatency"] = monitoring::toJson(latencyOverRanks);
  summary["haloTime"] = monitoring::toJson(haloOverRanks);
  logInfo() << "The neighbor ranks answer after" << latencyOverRanks.median * 1e6
            << "us, and the halo of a cluster takes up to" << haloOverRanks.median * 1e6
            << "us (the slowest neighbor and the longest halo of a rank, median over the ranks).";

  // a saving counts beyond what the measurements tell apart: the time of a size varies by a few
  // percent from one measurement to the next, and a saving is the difference of three such times
  constexpr double Resolution = 0.05;
  return combineCopyInteriorWhere(
      layout,
      colorMap,
      [&](std::size_t copyColor, std::size_t copyCells, std::size_t interiorCells) {
        const auto config = colorMap.argument(copyColor).config;
        const auto& cost = costs[config];
        const auto saving = cost.combinedSaving(copyCells * copyCount, interiorCells * copyCount);
        const auto combinedTime = cost((copyCells + interiorCells) * copyCount);
        return saving > halo[copyColor] + Resolution * combinedTime;
      });
}

/**
 * Combines the copy and the interior cells of the `clusterCount` time clusters in `layout` as
 * SEISSOL_ICCOMBINE says: a number of cells for the layers of all configurations, or "auto" for a
 * choice by what a layer and the halo exchange cost on this machine (see combineByMeasurement());
 * nothing by default, and then the list of the result is empty. Records in `summary` what it did.
 * Collective.
 */
CombinedLayers combineCells(MeshLayout& layout,
                            const LTSColorMap& colorMap,
                            const std::vector<ConfigId>& configs,
                            std::size_t clusterCount,
                            std::size_t copyCount,
                            utils::Env& env,
                            json::Value& summary) {
  const auto setting = env.get<std::string>("ICCOMBINE", "0");
  const bool byMeasurement = setting == "auto";
  std::size_t threshold = 0;
  if (!byMeasurement) {
    // the whole value as a number of cells: no sign, nothing after the digits
    const auto* end = setting.data() + setting.size();
    const auto [parsed, error] = std::from_chars(setting.data(), end, threshold);
    if (error != std::errc{} || parsed != end) {
      logError() << "SEISSOL_ICCOMBINE has to be a number of cells or auto, not" << setting;
    }
  }
  summary["combine"] = setting;
  if (!byMeasurement && threshold == 0) {
    return {};
  }

  // the copy layers whose interior layer has cells: there, combining moves cells
  std::vector<bool> withInterior(colorMap.size(), false);
  for (std::size_t color = 0; color < colorMap.size(); ++color) {
    auto id = colorMap.argument(color);
    if (id.halo == HaloType::Copy) {
      id.halo = HaloType::Interior;
      withInterior[color] = !layout[colorMap.colorId(id)].cellMap.empty();
    }
  }
  auto combinedLayers =
      byMeasurement ? combineByMeasurement(layout, colorMap, configs, copyCount, env, summary)
                    : combineCopyInterior(layout,
                                          colorMap,
                                          std::vector<std::size_t>(builtConfigCount(), threshold));

  // per time cluster, over all ranks: its copy layers next to interior cells, and those of them
  // that took these
  std::vector<std::size_t> candidates(clusterCount, 0);
  std::vector<std::size_t> combined(clusterCount, 0);
  for (std::size_t color = 0; color < colorMap.size(); ++color) {
    if (withInterior[color]) {
      const auto cluster = colorMap.argument(color).lts;
      ++candidates[cluster];
      if (combinedLayers.copyLayers[color]) {
        ++combined[cluster];
      }
    }
  }
  Mpi::mpi.allreduceContainer(candidates, MPI_SUM);
  Mpi::mpi.allreduceContainer(combined, MPI_SUM);
  const auto moved = std::accumulate(combined.begin(), combined.end(), std::size_t{0});
  std::string perCluster;
  auto& clusters = summary["clusters"] = json::Value::array();
  for (std::size_t cluster = 0; cluster < candidates.size(); ++cluster) {
    perCluster += (cluster == 0 ? "" : ", ") + std::to_string(cluster) + ": " +
                  std::to_string(combined[cluster]) + "/" + std::to_string(candidates[cluster]);
    auto& entry = clusters.push(json::Value::object());
    entry["id"] = cluster;
    entry["withInterior"] = candidates[cluster];
    entry["combined"] = combined[cluster];
  }
  logInfo() << "Combined the copy and interior cells of" << moved << utils::nospace
            << "clusters over all ranks (SEISSOL_ICCOMBINE=" << setting.c_str()
            << "); per time cluster, of those with interior cells: " << perCluster.c_str() << ".";
  return combinedLayers;
}

void setupMemory(seissol::SeisSol& seissolInstance) {
  const auto& seissolParams = seissolInstance.parameters();
  const auto& meshReader = seissolInstance.meshReader();

  logInfo() << "Determining cell colors...";

  // Mesh readers that never construct LtsWeights (e.g. the cube generator) leave the channel
  // unset; those produce a single cluster, so falling back to the parameter vector is safe.
  const auto effectiveRates = seissolInstance.getEffectiveClusterRates().empty()
                                  ? seissolParams.timeStepping.lts.getRate()
                                  : seissolInstance.getEffectiveClusterRates();

  const auto clusterLayout = ClusterLayout::fromMesh(
      effectiveRates, seissolInstance.meshReader(), seissolInstance.timestepScale(), true);

  seissolInstance.memoryManager().setClusterLayout(clusterLayout);
  seissolInstance.runSummary()["lts"] = ltsSection(clusterLayout);

  // every cell computes in the configuration of its mesh group or in a companion of it, ghost
  // cells included
  const auto& runConfigs = seissolParams.runConfigs;
  const auto colorMap =
      cellColorMap(clusterLayout.globalClusterCount, runConfigs.configsWithCompanions());
  const auto colors = colorCells(meshReader, colorMap, runConfigs);

  // the time integrals of the cells, for the wave field outputs that write them or the strain
  const auto waveFields =
      seissolParams.output.outputsOf<seissol::initializer::parameters::WaveFieldOutputParameters>();
  const auto needsIntegration = std::ranges::any_of(waveFields, [](const auto* waveField) {
    return waveField->computeStrain ||
           std::ranges::any_of(waveField->integrationMask, [](const auto& mask) {
             return std::ranges::find(mask, true) != mask.end();
           });
  });
  auto settings = SimulationSettings(
      needsIntegration, runConfigs.simulationCount, configValue(runConfigs.config).numSimulations);
  // the samples of the material inside the cells, where the run takes them
  settings.materialNodal = seissolParams.wavePropagation.materialNodal;
  // a flux buffer for every cell where one of this rank is weight-adjusted: the cells that are and
  // the ones that are not then share their clusters (see WeightAdjustable)
  settings.weightAdjusted =
      AnyWeightAdjustable && std::ranges::any_of(meshReader.getElements(), [](const auto& element) {
        return element.weightAdjusted;
      });

  seissolInstance.memoryManager().setSimulationSettings(settings);

  // if we need more simulations than the cells fuse, use copies of the cells for the others
  const auto copyCount = settings.copyCount();
  auto& simulations = seissolInstance.runSummary()["simulations"];
  simulations["count"] = settings.simulationCount;
  simulations["fused"] = settings.fusedCount;
  simulations["copies"] = copyCount;
  logInfo() << "Simulations:" << settings.simulationCount << "in" << copyCount
            << "copies of the cells, which fuse" << settings.fusedCount << "simulations each.";
  if (copyCount * settings.fusedCount > settings.simulationCount) {
    logInfo() << "The last" << copyCount * settings.fusedCount - settings.simulationCount
              << "fused simulations only fill up the last copy; they are not written.";
  }

  // the features of the run
  auto& memoryManager = seissolInstance.memoryManager();
  makeFeatures(seissolInstance, settings);
  auto& features = seissolInstance.features();

  auto& ltsStorage = memoryManager.ltsStorage();
  auto& backmap = memoryManager.backmap();
  LTS::addTo(ltsStorage);
  LTS::addWavePropagation(ltsStorage, settings);
  for (auto& feature : features) {
    feature->addStorage(ltsStorage);
  }
  ltsStorage.setName("cluster");
  ltsStorage.setLayerCount(colorMap);
  // for the outputs on a thread of their own, which read the data while the device goes on
  ltsStorage.setSnapshots(keepOutputSnapshots(seissolInstance.env()));
  ltsStorage.fixate();

  // the order of the cells within the interior layers (CellOrder)
  const auto cellOrderName = seissolInstance.env().get<std::string>("CELL_ORDER", "morton");
  auto cellOrder = CellOrder::Morton;
  if (cellOrderName == "file") {
    cellOrder = CellOrder::File;
  } else if (cellOrderName != "morton") {
    logError() << "SEISSOL_CELL_ORDER is" << cellOrderName << "; it takes morton or file.";
  }
  logInfo() << "Cells within the interior layers:"
            << (cellOrder == CellOrder::Morton ? "along a Morton curve of their centroids"
                                               : "in the mesh's order");

  logInfo() << "Creating mesh layout...";
  auto meshLayout = layoutCells(colors.cells, colors.ghostCells, colorMap, meshReader, cellOrder);
  const auto combinedLayers = combineCells(meshLayout,
                                           colorMap,
                                           runConfigs.configs(),
                                           clusterLayout.globalClusterCount,
                                           copyCount,
                                           seissolInstance.env(),
                                           seissolInstance.runSummary()["layers"]);

  // the cells in their layers, with their neighbors and what they keep for them
  const auto meshLayoutCopy = setupCells(meshReader, meshLayout, copyCount, ltsStorage, backmap);

  // what the features note on the cells, e.g. which of them may yield
  for (auto& feature : features) {
    feature->layoutCells(ltsStorage);
  }

  // the faces of the features in storages of their own, e.g. those of the faults
  const auto scratchpads =
      useScratchpadPerLayer(seissolInstance.env()) || useConcurrentClusters(seissolInstance.env())
          ? initializer::ScratchpadSharing::PerLayer
          : initializer::ScratchpadSharing::Shared;
  for (auto& feature : features) {
    feature->layoutFaces(solver::FaceLayout{.mesh = meshReader,
                                            .colors = colors,
                                            .colorMap = colorMap,
                                            .cells = ltsStorage,
                                            .backmap = backmap,
                                            .copyCount = copyCount,
                                            .scratchpads = scratchpads,
                                            .combined = combinedLayers});
  }

  // the faces of the boundary conditions that keep data of their own, a storage per face type,
  // before the clusters, which compute with them
  internal::initBoundaryStorages(memoryManager.boundaryStorages(), ltsStorage);

  // pass 4: correct LTS setup, again. Do bucket setup, determine communication datastructures
  logInfo() << "Setting up data exchange and face displacements (buckets)...";
  const auto haloCommunication = bucketsAndCommunication(ltsStorage, meshLayoutCopy);

  logInfo() << "Setting up kernel clusters...";
  // the clusters of the faces of the features, e.g. of the dynamic rupture
  std::vector<seissol::solver::FaceClusterFactory*> faceClusters;
  for (auto& feature : features) {
    if (auto* factory = feature->faceClusters(); factory != nullptr) {
      faceClusters.push_back(factory);
    }
  }
  // the clusters of the cells, with the numerics of the wave propagation
  seissol::solver::WaveClusterFactory cellClusters(
      seissolInstance,
      memoryManager.globalDataStore(),
      seissolParams.runConfigs.configsWithCompanions(),
      memoryManager.initialConditions(),
      seissolParams.wavePropagation.gravitationalAcceleration,
      &memoryManager.boundaryStorages(),
      &memoryManager.surfaceStorage(),
      [&seissolInstance](std::size_t cells) { return seissolInstance.executionPlace(cells); });
  seissolInstance.timeManager().addClusters(
      clusterLayout, haloCommunication, ltsStorage, cellClusters, faceClusters);
  seissolInstance.timeManager().registerCounters(seissolInstance.counters());

  // the work of the features on the clusters of the cells
  for (auto& feature : features) {
    feature->addStages(seissolInstance.timeManager(), ltsStorage);
  }

  seissolInstance.dofSync().setup(meshLayoutCopy, &ltsStorage);
}

/**
 * Decides which clusters run on the host; before the clusters get set up, which fix their executor.
 */
void hostDeviceCoexecution(seissol::SeisSol& seissolInstance) {
  if constexpr (isDeviceOn()) {
    logInfo() << "Determine Host-Device switchpoint";

    const auto hdswitch = seissolInstance.env().get<std::string>("DEVICE_HOST_SWITCH", "none");
    bool hdenabled = false;
    if (hdswitch == "none") {
      hdenabled = false;
      logInfo() << "No host-device switching. Everything runs on the GPU.";
    } else if (hdswitch == "auto") {
      hdenabled = true;
      logInfo() << "Automatic host-device switchpoint detection.";
      const auto hdswitchInt = solver::hostDeviceSwitch();
      seissolInstance.setExecutionPlaceCutoff(hdswitchInt);
    } else {
      hdenabled = true;
      const auto hdswitchInt = utils::StringUtils::parse<int>(hdswitch);
      logInfo() << "Manual host-device cutoff set to" << hdswitchInt << ".";
      seissolInstance.setExecutionPlaceCutoff(hdswitchInt);
    }

    const bool usmDefault = useUSM();

    if (!usmDefault && hdenabled) {
      logWarning() << "Using the host-device execution without unified memory is not fully "
                      "supported yet; expect incorrect results. SEISSOL_USM=1 enables unified "
                      "memory.";
    }
  }
}

} // namespace

void initLayout(seissol::SeisSol& seissolInstance) {
  logInfo() << "Begin init layout.";

  hostDeviceCoexecution(seissolInstance);

  setupMemory(seissolInstance);

  logInfo() << "End init layout.";
}
} // namespace seissol::initializer::initprocedure
