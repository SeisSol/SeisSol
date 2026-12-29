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
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Core/TimeStepping/Layout/NeighborLinks.h"
#include "Simulation/Estimator.h"
#include "Simulation/InitProcedure/Features.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/Engine.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <algorithm>
#include <cassert>
#include <charconv>
#include <cstddef>
#include <mpi.h>
#include <numeric>
#include <string>
#include <system_error>
#include <utils/env.h>
#include <utils/logger.h>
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

/// Whether an output of the run writes what the cells integrate over time, or the strain, which it
/// takes from there.
bool needsIntegrals(const parameters::OutputParameters& output) {
  const auto waveFields = output.outputsOf<parameters::WaveFieldOutputParameters>();
  return std::ranges::any_of(waveFields, [](const auto* waveField) {
    return waveField->computeStrain ||
           std::ranges::any_of(waveField->integrationMask, [](const auto& mask) {
             return std::ranges::find(mask, true) != mask.end();
           });
  });
}

/// How the cells hold the simulations of the run, which the log and the summary of the run get.
SimulationSettings simulationSettings(seissol::SeisSol& seissolInstance) {
  const auto& seissolParams = seissolInstance.parameters();
  const auto& runConfigs = seissolParams.runConfigs;
  auto settings = SimulationSettings(needsIntegrals(seissolParams.output),
                                     runConfigs.simulationCount,
                                     configValue(runConfigs.config).numSimulations);
  // the samples of the material inside the cells, where the run takes them
  settings.materialNodal = seissolParams.wavePropagation.materialNodal;
  // the damage of the nodes of a cell, where each of them stops on its own
  settings.internalAtPoints = seissolParams.wavePropagation.damage.stop !=
                              seissol::initializer::parameters::DamageStop::Cell;
  // a flux buffer for every cell where one of this rank is weight-adjusted: the cells that are and
  // the ones that are not then share their clusters (see WeightAdjustable)
  settings.weightAdjusted =
      AnyWeightAdjustable &&
      std::ranges::any_of(seissolInstance.meshReader().getElements(),
                          [](const auto& element) { return element.weightAdjusted; });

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
  return settings;
}

} // namespace

void initLayout(seissol::SeisSol& seissolInstance) {
  logInfo() << "Begin init layout.";

  const auto& seissolParams = seissolInstance.parameters();
  const auto& runConfigs = seissolParams.runConfigs;
  auto& env = seissolInstance.env();
  auto& summary = seissolInstance.runSummary();

  // (the ladder of a single cluster is empty; the rates of the parameter file then change nothing)
  const auto effectiveRates = seissolInstance.getEffectiveClusterRates().empty()
                                  ? seissolParams.timeStepping.lts.getRate()
                                  : seissolInstance.getEffectiveClusterRates();
  const auto clusterLayout = ClusterLayout::fromMesh(
      effectiveRates, seissolInstance.meshReader(), seissolInstance.timestepScale(), true);
  summary["lts"] = ltsSection(clusterLayout);

  const auto settings = simulationSettings(seissolInstance);
  makeFeatures(seissolInstance, settings);

  auto& engine = seissolInstance.engine();
  engine.layOut(solver::EngineLayout{
      .mesh = seissolInstance.meshReader(),
      .configs = runConfigs,
      .clusters = clusterLayout,
      .simulations = settings,
      .wavePropagation = seissolParams.wavePropagation,
      // for the outputs on a thread of their own, which read the data while the device goes on
      .snapshots = keepOutputSnapshots(env),
      .combineLayers = [&](MeshLayout& layout, const LTSColorMap& colorMap) {
        return combineCells(layout,
                            colorMap,
                            runConfigs.configs(),
                            clusterLayout.globalClusterCount,
                            settings.copyCount(),
                            env,
                            summary["layers"]);
      }});
  engine.timeManager().registerCounters(seissolInstance.counters());

  logInfo() << "End init layout.";
}
} // namespace seissol::initializer::initprocedure
