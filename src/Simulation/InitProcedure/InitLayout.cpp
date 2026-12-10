// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "InitLayout.h"

#include "Alignment.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Json.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Parallel/Helper.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/Layout/CellLayout.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Simulation/Estimator.h"
#include "Simulation/InitProcedure/Features.h"
#include "Simulation/InitProcedure/Internal/Boundary.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/Buckets.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WaveClusterFactory.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <memory>
#include <string>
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

  // the cells in their layers, with their neighbors and what they keep for them
  const auto meshLayoutCopy =
      setupCells(meshReader, colors, copyCount, ltsStorage, backmap, cellOrder);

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
                                            .scratchpads = scratchpads});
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
