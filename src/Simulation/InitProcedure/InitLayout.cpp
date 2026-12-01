// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "InitLayout.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Json.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Helper.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Layout/CellLayout.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Features/DynamicRupture/Solver/DynamicRuptureFeature.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/Plasticity/Solver/PlasticityFeature.h"
#include "Simulation/Estimator.h"
#include "Simulation/InitProcedure/Internal/Scratchpads.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/IntegrationFeature.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Setup/Buckets.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WaveClusterFactory.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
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

  // every cell computes in the configuration of its mesh group, ghost cells included
  const auto& runConfigs = seissolParams.runConfigs;
  const auto colorMap = cellColorMap(clusterLayout.globalClusterCount, runConfigs.configs());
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
  const auto settings = SimulationSettings(seissolParams.plasticity.enabled,
                                           needsIntegration,
                                           runConfigs.simulationCount,
                                           configValue(runConfigs.config).numSimulations);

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

  // the features of the run, in the order their work runs in: e.g. the plasticity before the time
  // integral of the DOFs for the outputs, which integrates the DOFs after the plasticity
  auto& memoryManager = seissolInstance.memoryManager();
  auto& features = seissolInstance.features();
  features.clear();
  features.push_back(std::make_unique<seissol::kernels::PlasticityFeature>(
      seissolInstance, seissolParams.plasticity, memoryManager.globalDataStore()));
  features.push_back(std::make_unique<seissol::kernels::IntegrationFeature>(settings.integrate));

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

  // the cells in their layers, with their neighbors and what they keep for them
  const auto meshLayoutCopy = setupCells(meshReader, colors, copyCount, ltsStorage, backmap);

  if (seissolParams.plasticity.enabled) {
    // remove disabled plasticity groups from the list, and the cells of a material without the
    // stresses of a solid, where nothing yields
    const auto& pdis = seissolParams.plasticity.disabledGroups;
    for (auto& layer : ltsStorage.leaves(Ghost)) {
      const std::size_t size = layer.size();
      auto* cellInfo = layer.var<LTS::CellInformation>();
      const auto* cellInfo2 = layer.var<LTS::SecondaryInformation>();
      const bool supported = dispatchConfig(layer.getIdentifier().config, [](auto config) {
        return model::MaterialOf<decltype(config)>::SupportsPlasticity;
      });

#pragma omp parallel for schedule(static)
      for (std::size_t i = 0; i < size; ++i) {
        cellInfo[i].plasticityEnabled = supported && !pdis.contains(cellInfo2[i].group);
      }
    }
  }

  seissolInstance.memoryManager().initializeFrictionLaw();

  logInfo() << "Setting up DR...";

  const auto drLayout = layoutDR(colors.cells, colors.ghostCells, colorMap, meshReader);

  auto& drStorage = seissolInstance.memoryManager().drStorage();

  drStorage.setName("dr");

  /// Dynamic rupture storage
  seissolInstance.memoryManager().drDescriptor().addTo(drStorage);

  // a face of the fault is the face of its plus side, which may be a ghost cell: then the minus
  // side is on this rank, with the ghost cell as its neighbor; in the order of the fault and of the
  // copies of the cells
  const auto& fault = meshReader.getFault();
  std::vector<std::vector<FaceOfCell>> faultFaces(colorMap.size());
  for (std::size_t color = 0; color < colorMap.size(); ++color) {
    faultFaces[color].reserve(drLayout[color].size() * copyCount);
    for (const auto meshFace : drLayout[color]) {
      const auto& face = fault[meshFace];
      const auto side = static_cast<std::uint8_t>(face.side);
      for (std::size_t copy = 0; copy < copyCount; ++copy) {
        if (face.element.hasValue()) {
          faultFaces[color].push_back(
              FaceOfCell{.cell = backmap.get(face.element.value(), copy), .side = side});
        } else {
          const auto minus = backmap.get(face.neighborElement.value(), copy);
          const auto neighborSide = static_cast<std::uint8_t>(face.neighborSide);
          const auto plus =
              ltsStorage.lookup<LTS::SecondaryInformation>(minus).faceNeighbors[neighborSide];
          faultFaces[color].push_back(FaceOfCell{.cell = plus, .side = side});
        }
      }
    }
  }
  layoutFaces(ltsStorage, drStorage, faultFaces);

  auto& drBackmap = seissolInstance.memoryManager().drBackmap();
  drBackmap.setSize(fault.size(), copyCount);

  const auto* zeroDR = drStorage.var<DynamicRupture::FaceInformation>();
  for (auto& layer : drStorage.leaves()) {
    auto* zeroDRLayer = layer.var<DynamicRupture::FaceInformation>();
    assert(layer.getIdentifier().halo != HaloType::Ghost || layer.size() == 0);
    for (std::size_t i = 0; i < layer.size(); ++i) {
      const auto cell = i / copyCount;
      const auto copy = i % copyCount;
      zeroDRLayer[i].meshFace = drLayout[layer.id()][cell];
      zeroDRLayer[i].copy = copy;
      drBackmap.addElement(layer.id(), zeroDR, zeroDRLayer, drLayout[layer.id()][cell], copy, i);
    }
  }

  if constexpr (isDeviceOn()) {
    seissol::initializer::internal::deriveRequiredScratchpadMemoryForDr(drStorage);
    drStorage.allocateScratchPads(useScratchpadPerLayer(seissolInstance.env()) ||
                                          useConcurrentClusters(seissolInstance.env())
                                      ? initializer::ScratchpadSharing::PerLayer
                                      : initializer::ScratchpadSharing::Shared);
  }

  // pass 4: correct LTS setup, again. Do bucket setup, determine communication datastructures
  logInfo() << "Setting up data exchange and face displacements (buckets)...";
  const auto haloCommunication = bucketsAndCommunication(ltsStorage, meshLayoutCopy);

  logInfo() << "Setting up kernel clusters...";
  // the dynamic rupture, once its friction law and its outputs exist
  features.push_back(
      std::make_unique<seissol::dr::DynamicRuptureFeature>(seissolInstance,
                                                           memoryManager.drStorage(),
                                                           memoryManager.drDescriptor(),
                                                           settings.copyCount(),
                                                           memoryManager.globalDataStore(),
                                                           memoryManager.frictionLaw(),
                                                           memoryManager.frictionLawDevice(),
                                                           memoryManager.faultOutputManager(),
                                                           seissolParams.timeStepping.endTime));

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
      seissolParams.runConfigs.configs(),
      memoryManager.initialConditions(),
      seissolParams.wavePropagation.gravitationalAcceleration,
      [&seissolInstance](std::size_t cells) { return seissolInstance.executionPlace(cells); });
  seissolInstance.timeManager().addClusters(
      clusterLayout, haloCommunication, ltsStorage, cellClusters, faceClusters);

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
