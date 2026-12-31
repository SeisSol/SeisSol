// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Engine.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Helper.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/Layout/CellLayout.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "WavePropagation/Setup/BoundaryMappings.h"
#include "WavePropagation/Setup/Buckets.h"
#include "WavePropagation/Setup/CellLocalMatrices.h"
#include "WavePropagation/Setup/DeviceBatches.h"
#include "WavePropagation/Setup/FaceStorages.h"
#include "WavePropagation/Solver/IntegralExchange.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WaveClusterFactory.h"

#include <memory>
#include <string>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif // ACL_DEVICE

namespace seissol::solver {

namespace {

/// The order of the cells within the interior layers, from the environment (SEISSOL_CELL_ORDER).
initializer::CellOrder cellOrder(utils::Env& env) {
  const auto name = env.get<std::string>("CELL_ORDER", "morton");
  auto order = initializer::CellOrder::Morton;
  if (name == "file") {
    order = initializer::CellOrder::File;
  } else if (name != "morton") {
    logError() << "SEISSOL_CELL_ORDER is" << name << "; it takes morton or file.";
  }
  logInfo() << "Cells within the interior layers:"
            << (order == initializer::CellOrder::Morton ? "along a Morton curve of their centroids"
                                                        : "in the mesh's order");
  return order;
}

/// How the layers of a storage share their scratchpads on a device: clusters that run concurrently
/// there need scratchpads of their own.
initializer::ScratchpadSharing scratchpadSharing(utils::Env& env) {
  return useScratchpadPerLayer(env) || useConcurrentClusters(env)
             ? initializer::ScratchpadSharing::PerLayer
             : initializer::ScratchpadSharing::Shared;
}

/// How the correction of the cells runs on a device.
recording::CorrectionForm correctionForm(utils::Env& env) {
  recording::CorrectionForm form;
  form.joinsSteps = cellsToJoin(env) > 0;
  if (scratchpadSharing(env) == initializer::ScratchpadSharing::PerLayer) {
    form.leastIntegralReaders = cellsToReadIntegrals(env);
  }
  return form;
}

} // namespace

Engine::Engine(RunContext& run)
    : run_(run), initialConditions_(builtConfigCount()),
      timeManager_(run, [this](initializer::AllocationPlace place) { synchronizeTo(place); }) {}

Engine::~Engine() { timeManager_.freeDynamicResources(); }

void Engine::addFeature(std::unique_ptr<Feature> feature) {
  features_.push_back(std::move(feature));
}

void Engine::layOut(const EngineLayout& layout) {
  mesh_ = &layout.mesh;
  const auto& clusters = clusterLayout_.emplace(layout.clusters);
  const auto& settings = simulationSettings_.emplace(layout.simulations);
  wavePropagation_ = layout.wavePropagation;
  // those of the mesh groups, and their companions, for the cells that need one
  const auto configs = layout.configs.configsWithCompanions();

  // the global data of the configurations, on a device there as well
  for (const auto config : configs) {
    dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      initializer::GlobalDataInitializerOnHost::init<Cfg>(
          globalData_.onHost<Cfg>(), allocator_, memory::Memkind::Standard);
      if constexpr (isDeviceOn()) {
        initializer::GlobalDataInitializerOnDevice::init<Cfg>(
            globalData_.onDevice<Cfg>(), allocator_, memory::Memkind::DeviceGlobalMemory);
      }
    });
  }

  // every cell computes in the configuration of its mesh group or in a companion of it, ghost
  // cells included
  logInfo() << "Determining cell colors...";
  const auto colorMap = initializer::cellColorMap(clusters.globalClusterCount, configs);
  const auto colors = initializer::colorCells(layout.mesh, colorMap, layout.configs);

  // the variables of the cells: those of the wave propagation, and those of the features
  LTS::addTo(ltsStorage_);
  LTS::addWavePropagation(ltsStorage_, settings);
  for (const auto& feature : features_) {
    feature->addStorage(ltsStorage_);
  }
  ltsStorage_.setName("cluster");
  ltsStorage_.setLayerCount(colorMap);
  ltsStorage_.setSnapshots(layout.snapshots);
  ltsStorage_.fixate();

  logInfo() << "Creating mesh layout...";
  auto meshLayout = initializer::layoutCells(
      colors.cells, colors.ghostCells, colorMap, layout.mesh, cellOrder(run_.env()));
  const auto combinedLayers = layout.combineLayers ? layout.combineLayers(meshLayout, colorMap)
                                                   : initializer::CombinedLayers{};

  // the cells in their layers, with their neighbors and what they keep for them
  const auto copyCount = settings.copyCount();
  const auto cellLayout =
      initializer::setupCells(layout.mesh, meshLayout, clusters, copyCount, ltsStorage_, backmap_);

  // what the features note on the cells, e.g. which of them may yield
  for (const auto& feature : features_) {
    feature->layoutCells(ltsStorage_);
  }

  // the faces of the features in storages of their own, e.g. those of the faults
  for (const auto& feature : features_) {
    feature->layoutFaces(FaceLayout{.mesh = layout.mesh,
                                    .colors = colors,
                                    .colorMap = colorMap,
                                    .cells = ltsStorage_,
                                    .backmap = backmap_,
                                    .copyCount = copyCount,
                                    .scratchpads = scratchpadSharing(run_.env()),
                                    .combined = combinedLayers});
  }

  // the faces of the boundary conditions that keep data of their own, before the clusters, which
  // compute with them
  initializer::initBoundaryStorages(boundaryStorages_, ltsStorage_);

  logInfo() << "Setting up data exchange and face displacements (buckets)...";
  const auto halo = initializer::bucketsAndCommunication(ltsStorage_, cellLayout);

  logInfo() << "Setting up kernel clusters...";
  // the clusters of the faces of the features, e.g. of the dynamic rupture
  std::vector<FaceClusterFactory*> faceClusters;
  for (const auto& feature : features_) {
    if (auto* factory = feature->faceClusters(); factory != nullptr) {
      faceClusters.push_back(factory);
    }
  }
  // the clusters of the cells, with the numerics of the wave propagation
  WaveClusterFactory cellClusters(run_,
                                  globalData_,
                                  configs,
                                  initialConditions_,
                                  wavePropagation_.gravitationalAcceleration,
                                  &boundaryStorages_,
                                  &surfaceStorage_);
  timeManager_.addClusters(clusters, halo, ltsStorage_, cellClusters, faceClusters);

  // the work of the features on the clusters of the cells
  for (const auto& feature : features_) {
    feature->addStages(timeManager_, ltsStorage_);
  }

  dofSync_.setup(cellLayout, &ltsStorage_);
}

void Engine::initModel(const EngineModel& model) {
  [[maybe_unused]] const auto correction = correctionForm(run_.env());
  if constexpr (isDeviceOn()) {
    // the scratchpads of the cells, whose sizes depend on what the cells keep for their neighbors
    initializer::sizeWavePropagationScratchpads(ltsStorage_, correction);
    for (const auto& feature : features_) {
      feature->sizeScratchpads(ltsStorage_);
    }
    ltsStorage_.allocateScratchPads(scratchpadSharing(run_.env()));
  }

  // the faces with a displacement, which the materials of their cells tell (those of the boundary
  // conditions are laid out with the cells)
  logInfo() << "Setting up the faces of the boundary conditions and of the surface...";
  initializer::initSurfaceStorage(
      surfaceStorage_, ltsStorage_, freeSurfaceIntegrator_, model.isWritten);
  // (with the maps of the Dirichlet faces, which the flux solvers absorb)
  initializer::initializeBoundaryMappings(*mesh_,
                                          model.dirichletConditions,
                                          model.conditionOfSimulation,
                                          ltsStorage_,
                                          boundaryStorages_);

  logInfo() << "Setting up the matrices of the cells...";
  initializer::initializeCellLocalMatrices(*mesh_,
                                           ltsStorage_,
                                           &boundaryStorages_,
                                           clusterLayout_.value(),
                                           wavePropagation_,
                                           model.faceSamples);

  // what the features take from the model, e.g. the matrices of the faces of the faults
  for (const auto& feature : features_) {
    feature->initModel(*mesh_, ltsStorage_, backmap_);
  }

  if constexpr (isDeviceOn()) {
    // the batches of the wave propagation, and those of the features
    initializer::recordWavePropagation(ltsStorage_,
                                       wavePropagation_.gravitationalAcceleration,
                                       &boundaryStorages_,
                                       &surfaceStorage_,
                                       correction);
    initializer::logIntegralReaders(ltsStorage_, correction);
    for (const auto& feature : features_) {
      feature->recordBatches(ltsStorage_);
    }
  }
}

void Engine::synchronizeTo(initializer::AllocationPlace place) {
  if constexpr (isDeviceOn()) {
    logInfo() << "Synchronizing data..."
              << (place == initializer::AllocationPlace::Device ? "(host->device)"
                                                                : "(device->host)");
    void* stream = nullptr;
#ifdef ACL_DEVICE
    const auto& device = device::DeviceInstance::instance();
    stream = device.api().getDefaultStream();
#endif
    ltsStorage_.synchronizeTo(place, stream);
    boundaryStorages_.synchronizeTo(place, stream);
    surfaceStorage_.synchronizeTo(place, stream);
    for (const auto& feature : features_) {
      feature->synchronizeTo(place, stream);
    }
#ifdef ACL_DEVICE
    device.api().syncDefaultStreamWithHost();
#endif
  }
}

} // namespace seissol::solver
