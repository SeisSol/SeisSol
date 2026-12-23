// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Sebastian Rettenberger

#include "TimeManager.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Common/Iterator.h"
#include "Core/Common/Json.h"
#include "Core/Common/Typedefs.h"
#include "Core/Common/Unit.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/HostData.h"
#include "Core/Memory/HostSnapshot.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Monitoring/DeviceTimeline.h"
#include "Core/Monitoring/DeviceTimer.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Monitoring/Watchdog.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/OpenMP.h"
#include "Core/Parallel/Runtime/HostActor.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/Parallel/Trace.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Clustering/ClusteringWriter.h"
#include "Core/TimeStepping/Compute/CellCluster.h"
#include "Core/TimeStepping/Compute/CellClusterFactory.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Core/TimeStepping/Compute/ClusterStage.h"
#include "Core/TimeStepping/Compute/ComputeCluster.h"
#include "Core/TimeStepping/Compute/FaceCluster.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Halo/CommunicationManager.h"
#include "Core/TimeStepping/Halo/GhostCluster.h"
#include "Core/TimeStepping/Halo/HaloCheck.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Halo/TaskHaloTransport.h"
#include "Core/TimeStepping/HaloTransportFactory.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Plan/SuperStepRecorder.h"
#include "Core/TimeStepping/Plan/TimeSteppingPlan.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <memory>
#include <mpi.h>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/AbstractAPI.h>
#include <Device/device.h>
#endif

namespace seissol::solver {

TimeManager::TimeManager(RunContext& run,
                         std::function<void(initializer::AllocationPlace)> synchronizeStorages)
    : run_(run), synchronizeStorages_(std::move(synchronizeStorages)),
      actorStateStatisticsManager_(loopStatistics_) {
  loopStatistics_.addRegion("computeLocalIntegration");
  loopStatistics_.addRegion("computeNeighboringIntegration");
  loopStatistics_.addRegion("computeDynamicRupture");
  loopStatistics_.addRegion("computePointSources");
}

TimeManager::~TimeManager() = default;

namespace {

/// by the colors of two layers of cells
using LayerPairs = std::vector<std::vector<bool>>;

/**
 * By the colors of a layer of this rank and of any layer, whether a cell of the first one has a
 * face neighbor in the second one. The cells read only what their face neighbors write, so only the
 * clusters of such layers have to wait for each other.
 */
LayerPairs layersOfFaceNeighbors(LTS::Storage& ltsStorage) {
  const auto colors = ltsStorage.getColorMap().size();
  LayerPairs neighbors(colors, std::vector<bool>(colors, false));
  for (auto& layer : ltsStorage.leaves(Ghost)) {
    auto& neighborsOfLayer = neighbors[layer.id()];
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      for (const auto& neighbor : secondaryInformation[cell].faceNeighbors) {
        if (neighbor.color < colors && neighbor.color != layer.id()) {
          neighborsOfLayer[neighbor.color] = true;
        }
      }
    }
  }
  return neighbors;
}

/**
 * Counts the connections between the clusters of the cells. All dependencies that the face
 * neighbors of the cells impose need one.
 */
void reportClusterConnections(const LTS::Storage& ltsStorage,
                              const LayerPairs& connected,
                              const LayerPairs& needed) {
  std::array<std::size_t, 2> counts{};
  for (const auto& layer : ltsStorage.leaves(Ghost)) {
    for (std::size_t color = 0; color < ltsStorage.getColorMap().size(); ++color) {
      const bool connection = connected[layer.id()][color];
      counts[0] += connection ? 1 : 0;
      counts[1] += (needed[layer.id()][color] && !connection) ? 1 : 0;
    }
  }
  Mpi::mpi.allreduceContainer(counts, MPI_SUM);

  logInfo() << "Cell cluster connections:" << counts[0] << "(summed over all ranks)";
  if (counts[1] > 0) {
    logError() << counts[1] << "dependencies between cell layers have no connection.";
  }
}

/// sets up the priorities of the streams of the clusters (SEISSOL_STREAM_PRIORITIES)
void setUpStreamPriorities(utils::Env& env, std::size_t clusterCount) {
  const auto value = env.get<std::string>("STREAM_PRIORITIES", "none");
  auto priorities = parallel::runtime::streamPrioritiesFromString(value, clusterCount);
  if (!priorities.has_value()) {
    logWarning() << "Ignoring SEISSOL_STREAM_PRIORITIES=" << value
                 << "; expected none, rate, copy, rate,copy, or a list such as 0:1,1:0.5,2-*:0.";
    priorities = parallel::runtime::streamPrioritiesFromString("none", clusterCount);
  }
  if (priorities.value().mode == parallel::runtime::StreamPriorityMode::None) {
    parallel::runtime::useStreamPriorities(priorities.value());
    return;
  }
  if (!isDeviceOn()) {
    logWarning() << "SEISSOL_STREAM_PRIORITIES only applies to the streams of a GPU.";
    return;
  }
  if (parallel::runtime::hsaQueues().count > 0) {
    logWarning() << "With HSA queues, their priorities apply (SEISSOL_HSA_QUEUE_PRIORITIES), not"
                 << "SEISSOL_STREAM_PRIORITIES.";
    return;
  }
  parallel::runtime::useStreamPriorities(priorities.value());
  logInfo() << "The streams of the clusters have priorities:"
            << parallel::runtime::describeStreamPriorities(priorities.value())
            << "(SEISSOL_STREAM_PRIORITIES).";
}

} // namespace

void TimeManager::addClusters(const initializer::ClusterLayout& clusterLayout,
                              const HaloCommunication& haloStructure,
                              LTS::Storage& ltsStorage,
                              CellClusterFactory& cellClusterFactory,
                              const std::vector<FaceClusterFactory*>& faceClusterFactories) {
  SCOREP_USER_REGION("addClusters", SCOREP_USER_REGION_TYPE_FUNCTION);
  std::vector<std::unique_ptr<GhostCluster>> ghostClusters;

  setUpHostScheduling();
  setUpStreamPriorities(run_.env(), clusterLayout.globalClusterCount);
  DeviceTimer::available() = DeviceTimer::canTimeEvents();
  DeviceTimer::enabled() = useDeviceLoopStatistics(run_.env());

  // store the time stepping
  this->clusterLayout_ = clusterLayout;

  // written in initIO, with the rest of the output
  auto& clusteringWriter = clusteringWriter_.emplace(run_.outputPrefix(), run_.runId());

  for (auto* factory : faceClusterFactories) {
    factory->prepare(clusterLayout);
  }
  // the faces of all features on a layer
  const auto faceCount = [&](std::size_t layerId) {
    std::size_t count = 0;
    for (const auto* factory : faceClusterFactories) {
      count += factory->faceCount(layerId);
    }
    return count;
  };

  // by the color of their layer; none for a layer without cells
  std::vector<AbstractTimeCluster*> cellClusterBackmap(ltsStorage.getColorMap().size());

  const auto haloId = [&](const auto& id, HaloType halo) {
    auto cloned = id;
    cloned.halo = halo;
    return ltsStorage.getColorMap().colorId(cloned);
  };

  // The progress goes to the log with the steps of one cluster per rank: that of an interior layer
  // with the largest time step there. It need not be the largest cluster globally!
  std::optional<std::size_t> progressLayer;
  for (const auto& layer : ltsStorage.leaves(Ghost | Copy)) {
    if (layer.size() > 0 &&
        (!progressLayer.has_value() ||
         layer.getIdentifier().lts > ltsStorage.layer(progressLayer.value()).getIdentifier().lts)) {
      progressLayer = layer.id();
    }
  }

  // iterate over local time clusters
  for (auto& layer : ltsStorage.leaves(Ghost)) {
    const auto clusterId = layer.getIdentifier().lts;

    // chop off at synchronization time
    const auto timeStepSize = clusterLayout.timestepRate(clusterId);
    const auto timeStepRate = clusterLayout.clusterRate(clusterId);
    const auto profilingId = layer.id();

    const auto clusterSize = layer.size();
    const auto dynRupSize = faceCount(layer.id());
    // Add writer to output
    clusteringWriter.addCluster(profilingId,
                                clusterId,
                                layer.getIdentifier().halo,
                                clusterSize,
                                dynRupSize,
                                timeStepSize,
                                static_cast<long>(timeStepRate));

    if (clusterSize == 0) {
      // e.g. of a configuration without cells in this time cluster on this rank: there is nothing
      // to compute, and nobody to wait for
      layersWithoutCells_.push_back(layer.id());
      continue;
    }

    // the cluster computes in the configuration of its layer, with the numerics of the factory
    auto& cluster = cellClusters_.emplace_back(cellClusterFactory.makeCluster(
        layer,
        clusterLayout,
        progressLayer == layer.id(),
        ClusterMonitoring{.loopStatistics = &loopStatistics_,
                          .deviceTimeline = &deviceTimeline_,
                          .actorStateStatistics =
                              &actorStateStatisticsManager_.addCluster(profilingId)}));

    // a copy cell is stored once per neighbor it sends to, and every copy is computed
    const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
    std::size_t duplicateCells = 0;
    for (std::size_t cell = 0; cell < clusterSize; ++cell) {
      if (secondaryInformation[cell].duplicate != 0) {
        ++duplicateCells;
      }
    }
    // the dynamic rupture faces of the layer get counted with their face cluster
    clusterSizes_.push_back(ClusterSize{.cluster = cluster.get(),
                                        .globalClusterId = clusterId,
                                        .cells = clusterSize - duplicateCells,
                                        .duplicateCells = duplicateCells,
                                        .dynamicRuptureFaces = 0});

    if (layer.getIdentifier().halo == HaloType::Copy) {
      cluster->setPriority(ActorPriority::High);
    } else {
      cluster->setPriority(ActorPriority::Low);
    }

    cellClusterBackmap[layer.id()] = cluster.get();
  }

  // The clusters of two layers wait for each other where cells of them share a face, whatever their
  // configurations. (More connections would only cost synchronization: clusters that share no data
  // would wait for each other, also through those between them.)
  const auto neighborLayers = layersOfFaceNeighbors(ltsStorage);
  LayerPairs connected(neighborLayers.size(), std::vector<bool>(neighborLayers.size(), false));
  for (const auto& layer : ltsStorage.leaves(Ghost)) {
    for (const auto& otherLayer : ltsStorage.leaves(Ghost)) {
      // only traverse half of all combinations
      if (layer.id() < otherLayer.id() && (neighborLayers[layer.id()][otherLayer.id()] ||
                                           neighborLayers[otherLayer.id()][layer.id()])) {
        assert(std::abs(static_cast<int64_t>(layer.getIdentifier().lts) -
                        static_cast<int64_t>(otherLayer.getIdentifier().lts)) <= 1);
        cellClusterBackmap[layer.id()]->connect(*cellClusterBackmap[otherLayer.id()]);
        connected[layer.id()][otherLayer.id()] = true;
        connected[otherLayer.id()][layer.id()] = true;
      }
    }
  }

  // The faces of the features are laid out along the same colors as the cells; the faces of an
  // interior layer lie between interior or copy cells, those of a copy layer between copy and ghost
  // cells. E.g. both sides of a dynamic rupture face lie in the same time cluster.
  // By the color of the copy layer of a time cluster, the clusters of its faces that read ghost
  // cells: those of the copy layer, and those of the interior layer where it took the faces of the
  // copy layer (see FaceClusterFactory::readsGhostCells()).
  std::vector<std::vector<FaceCluster*>> ghostReaders(ltsStorage.getColorMap().size());
  for (const auto& layer : ltsStorage.leaves(Ghost)) {
    const auto copyId = haloId(layer.getIdentifier(), HaloType::Copy);
    for (auto* factory : faceClusterFactories) {
      const auto faces = factory->faceCount(layer.id());
      if (faces == 0) {
        continue;
      }

      // the cells of the faces: those of the layer, and beside an interior layer also those of the
      // copy layer; it can even have faces without cells, between two cells of the copy layer
      std::vector<AbstractTimeCluster*> cellClusters;
      const auto addCellsOf = [&](std::size_t layerId) {
        if (cellClusterBackmap[layerId] != nullptr) {
          cellClusters.push_back(cellClusterBackmap[layerId]);
        }
      };
      addCellsOf(layer.id());
      if (copyId != layer.id()) {
        addCellsOf(copyId);
      }
      assert(!cellClusters.empty());

      const auto clusterId = layer.getIdentifier().lts;
      const auto profilingId = layer.id();
      auto& cluster = faceClusters_.emplace_back(factory->makeCluster(
          layer.id(),
          clusterLayout,
          cellClusters.front()->getExecutor(),
          ClusterMonitoring{.loopStatistics = &loopStatistics_,
                            .deviceTimeline = &deviceTimeline_,
                            .actorStateStatistics =
                                &actorStateStatisticsManager_.addCluster(profilingId)}));

      cluster->setPriority(layer.getIdentifier().halo == HaloType::Copy ? ActorPriority::High
                                                                        : ActorPriority::Low);
      clusterSizes_.push_back(ClusterSize{.cluster = cluster.get(),
                                          .globalClusterId = clusterId,
                                          .cells = 0,
                                          .duplicateCells = 0,
                                          .dynamicRuptureFaces = faces});

      for (auto* cellCluster : cellClusters) {
        cluster->connect(*cellCluster);
      }

      if (factory->readsGhostCells(layer.id())) {
        // (the faces of an interior layer then wait for the halo as those of a copy layer do)
        cluster->setPriority(ActorPriority::High);
        ghostReaders[copyId].push_back(cluster.get());
      }
    }
  }

  // Create ghost time clusters for MPI
  followPlan_ = useTimeSteppingPlan(run_.env());
  if (followPlan_) {
    logInfo() << "The clusters take their steps along the time stepping plan.";
  }

  const auto dataTransferMode = getDataTransferMode(run_.env());
  haloTransports_ =
      std::make_unique<HaloTransportFactory>(dataTransferMode, usePersistentMpi(run_.env()));
  // what the test of the halo exchange before the time stepping goes through
  std::vector<CheckedTransport> checkedTransports;
  for (const auto& layer : ltsStorage.leaves(Ghost | Interior)) {

    const auto displayName = "copy-" + std::to_string(layer.getIdentifier().lts);

    for (const auto [i, halo] : common::enumerate(haloStructure.at(layer.id()))) {

      const bool hasNeighborRegions = !halo.copy.empty() || !halo.ghost.empty();
      const auto other = ltsStorage.getColorMap().argument(i);

      if (hasNeighborRegions) {

        assert(other.halo == HaloType::Ghost);
        assert(other.lts + 1 >= layer.getIdentifier().lts);
        assert(other.lts <
               std::min(layer.getIdentifier().lts + 2, clusterLayout.globalClusterCount));

        const auto otherTimeStepSize = clusterLayout.timestepRate(other.lts);
        const auto otherTimeStepRate = clusterLayout.clusterRate(other.lts);

        const auto otherDisplayName = "ghost-" + std::to_string(other.lts);

        const auto& regions = haloStructure.at(layer.id()).at(i);
        auto transport = haloTransports_->create(regions);
        auto description = displayName;
        description.append(" and ").append(otherDisplayName);
        checkedTransports.push_back({.transport = &transport->dataTransport(),
                                     .regions = &regions,
                                     .description = std::move(description)});
        ghostClusters.push_back(std::make_unique<GhostCluster>(otherTimeStepSize,
                                                               otherTimeStepRate,
                                                               displayName,
                                                               otherDisplayName,
                                                               regions,
                                                               std::move(transport)));

        // Connect with previous copy layer.
        ghostClusters.back()->connect(*cellClusterBackmap[layer.id()]);
        connected[layer.id()][i] = true;

        // the faces that read ghost cells read those of their own time cluster
        if (other.lts == layer.getIdentifier().lts) {
          for (auto* faceCluster : ghostReaders[layer.id()]) {
            faceCluster->observe(*ghostClusters.back());
          }
        }
      }
    }
  }

  reportClusterConnections(ltsStorage, connected, neighborLayers);

  // Sort clusters by time step size in increasing order
  const auto rateSorter = [](const auto& a, const auto& b) {
    return a->getTimeStepRate() < b->getTimeStepRate();
  };
  std::ranges::sort(cellClusters_, rateSorter);

  for (const auto& cluster : cellClusters_) {
    clusters_.emplace_back(cluster.get());
  }
  for (const auto& cluster : faceClusters_) {
    clusters_.emplace_back(cluster.get());
  }
  std::ranges::stable_sort(clusters_, rateSorter);

  for (auto* cluster : clusters_) {
    if (cluster->getPriority() == ActorPriority::High) {
      highPrioClusters_.emplace_back(cluster);
    } else {
      lowPrioClusters_.emplace_back(cluster);
    }
  }

  std::ranges::sort(ghostClusters, rateSorter);

  if (useHaloCheck(run_.env())) {
    // before the exchanges get timed, which would count the test
    const auto watchdog = monitoring::Watchdog::settingsFromEnv(run_.env());
    testHaloExchange(checkedTransports,
                     isDeviceOn() ? HaloMemory::Device : HaloMemory::Host,
                     std::string(dataTransferModeName(dataTransferMode)),
                     watchdog.enabled ? watchdog.timeout : std::chrono::seconds(0),
                     watchdog.abort);
  }

  commThread_ = seissol::useCommThread(Mpi::mpi, run_.env());
  if (haloTransports_->taskEngine() != nullptr) {
    // the main thread creates the tasks of the exchanges; where the OpenMP runtime may wait for one
    // of them right there, it cannot complete them as well
    const bool pollingThread =
        commThread_ || !parallel::runtime::HostRuntime::detachedTasksNeverBlock();
    if (!commThread_ && pollingThread && !ghostClusters.empty()) {
      logInfo() << "A thread of its own polls the halo exchange in the task graph, as this OpenMP"
                << "runtime may wait for the tasks of the exchanges where they get created.";
    }
    communicationManager_ = std::make_unique<TaskCommunicationManager>(
        std::move(ghostClusters), *haloTransports_->taskEngine(), &run_.pinning(), pollingThread);
  } else if (commThread_) {
    communicationManager_ =
        std::make_unique<ThreadedCommunicationManager>(std::move(ghostClusters), &run_.pinning());
  } else {
    communicationManager_ = std::make_unique<SerialCommunicationManager>(std::move(ghostClusters));
  }

  auto* ghostClusterPointer = communicationManager_->getGhostClusters();

  if (isDeviceOn() && useHostActor(run_.env())) {
    logInfo() << "The work on the host for the device (the samples of the receivers and fault"
              << "receivers) runs once the device is done with what it reads"
              << "(SEISSOL_HOST_ACTOR=1).";
  }

  concurrent_ = isDeviceOn() && useConcurrentClusters(run_.env());
  if (concurrent_) {
    logInfo() << "The clusters run concurrently on the device.";
    if constexpr (Backend == DeviceBackend::Cuda) {
      const auto connections = utils::Env("CUDA_").get("DEVICE_MAX_CONNECTIONS", "8");
      logInfo() << "CUDA puts the streams on" << connections
                << "hardware queues (CUDA_DEVICE_MAX_CONNECTIONS).";
    }
    parallel::runtime::hostFunctionsOnStreams() = true;
    const bool accessEvents = useAccessEvents(run_.env());
    if (accessEvents) {
      logInfo() << "The work of a cluster waits for the latest writes of its neighbors before it"
                << "reads their data, and for their latest reads before it overwrites its own.";
    }
    for (auto* cluster : clusters_) {
      cluster->setConcurrent(true);
      cluster->setAccessEvents(accessEvents);
    }
    for (auto& cluster : *ghostClusterPointer) {
      cluster->setConcurrent(true);
      cluster->setAccessEvents(accessEvents);
    }
  }

  if (useSuperStepGraphs(run_.env())) {
    if (!followPlan_ || !concurrent_) {
      logWarning() << "Recording super-timesteps needs a device, SEISSOL_TIMESTEPPING_PLAN=1 and"
                   << "SEISSOL_CONCURRENT_CLUSTERS=1.";
    } else if (!ghostClusterPointer->empty()) {
      // the halo exchange would have to run on the device streams of the recording
      logWarning() << "Super-timesteps get recorded only where there is no halo exchange, i.e. on"
                   << "a single process.";
    } else if (!SuperStepRecorder::available()) {
      logWarning() << "Recording super-timesteps needs a device that builds graphs node by node"
                   << "(and SEISSOL_DEVICE_GRAPH_NODES not set to 0).";
    } else {
      replay_ = true;
      // (not by default with HIP: with HIP 7.2 on MI300A, the recordings with concurrent branches
      // computed other results than the runs without recordings, see the documentation)
      constexpr bool BranchesByDefault = Backend != DeviceBackend::Hip;
      const bool branches = useSuperStepBranches(run_.env(), BranchesByDefault);
      recorder_ = std::make_unique<SuperStepRecorder>(run_.hostActor(), branches);
      if (!branches) {
        logInfo() << "The branches of the work of a cluster run one after another in the recordings"
                  << (BranchesByDefault
                          ? "(SEISSOL_SUPERSTEP_BRANCHES=0)."
                          : "(by default with HIP; SEISSOL_SUPERSTEP_BRANCHES=1 lets them"
                            " run concurrently).");
      } else if (!BranchesByDefault) {
        logWarning()
            << "The branches of the work of a cluster run concurrently in the recordings"
            << "(SEISSOL_SUPERSTEP_BRANCHES=1); on some HIP installations, they computed other"
            << "results than the runs without recordings.";
      }
      if (DeviceTimeline::active()) {
        superStepTimer_ = std::make_unique<DeviceTimer>(
            nullptr, &deviceTimeline_, DeviceTimeline::Kind::SuperSteps);
        superStepTimer_->setTrace([] { return std::string("super-timesteps"); }, "super-timestep");
        recorder_->setTimer(superStepTimer_.get());
      }
      graphMode_ = superStepGraphMode(run_.env());
      if (graphMode_ == SuperStepGraphMode::Rebuild) {
        logInfo() << "Every super-timestep gets recorded anew and launched once, none replayed"
                  << "(SEISSOL_SUPERSTEP_GRAPH_MODE=rebuild).";
      } else {
        logInfo() << "Regular super-timesteps get recorded and replayed.";
      }
      if (graphMode_ == SuperStepGraphMode::Always) {
        logInfo() << "All other super-timesteps get recorded and launched once"
                  << "(SEISSOL_SUPERSTEP_GRAPH_MODE=always).";
      }

      // the outputs must not stand in the way of a recording
      for (auto* cluster : clusters_) {
        cluster->setRunTimeOutputs(true);
      }
      logInfo() << "The outputs decide about their samples when the work of a step runs.";
      if (std::ranges::any_of(clusters_, [](auto* c) { return c->hostWork(); })) {
        logWarning() << "Some clusters compute on the host (see SEISSOL_DEVICE_HOST_SWITCH), or"
                     << "exchange data with clusters that do; no super-timestep gets recorded.";
      }
    }
  }

  setUpWatchdog(allClusters());
}

std::vector<AbstractTimeCluster*> TimeManager::allClusters() const {
  std::vector<AbstractTimeCluster*> clusters(clusters_.begin(), clusters_.end());
  for (const auto& ghostCluster : *communicationManager_->getGhostClusters()) {
    clusters.push_back(ghostCluster.get());
  }
  return clusters;
}

void TimeManager::setUpWatchdog(const std::vector<AbstractTimeCluster*>& clusters) {
  const auto settings = monitoring::Watchdog::settingsFromEnv(run_.env());
  // the clusters report and fail after as long without progress as the watchdog
  for (auto* cluster : clusters) {
    cluster->setProgressTimeout(settings.timeout, settings.abort);
  }
  if (!settings.enabled) {
    return;
  }

  watchdog_ = std::make_unique<monitoring::Watchdog>(settings);
  for (auto* cluster : clusters) {
    watchdog_->addProbe("the progress of " + cluster->description(),
                        [cluster] { return cluster->progressValue(); });
    if (const auto* time = cluster->deviceTime(); time != nullptr) {
      // written back by the device
      watchdog_->addProbe("the device time of " + cluster->description(),
                          [time] { return *static_cast<const volatile double*>(time); });
    }
    const bool computes = std::ranges::find(clusters_, cluster) != clusters_.end();
    if (computes && parallel::runtime::HostRuntime::scheduling() ==
                        parallel::runtime::HostScheduling::TaskGraph) {
      // in a task graph, the work comes after the actions
      watchdog_->addProbe("the work done of " + cluster->description(),
                          [cluster] { return static_cast<double>(cluster->hostWorkDone()); });
    }
    // each cluster reports on the thread it acts on, if that still runs
    watchdog_->addReport([cluster] { cluster->requestReport(); });
  }
#ifdef SEISSOL_HOST_TASK_GRAPH
  if (const auto* engine = haloTransports_->taskEngine(); engine != nullptr) {
    // the main thread may wait for the tasks, and not get to report
    watchdog_->addReport([engine] {
      logWarning(true) << "Watchdog: the halo exchange in the task graph:" << engine->describe();
    });
  }
#endif
  watchdog_->start();
  logInfo() << "A watchdog looks at the progress, and reports"
            << (settings.abort ? "and aborts" : "") << "after" << settings.timeout.count()
            << "s without any (see SEISSOL_WATCHDOG).";
}

void TimeManager::setWatchdogPhase(monitoring::Watchdog::Phase phase, const char* label) {
  if (watchdog_ != nullptr) {
    watchdog_->setPhase(phase, label);
  }
}

void TimeManager::writeClustering() const {
  if (clusteringWriter_.has_value()) {
    clusteringWriter_->write();
  }
}

TimeManager::Updates TimeManager::updates() const {
  Updates updates;
  const auto clusterCount = clusterLayout_.value().globalClusterCount;
  updates.cells.resize(clusterCount);
  updates.duplicateCells.resize(clusterCount);
  updates.dynamicRuptureFaces.resize(clusterCount);
  for (const auto& size : clusterSizes_) {
    const auto steps = static_cast<double>(size.cluster->numberOfTimeSteps());
    updates.cells[size.globalClusterId] += static_cast<double>(size.cells) * steps;
    updates.duplicateCells[size.globalClusterId] +=
        static_cast<double>(size.duplicateCells) * steps;
    updates.dynamicRuptureFaces[size.globalClusterId] +=
        static_cast<double>(size.dynamicRuptureFaces) * steps;
  }
  return updates;
}

void TimeManager::registerCounters(monitoring::Counters& counters) const {
  // the sum over the clusters of the updates that `select` takes from Updates (a function, not a
  // pointer to the member: on that, the static analyzer of clang-tidy 23 crashes)
  const auto total = [this](auto select) {
    return [this, select]() -> std::optional<monitoring::CounterValue> {
      const auto current = updates();
      double sum = 0;
      for (const auto value : select(current)) {
        sum += value;
      }
      return monitoring::CounterValue{.amount = sum, .time = {}};
    };
  };
  counters.add(monitoring::CounterInfo{.name = "cellUpdates",
                                       .rateName = "cellUpdatesPerSecond",
                                       .unit = &UnitScalar,
                                       .rateUnit = &UnitScalar},
               total([](const Updates& all) -> const auto& { return all.cells; }));
  counters.add(monitoring::CounterInfo{.name = "duplicateCellUpdates",
                                       .rateName = "duplicateCellUpdatesPerSecond",
                                       .unit = &UnitScalar,
                                       .rateUnit = &UnitScalar},
               total([](const Updates& all) -> const auto& { return all.duplicateCells; }));
  counters.add(monitoring::CounterInfo{.name = "dynamicRuptureFaceUpdates",
                                       .rateName = "dynamicRuptureFaceUpdatesPerSecond",
                                       .unit = &UnitScalar,
                                       .rateUnit = &UnitScalar},
               total([](const Updates& all) -> const auto& { return all.dynamicRuptureFaces; }));
}

void TimeManager::advanceInTime(const double& synchronizationTime) {
  SCOREP_USER_REGION("advanceInTime", SCOREP_USER_REGION_TYPE_FUNCTION)

  setWatchdogPhase(monitoring::Watchdog::Phase::Stepping, "the time stepping");

  for (auto& cluster : clusters_) {
    cluster->setSyncTime(synchronizationTime);

    // dereference first due to clang-tidy recommendation
    (*cluster).reset();
  }

  communicationManager_->reset(synchronizationTime);

  // clusters that disagree on the number of ticks until the synchronization point would wait for
  // each other forever
  const auto ticks = clusters_.empty() ? 0 : clusters_.front()->getStepsUntilSync();
  const auto agrees = [&](const auto& cluster) { return cluster->getStepsUntilSync() == ticks; };
  const auto& ghostClusters = *communicationManager_->getGhostClusters();
  if (!std::ranges::all_of(clusters_, agrees) || !std::ranges::all_of(ghostClusters, agrees)) {
    logError() << "The clusters disagree on the number of steps until the synchronization point at"
               << synchronizationTime << "s.";
  }

  seissol::Mpi::mpi.barrier();
#ifdef ACL_DEVICE
  const device::DeviceInstance& device = device::DeviceInstance::instance();
  device.api().putProfilingMark("advanceInTime", device::ProfilingColors::Blue);
#endif
  // what the device and the threads do in this epoch
  deviceTimeline_.beginEpoch();
  parallel::runtime::HostRuntime::resetLoopTime();
  const auto epochBegin = std::chrono::steady_clock::now();

  // with a task graph on the host, the actions create the tasks of the epoch; this returns once
  // they are all done
  parallel::runtime::HostRuntime::epoch([this] {
    actUntilSynchronized();
    // the exchanges of the epoch may still need this thread to get done
    communicationManager_->awaitExchanges();
  });
  // the work on the host that is left
  run_.hostActor().drain();
#ifdef ACL_DEVICE
  if (concurrent_) {
    // the clusters have only enqueued their work
    device.api().syncDevice();
  }
  device.api().popLastProfilingMark();
#endif
  // the work on the host for the data of the epoch, before anything reads what it writes (e.g. the
  // samples of the receivers at the synchronization point)
  run_.hostActor().drain();
  for (auto& cluster : clusters_) {
    cluster->finishPhase();
  }
  if (recorder_ != nullptr) {
    // the super-timesteps that an epoch has not replayed are not likely to come again (e.g. after
    // the step sizes have changed); their recordings would hold memory of the device to the end
    recorder_->forgetUnused();
    seenSuperStepsBefore_ = std::exchange(seenSuperSteps_, {});
  }
  finishActivity(epochBegin);
  if (monitoring::Trace::recording()) {
    std::ostringstream name;
    name << "epoch to " << synchronizationTime << " s";
    monitoring::Trace::span(monitoring::Trace::name(name.str()),
                            monitoring::Trace::track(this, "time stepping"),
                            monitoring::Trace::time(epochBegin),
                            monitoring::Trace::now());
  }
  setWatchdogPhase(monitoring::Watchdog::Phase::Other, "the end of an epoch");
}

void TimeManager::finishActivity(std::chrono::steady_clock::time_point epochBegin) {
  // the device is done with the epoch; the clusters have added the times of their loops
  if (superStepTimer_ != nullptr) {
    superStepTimer_->collectAll();
  }
  lastActivity_.device = deviceTimeline_.endEpoch();
  lastActivity_.wall =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - epochBegin).count();
  lastActivity_.threadLoops = parallel::runtime::HostRuntime::loopTime();
  lastActivity_.threads = static_cast<double>(OpenMP::threadCount());

  totalActivity_.device += lastActivity_.device;
  totalActivity_.wall += lastActivity_.wall;
  totalActivity_.threadLoops += lastActivity_.threadLoops;
  totalActivity_.threads = lastActivity_.threads;
}

void TimeManager::actUntilSynchronized() {
  // Move all clusters from RestartAfterSync to Corrected
  // Does not involve any computations
  for (auto& cluster : clusters_) {
    assert(cluster->getNextLegalAction() == ActorAction::RestartAfterSync);
    cluster->act();
    assert(cluster->getState() == ActorState::Corrected);
  }

  if (followPlan_) {
    followPlan();
  }

  // Also completes the synchronization after following the plan.
  bool finished = false; // Is true, once all clusters reached next sync point
  while (!finished) {
    throttleHostWork();
    communicationManager_->progression();

    // Update all high priority clusters
    std::ranges::for_each(highPrioClusters_, [&](auto& cluster) {
      if (cluster->getNextLegalAction() == ActorAction::Predict) {
        communicationManager_->progression();
        cluster->act();
      }
    });
    std::ranges::for_each(highPrioClusters_, [&](auto& cluster) {
      if (cluster->getNextLegalAction() != ActorAction::Predict &&
          cluster->getNextLegalAction() != ActorAction::Nothing) {
        communicationManager_->progression();
        cluster->act();
      }
    });

    // Update one low priority cluster
    if (const auto predictable = std::ranges::find_if(
            lowPrioClusters_,
            [](auto& c) { return c->getNextLegalAction() == ActorAction::Predict; });
        predictable != lowPrioClusters_.end()) {
      (*predictable)->act();
    } else {
    }
    if (const auto correctable =
            std::ranges::find_if(lowPrioClusters_,
                                 [](auto& c) {
                                   return c->getNextLegalAction() != ActorAction::Predict &&
                                          c->getNextLegalAction() != ActorAction::Nothing;
                                 });
        correctable != lowPrioClusters_.end()) {
      (*correctable)->act();
    } else {
    }
    finished = std::ranges::all_of(clusters_, [](auto& c) { return c->synced(); });
    finished &= communicationManager_->checkIfFinished();
    watchProgress();
  }
}

void TimeManager::throttleHostWork() {
  // the work on the host whose data the device has written meanwhile
  run_.hostActor().progress();
  // with a task graph, the actions do not run too far ahead of their work
  parallel::runtime::HostRuntime::throttle([this] { communicationManager_->progression(); });
}

void TimeManager::setUpHostScheduling() {
  using parallel::runtime::HostRuntime;
  using parallel::runtime::HostScheduling;
  auto& env = run_.env();
  const auto taskSize = hostTaskSize(env);
  if (!useHostTaskGraph(env)) {
    HostRuntime::setScheduling(HostScheduling::Static, taskSize);
    return;
  }
  if (isDeviceOn() && !useHostActor(env)) {
    logWarning() << "A task graph on the host (SEISSOL_HOST_TASK_GRAPH=1) is only available in"
                 << "builds without a device, or with the host actor (SEISSOL_HOST_ACTOR=1);"
                 << "the loops keep a static schedule.";
    HostRuntime::setScheduling(HostScheduling::Static, taskSize);
    return;
  }
  if (!HostRuntime::taskGraphAvailable()) {
    logWarning()
        << "A task graph on the host (SEISSOL_HOST_TASK_GRAPH=1) needs OpenMP 5.1 with "
           "taskloop, masked and detached tasks, which this build does not have (e.g. with "
           "NVHPC, or without OpenMP); the loops keep a static schedule.";
    HostRuntime::setScheduling(HostScheduling::Static, taskSize);
    return;
  }
  if (OpenMP::threadCount() == 1 && Mpi::mpi.size() > 1 &&
      !HostRuntime::detachedTasksInSingleThread()) {
    logWarning() << "With a single thread, the OpenMP runtimes of LLVM and Intel lose count of the"
                 << "tasks of the halo exchange in a task graph on the host"
                 << "(SEISSOL_HOST_TASK_GRAPH=1), and the run could abort or hang. The loops keep a"
                 << "static schedule.";
    HostRuntime::setScheduling(HostScheduling::Static, taskSize);
    return;
  }
  HostRuntime::setScheduling(HostScheduling::TaskGraph, taskSize);
  HostRuntime::setActionLimit(hostActionLimit(env));
  if (isDeviceOn()) {
    logInfo() << "The work on the host for the device runs in a task graph, while the main thread"
              << "enqueues the work of the device; with tasks of" << taskSize
              << "elements in its loops (SEISSOL_HOST_TASK_SIZE).";
    return;
  }
  logInfo() << "The clusters run their work on the host in a task graph, with tasks of" << taskSize
            << "cells or faces in their loops (SEISSOL_HOST_TASK_SIZE), and at most"
            << HostRuntime::actionLimit() << "actions waiting for their work"
            << "(SEISSOL_HOST_ACTION_LIMIT; 0 for no limit).";
}

void TimeManager::watchProgress() {
  // taking the time costs more than a pass through the loop, and the timeout is in minutes
  constexpr std::size_t PassesPerCheck = 1024;
  if (++waitingPasses_ % PassesPerCheck == 0) {
    for (auto* cluster : clusters_) {
      if (!cluster->synced()) {
        cluster->checkProgress();
      }
    }
  }
}

StepWork TimeManager::takeSteps(const std::vector<PlannedAction>& plan,
                                std::size_t begin,
                                std::size_t end) {
  StepWork work;
  for (auto index = begin; index < end; ++index) {
    const auto& step = plan[index];
    auto* cluster = clusters_[step.cluster];
    throttleHostWork();
    // along the plan, a cluster can only have to wait for the halo exchange
    auto action = cluster->getNextLegalAction();
    while (action == ActorAction::Nothing) {
      communicationManager_->progression();
      run_.hostActor().progress();
      watchProgress();
      action = cluster->getNextLegalAction();
    }
    if (action != step.action) {
      logError() << "The cluster" << cluster->identifier() << "is not ready for step" << step.step
                 << "of the time stepping plan.";
    }
    cluster->act();
    work.outputs = work.outputs || cluster->lastStepWork().outputs;
    work.hostWork = work.hostWork || cluster->lastStepWork().hostWork;
  }
  return work;
}

void TimeManager::followPlan() {
  std::vector<PlannedCluster> planned;
  planned.reserve(clusters_.size());
  for (const auto* cluster : clusters_) {
    planned.push_back({.timeStepRate = cluster->getTimeStepRate(),
                       .stepsUntilSync = cluster->getStepsUntilSync(),
                       .dataReadiness = cluster->dataReadiness(),
                       .priority = cluster->getPriority()});
  }

  // the interior layers correct and do face work before the copy layers, which wait for the halo
  // (SEISSOL_PLAN_INTERIOR_FIRST=0 orders by priority throughout)
  const auto plan = planTimeSteps(planned, run_.env().get<bool>("PLAN_INTERIOR_FIRST", true));

  // what a recording of a super-timestep comprises: the clusters, ghost clusters included, and the
  // stream runtimes that their device work goes through (those of the clusters and of their
  // outputs)
  std::vector<AbstractTimeCluster*> ghosts;
  for (const auto& ghost : *communicationManager_->getGhostClusters()) {
    ghosts.push_back(ghost.get());
  }
  std::vector<AbstractTimeCluster*> participants(clusters_.begin(), clusters_.end());
  participants.insert(participants.end(), ghosts.begin(), ghosts.end());
  SuperStepRecorder::Runtimes runtimes;
  for (auto* cluster : clusters_) {
    for (auto* runtime : cluster->runtimes()) {
      if (std::ranges::find(runtimes, runtime) == runtimes.end()) {
        runtimes.push_back(runtime);
      }
    }
  }

  for (const auto& superTimestep : superTimesteps(planned, plan)) {
    const auto begin = superTimestep.begin;
    const auto end = superTimestep.end;
    const auto& steps = superTimestep.steps;

    // decide on the super-timestep before any of its host parts has run
    bool outputsAhead = false;
    bool hostWork = false;
    // a replay repeats the step sizes of its recording, which the key stands for
    bool regularSteps = true;
    SuperStepRecorder::Key key;
    for (std::size_t cluster = 0; cluster < clusters_.size(); ++cluster) {
      outputsAhead = outputsAhead || clusters_[cluster]->outputsAhead(steps[cluster]);
      hostWork = hostWork || clusters_[cluster]->hostWork();
      regularSteps = regularSteps && clusters_[cluster]->regularStepsAhead(steps[cluster]);
      key.push_back(clusters_[cluster]->nextTimeStepSize());
    }
    for (const auto* ghost : ghosts) {
      key.push_back(ghost->nextTimeStepSize());
    }
    const bool full = superTimestep.beforeSync;
    const bool replayable = replay_ && full && regularSteps && !outputsAhead && !hostWork;
    const bool reuse = graphMode_ != SuperStepGraphMode::Rebuild;
    const bool replayNow = reuse && replayable && recorder_->has(key);
    // recorded to be replayed later, or else (with the experimental modes) launched once
    const bool seen = seenSuperSteps_.contains(key) || seenSuperStepsBefore_.contains(key);
    const bool keep =
        reuse && replayable && !replayNow && (seen || graphMode_ == SuperStepGraphMode::Always);
    const bool once =
        !replayNow && !keep && replay_ && graphMode_ != SuperStepGraphMode::Replay && !hostWork;

    StepWork work;
    const auto hostStart = std::chrono::steady_clock::now();
    const auto seconds = [](auto from) {
      return std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count();
    };
    if (replayNow) {
      recorder_->beginReplay(runtimes);
      for (auto* cluster : clusters_) {
        cluster->setDeviceWork(false);
      }
      work = takeSteps(plan, begin, end);
      for (auto* cluster : clusters_) {
        cluster->setDeviceWork(true);
      }
      recorder_->replay(key, participants, runtimes, superStepDeviceTimes_.data());
      ++replayedSuperSteps_;
      superStepHostTimes_[1] += seconds(hostStart);
    } else if (keep || once) {
      recorder_->beginRecording(participants, runtimes);
      work = takeSteps(plan, begin, end);
      const auto ending = std::chrono::steady_clock::now();
      if (keep) {
        recorder_->endRecording(key);
        recorder_->replay(key, participants, runtimes, &superStepDeviceTimes_[1]);
        ++recordedSuperSteps_;
      } else {
        recorder_->endRecordingAndLaunch(participants, runtimes, &superStepDeviceTimes_[2]);
        ++launchedOnceSuperSteps_;
      }
      superStepHostTimes_[3] += seconds(ending);
      superStepHostTimes_[2] += seconds(hostStart);
    } else {
      work = takeSteps(plan, begin, end);
      if (replayable) {
        seenSuperSteps_.insert(key);
      }
      superStepHostTimes_[0] += seconds(hostStart);
    }

    // the decision in advance has to match what the host parts have decided
    if (work.outputs != outputsAhead) {
      ++mispredictedSuperSteps_;
    }

    ++superSteps_;
    // the replays the device is past, without waiting
    if (superStepTimer_ != nullptr) {
      superStepTimer_->collect();
    }
    if (!full) {
      ++shortenedSuperSteps_;
    } else {
      outputFreeSuperSteps_ += work.outputs ? 0 : 1;
      regularSuperSteps_ += work.irregular() ? 0 : 1;
    }
  }

  // the runtimes may still defer their waits for the latest replay to their next work; they
  // enqueue them now, so that nobody holds an event of the recorder beyond the epoch (the outputs
  // may let go of their runtimes after the last one)
  for (auto* runtime : runtimes) {
    runtime->enqueueDeferredWait();
  }
}

json::Value TimeManager::printComputationTime() {
  actorStateStatisticsManager_.finish();

  // on a device that times no work, the loops only have the times of their launches on the host,
  // and without the loop statistics of the device none at all: neither says anything about the
  // kernels, their balance, or their throughput (decided by all ranks, as the summaries are
  // collective)
  std::array<int, 2> timed{1, 1};
#ifdef ACL_DEVICE
  timed = {DeviceTimer::available() ? 1 : 0, DeviceTimer::enabled() ? 1 : 0};
#endif
  Mpi::mpi.allreduceContainer(timed, MPI_MIN);
  kernelTimesKnown_ = timed[0] != 0 && timed[1] != 0;
  if (!kernelTimesKnown_) {
    if (timed[0] == 0) {
      logInfo() << "The time of the compute kernels is not known, as the device does not time"
                << "them.";
    } else {
      logInfo() << "The time of the compute kernels is not known, as the loops on the device are"
                << "not timed (SEISSOL_DEVICE_LOOP_STATISTICS=0).";
    }
    json::Value result;
    result["activity"] = printActivity();
    return result;
  }

  auto result = loopStatistics_.printSummary(Mpi::mpi.comm());

  // the loops replayed from recordings of super-timesteps count in the FLOP of the loops, but their
  // time counts as that of the replays
  const std::size_t replayed = Mpi::mpi.allreduce(
      replayedSuperSteps_ + recordedSuperSteps_ + launchedOnceSuperSteps_, MPI_SUM);
  if (replayed > 0) {
    logInfo() << "The throughput of the loops is not known, as some of their work ran in replays"
              << "of super-timesteps.";
    result["activity"] = printActivity();
    return result;
  }

  // the work of each loop, by the metrics of the flop counter, over the time it took
  const std::vector<std::pair<std::string, std::vector<std::string>>> work{
      {"computeLocalIntegration", {"local"}},
      {"computeNeighboringIntegration",
       {"neighbor", "neighbor-dr", "plasticity-check", "plasticity-yield"}},
      {"computeDynamicRupture", {"dr-frictionlaw-copy", "dr-frictionlaw-interior"}}};
  for (unsigned region = 0; region < loopStatistics_.regionCount(); ++region) {
    const auto& name = loopStatistics_.regionName(region);
    const auto metrics =
        std::ranges::find_if(work, [&](const auto& entry) { return entry.first == name; });
    if (metrics == work.end()) {
      continue;
    }
    const auto estimate = run_.flopCounter().estimate(metrics->second);
    std::array<double, 3> sums{static_cast<double>(estimate.hardwareFlop),
                               static_cast<double>(estimate.kernelBytes),
                               loopStatistics_.regionTime(region)};
    Mpi::mpi.allreduceContainer(sums, MPI_SUM);
    if (sums[2] <= 0) {
      continue;
    }
    const double flopPerSecond = sums[0] / sums[2];
    const double bytesPerSecond = sums[1] / sums[2];
    logInfo() << name
              << "(throughput while it runs):" << UnitFlopPerS.formatPrefix(flopPerSecond).c_str()
              << "hardware," << UnitBytePerS.formatPrefix(bytesPerSecond).c_str()
              << "kernel bytes (per rank)";
    auto& throughput = result["regions"][name]["throughput"];
    throughput["hardwareFlopPerSecond"] = flopPerSecond;
    throughput["kernelBytesPerSecond"] = bytesPerSecond;
  }

  result["activity"] = printActivity();
  return result;
}

json::Value TimeManager::printActivity() const {
  const auto& total = totalActivity_;
  json::Value activity;

  // the time the threads spent in the loops, of all the time they had
  const double capacity = total.threads * total.wall;
  const auto threadLoops =
      statistics::parallelSummary(capacity > 0 ? total.threadLoops / capacity : 0.0);
  // with a device, the threads may run no loops at all
  if (!DeviceTimeline::active() || threadLoops.max > 0) {
    logInfo() << "Time the threads spent in loops:" << 100 * threadLoops.mean
              << "% (mean over all ranks; minimum" << 100 * threadLoops.min << "%)";
  }
  activity["threadLoops"] = monitoring::toJson(threadLoops);

  if (DeviceTimeline::active()) {
    const auto share = [&](double time) {
      return statistics::parallelSummary(total.device.span > 0 ? time / total.device.span : 0.0);
    };
    const auto computing = share(total.device.computing);
    const auto loops = share(total.device.busyWith(DeviceTimeline::Kind::Loops));
    const auto superSteps = share(total.device.busyWith(DeviceTimeline::Kind::SuperSteps));
    const auto exchanges = share(total.device.busyWith(DeviceTimeline::Kind::Exchanges));
    const auto idle = share(total.device.span - total.device.busy);
    logInfo() << "Time the device computed:" << 100 * computing.mean
              << "% (mean over all ranks; minimum" << 100 * computing.min << "%), in loops"
              << 100 * loops.mean << "% and in replays of super-timesteps" << 100 * superSteps.mean
              << "%; it exchanged the halo" << 100 * exchanges.mean << "% of the time, and was idle"
              << 100 * idle.mean << "% (maximum" << 100 * idle.max << "%)";
    activity["deviceComputing"] = monitoring::toJson(computing);
    activity["deviceLoops"] = monitoring::toJson(loops);
    activity["deviceSuperSteps"] = monitoring::toJson(superSteps);
    activity["deviceExchanges"] = monitoring::toJson(exchanges);
    activity["deviceIdle"] = monitoring::toJson(idle);
  }
  return activity;
}

double TimeManager::getTimeTolerance() const {
  // the same tolerance as the clusters count their steps with
  return ClusterTimes::TickTolerance * clusterLayout_.value().minimumTimestep;
}

CellCluster* TimeManager::cellClusterOf(std::size_t layerId) const {
  for (const auto& cluster : cellClusters_) {
    if (cluster->layerId() == layerId) {
      return cluster.get();
    }
  }
  if (std::ranges::find(layersWithoutCells_, layerId) == layersWithoutCells_.end()) {
    logError() << "There is no cell cluster of the layer" << layerId << "to add a stage to.";
  }
  return nullptr;
}

void TimeManager::addStage(std::size_t layerId, std::unique_ptr<ClusterStage> stage) {
  if (auto* cluster = cellClusterOf(layerId); cluster != nullptr) {
    cluster->addStage(std::move(stage));
  }
}

void TimeManager::addCellStage(std::size_t layerId, std::unique_ptr<CellStageBase> stage) {
  if (auto* cluster = cellClusterOf(layerId); cluster != nullptr) {
    cluster->addCellStage(std::move(stage));
  }
}

std::vector<CellCluster*> TimeManager::cellClusters() const {
  std::vector<CellCluster*> clusters;
  clusters.reserve(cellClusters_.size());
  for (const auto& cluster : cellClusters_) {
    clusters.push_back(cluster.get());
  }
  return clusters;
}

void TimeManager::setInitialTimes(double time) {
  assert(time >= 0);

  for (auto& cluster : clusters_) {
    cluster->setTime(time);
  }
  for (auto& cluster : *communicationManager_->getGhostClusters()) {
    cluster->setTime(time);
  }
}

void TimeManager::freeDynamicResources() {
  // the watchdog looks at the clusters
  watchdog_.reset();
  // the snapshots copy on a stream of their own
  hostSnapshot_.reset();

  // Nothing may refer to an event of a pool that goes away. The ghost clusters hold events of the
  // copy layers and of the recorder; all clusters hold events of the recorder. So they let go of
  // them before the clusters and the recorder dispose of their pools.
  // the timers wait for their events before they give them back
  if (recorder_ != nullptr) {
    recorder_->setTimer(nullptr);
  }
  superStepTimer_.reset();
  deviceTimeline_.release();

  // every message sent has to be received somewhere
  std::array<std::size_t, 2> messages{0, 0};
  for (auto& cluster : *communicationManager_->getGhostClusters()) {
    messages[0] += cluster->sentMessages();
    messages[1] += cluster->receivedMessages();
    cluster->finalize();
  }
  for (auto& cluster : clusters_) {
    cluster->finalize();
  }

  Mpi::mpi.allreduceContainer(messages, MPI_SUM);
  logInfo() << "Halo exchange:" << messages[0] << "messages sent," << messages[1]
            << "received (summed over all ranks)";
  if (followPlan_) {
    std::array<std::size_t, 8> superSteps{superSteps_,
                                          shortenedSuperSteps_,
                                          outputFreeSuperSteps_,
                                          regularSuperSteps_,
                                          recordedSuperSteps_,
                                          replayedSuperSteps_,
                                          mispredictedSuperSteps_,
                                          launchedOnceSuperSteps_};
    Mpi::mpi.allreduceContainer(superSteps, MPI_SUM);
    logInfo() << "Super-timesteps:" << superSteps[0]
              << "; ending at a synchronization point:" << superSteps[1]
              << "; full ones without output samples:" << superSteps[2]
              << "; full ones without output samples or host work:" << superSteps[3]
              << "; recorded:" << superSteps[4] << "; replayed:" << superSteps[5]
              << "; recorded and launched once:" << superSteps[7] << "(summed over all ranks)";
    if (replay_) {
      auto times = superStepHostTimes_;
      Mpi::mpi.allreduceContainer(times, MPI_MAX);
      logInfo() << "Host time of the super-timesteps: run directly" << times[0] << "s, replayed"
                << times[1] << "s, recorded" << times[2] << "s, of that ending the recordings"
                << times[3] << "s (maximum over all ranks)";
      if (DeviceTimeline::active()) {
        // from where each could start on the device to where it had run; the steps run directly
        // count in the loop statistics
        auto deviceTimes = superStepDeviceTimes_;
        Mpi::mpi.allreduceContainer(deviceTimes, MPI_MAX);
        logInfo() << "Device time of the super-timesteps: replayed" << deviceTimes[0]
                  << "s, recorded" << deviceTimes[1] << "s, recorded and launched once"
                  << deviceTimes[2] << "s (maximum over all ranks)";
      }
    }
    if (superSteps[6] > 0) {
      logError() << "For" << superSteps[6]
                 << "super-timesteps, the output samples were not decided correctly in advance.";
    }
  }
  if (messages[0] != messages[1]) {
    logWarning() << "The halo exchange sent and received a different number of messages.";
  }

  // The recordings go before the halo exchange: a graph keeps what it has captured in use.
  if (recorder_ != nullptr) {
    recorder_->dispose();
  }
  communicationManager_.reset(nullptr);
  haloTransports_.reset(nullptr);
}

bool TimeManager::clustersOnDevice() const {
  return std::ranges::all_of(
      clusters_, [](const auto* cluster) { return cluster->getExecutor() == Executor::Device; });
}

void TimeManager::synchronizeToHost(const initializer::HostData& data,
                                    [[maybe_unused]] bool fromSnapshot) {
#ifdef ACL_DEVICE
  bool sameExecutor = true;
  for (auto& cluster : clusters_) {
    sameExecutor &= clusters_.front()->getExecutor() == cluster->getExecutor();
  }
  if (!sameExecutor) {
    synchronizeTo(initializer::AllocationPlace::Host);
    return;
  }
  if (fromSnapshot && !data.isEverything() && !data.empty()) {
    if (hostSnapshot_ == nullptr) {
      hostSnapshot_ = std::make_unique<initializer::HostSnapshot>();
    }
    logInfo() << "Synchronizing data... (device->host, through snapshots;" << data.size()
              << "variables)";
    hostSnapshot_->take(data.containers(),
                        device::DeviceInstance::instance().api().getDefaultStream());
    return;
  }
  if (data.isEverything()) {
    synchronizeStorages_(initializer::AllocationPlace::Host);
    return;
  }
  if (data.empty()) {
    return;
  }
  logInfo() << "Synchronizing data... (device->host;" << data.size() << "variables)";
  auto& api = device::DeviceInstance::instance().api();
  data.copyToHost(api.getDefaultStream());
  api.syncDefaultStreamWithHost();
#endif
}

void TimeManager::copySnapshotToHost() {
  if (hostSnapshot_ != nullptr) {
    hostSnapshot_->copyToHost();
  }
}

void TimeManager::synchronizeTo(seissol::initializer::AllocationPlace place) {
#ifdef ACL_DEVICE
  bool sameExecutor = true;
  for (auto& cluster : clusters_) {
    sameExecutor &= clusters_.front()->getExecutor() == cluster->getExecutor();
  }
  if (sameExecutor) {
    synchronizeStorages_(place);
  } else {
    auto* stream = device::DeviceInstance::instance().api().getDefaultStream();
    for (auto& cluster : clusters_) {
      cluster->synchronizeTo(place, stream);
    }
    device::DeviceInstance::instance().api().syncDefaultStreamWithHost();
  }
#endif
}

} // namespace seissol::solver
