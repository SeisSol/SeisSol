// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WaveClusterFactory.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Parallel/Helper.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Compute/CellCluster.h"
#include "Core/TimeStepping/Compute/ComputeCluster.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/WaveCluster.h"

#include <algorithm>
#include <memory>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::solver {

WaveClusterFactory::WaveClusterFactory(
    RunContext& run,
    GlobalDataStore& globalData,
    std::vector<ConfigId> configs,
    const std::vector<std::vector<std::unique_ptr<physics::InitialField>>>& initialConditions,
    double gravitationalAcceleration,
    Boundary::Storages* boundaryStorages,
    SurfaceLTS::Storage* surfaceStorage)
    : run_(run), globalData_(globalData), configs_(std::move(configs)),
      initialConditions_(initialConditions), gravitationalAcceleration_(gravitationalAcceleration),
      boundaryStorages_(boundaryStorages), surfaceStorage_(surfaceStorage) {
  if (cellsToJoin(run_.env()) > 0) {
    const bool available = std::ranges::any_of(configs_, [](ConfigId config) {
      return dispatchConfig(
          config, [](auto cfg) { return kernels::Spacetime<decltype(cfg)>::JoinsStepsOnDevice; });
    });
    if (!available) {
      logWarning() << "SEISSOL_JOIN_STEPS has no effect: no configuration of the run has a kernel"
                   << "that predicts a cell along with its correction.";
    } else if (!useConcurrentClusters(run_.env())) {
      logWarning() << "SEISSOL_JOIN_STEPS has no effect with SEISSOL_CONCURRENT_CLUSTERS=0.";
    } else {
      logInfo() << "Predicting the next step of a cell along with its correction where possible.";
    }
  }
}

std::unique_ptr<CellCluster>
    WaveClusterFactory::makeCluster(LTS::Layer& layer,
                                    const initializer::ClusterLayout& clusterLayout,
                                    bool printProgress,
                                    const ClusterContext& context) {
  const auto clusterId = layer.getIdentifier().lts;
  return dispatchConfig(
      layer.getIdentifier().config, [&](auto cfg) -> std::unique_ptr<CellCluster> {
        using Cfg = decltype(cfg);
        const typename WaveCluster<Cfg>::Setup setup{
            .flopCounter = run_.flopCounter(),
            .globalData = globalData_,
            .configs = configs_,
            .initialConditions = &initialConditions_.at(configIdOf<Cfg>()),
            .gravitationalAcceleration = gravitationalAcceleration_,
            .boundaryStorages = boundaryStorages_,
            .surfaceStorage = surfaceStorage_,
            .cellsToJoin = cellsToJoin(run_.env())};
        return std::make_unique<WaveCluster<Cfg>>(clusterId,
                                                  clusterId,
                                                  layer.id(),
                                                  clusterLayout.timestepRate(clusterId),
                                                  clusterLayout.clusterRate(clusterId),
                                                  printProgress,
                                                  &layer,
                                                  setup,
                                                  context);
      });
}

} // namespace seissol::solver
