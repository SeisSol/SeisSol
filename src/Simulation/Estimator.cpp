// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: David Schneller

#include "Estimator.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"
#include "Simulation/Bench/Proxy.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <array>
#include <limits>
#include <utils/logger.h>
#include <vector>

namespace seissol::solver {

namespace {

/// The proxy run that compares the configurations of a run: the time, local and neighbor kernels
/// of `cells` cells over a few steps.
auto costProxyConfig(ConfigId config, unsigned cells) -> proxy::ProxyConfig {
  constexpr unsigned Timesteps = 5;
  return proxy::ProxyConfig{.cells = cells,
                            .timesteps = Timesteps,
                            .kernels = {proxy::Kernel::All},
                            .mode = proxy::Mode::Cluster,
                            .verbose = false,
                            .executor = isDeviceOn() ? Executor::Device : Executor::Host,
                            .config = config,
                            .layer = {}};
}

/// The time the cost run of `config` takes, the best of a few runs against noise on the machine.
auto measuredCost(ConfigId config) -> double {
  // enough cells to leave the caches of a host, and to keep a device busy
  constexpr unsigned Cells = isDeviceOn() ? 50000 : 10000;
  constexpr int Repetitions = 3;
  auto best = std::numeric_limits<double>::infinity();
  for (int i = 0; i < Repetitions; ++i) {
    best = std::min(best, proxy::runProxy(costProxyConfig(config, Cells)).time);
  }
  return best;
}

/// The hardware FLOPs of the cost run of `config`, weighted with the size of its reals: a vector
/// register holds half as many reals in double precision as in single precision.
auto estimatedCost(ConfigId config) -> double {
  // the count per cell barely depends on the number of cells
  constexpr unsigned Cells = 1000;
  const auto flop = proxy::estimateProxy(costProxyConfig(config, Cells)).hardwareFlop;
  const auto realSize = sizeOfRealType(configValue(config).precision);
  return static_cast<double>(flop) * static_cast<double>(realSize);
}

} // namespace

auto miniSeisSol(ConfigId config) -> double {
  // A device that has been idle raises its clocks within some hundred milliseconds under load; ten
  // steps (~20 ms on a B200) measured how fast it did that, not how fast it computes: on Horizon
  // (November 2026), some nodes came out 1.5 times as fast as the others, but were 3 % faster in
  // 1000 steps, and their ranks got 1.5 times the cells. So the kernels run for a while first.
  constexpr bool OnDevice = isDeviceOn();
  auto proxyConfig = proxy::ProxyConfig{.cells = 50000,
                                        .timesteps = OnDevice ? 100U : 10U,
                                        .kernels = {seissol::proxy::Kernel::Local},
                                        .mode = proxy::Mode::Cluster,
                                        .verbose = false,
                                        .executor = OnDevice ? Executor::Device : Executor::Host,
                                        .config = config,
                                        .layer = {}};
  proxyConfig.warmup = OnDevice ? 0.5 : 0.0;

  if (OnDevice) {
    logInfo() << "Running MiniSeisSol with" << proxyConfig.cells << "cells and"
              << proxyConfig.timesteps << "repetitions, after" << proxyConfig.warmup
              << "s of warm-up.";
  } else {
    logInfo() << "Running MiniSeisSol with" << proxyConfig.cells << "cells and"
              << proxyConfig.timesteps << "repetitions.";
  }
  const auto proxyResult = seissol::proxy::runProxy(proxyConfig);

  const auto summary = statistics::parallelSummary(proxyResult.time);
  logInfo() << "Runtime results:" << "min:" << summary.min << "max" << summary.max
            << "mean:" << summary.mean << "median:" << summary.median << "stddev:" << summary.std;

  return proxyResult.time;
}

auto configCostFactors(const std::vector<ConfigId>& configs, ConfigId reference, bool measure)
    -> std::vector<double> {
  const auto cost = [&](ConfigId config) {
    return measure ? measuredCost(config) : estimatedCost(config);
  };

  logInfo() << "Determining the cost of a cell per configuration relative to"
            << configName(configValue(reference))
            << (measure ? "by running MiniSeisSol." : "from the FLOPs of its kernels.");

  const auto referenceCost = cost(reference);
  std::vector<double> factors(builtConfigCount(), 1.0);
  for (const auto config : configs) {
    if (config == reference) {
      continue;
    }
    auto factor = cost(config) / referenceCost;
    if (measure) {
      // the same factors on all ranks, so that they all weight the cells alike
      const auto summary = statistics::parallelSummary(factor);
      factor = summary.median;
      Mpi::mpi.broadcast(&factor, 0);
      logInfo() << "Relative cost of a cell of" << configName(configValue(config))
                << ": median =" << factor << " min =" << summary.min << " max =" << summary.max;
    } else {
      logInfo() << "Relative cost of a cell of" << configName(configValue(config)) << ":" << factor;
    }
    factors[config] = factor;
  }
  return factors;
}

namespace {

/// What `extra` of a cell of each configuration in `configs` adds to the work of a cell of it whose
/// faces are all regular, in proportion to that work; 0 for the others built.
template <typename ExtraT>
auto costShares(const std::vector<ConfigId>& configs, const ExtraT& extra) -> std::vector<double> {
  std::vector<double> shares(builtConfigCount(), 0.0);
  for (const auto config : configs) {
    shares[config] = dispatchConfig(config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      const kernels::Spacetime<Cfg> spacetime{};
      const kernels::Local<Cfg> local{};
      const kernels::Neighbor<Cfg> neighbor{};
      std::array<FaceType, Cell::NumFaces> faceTypes{};
      faceTypes.fill(FaceType::Regular);
      const std::array<CellDRMapping<Cfg>, Cell::NumFaces> drMapping{};
      auto regular = spacetime.metrics();
      regular += local.metrics(faceTypes);
      regular += neighbor.metrics(faceTypes, drMapping).first;
      const PerformanceEstimate added = extra(local, neighbor, faceTypes);
      return regular.hardwareFlop == 0 ? 0.0
                                       : static_cast<double>(added.hardwareFlop) /
                                             static_cast<double>(regular.hardwareFlop);
    });
  }
  return shares;
}

} // namespace

auto weightAdjustedCostShares(const std::vector<ConfigId>& configs) -> std::vector<double> {
  return costShares(configs,
                    [](const auto& /*local*/, const auto& neighbor, const auto& /*faces*/) {
                      return neighbor.weightAdjustMetrics();
                    });
}

auto curvedCostShares(const std::vector<ConfigId>& configs) -> std::vector<double> {
  return costShares(configs, [](const auto& local, const auto& /*neighbor*/, const auto& faces) {
    return local.curvedMetrics(faces);
  });
}

auto hostDeviceSwitch() -> int {
  if constexpr (!isDeviceOn()) {
    return 0;
  }

  unsigned clusterSize = 1;
  bool found = false;
  logInfo() << "Running host-device switchpoint detection test";
  for (int i = 0; i < 20; ++i) {
    auto config =
        proxy::ProxyConfig{.cells = clusterSize,
                           .timesteps = static_cast<unsigned int>(clusterSize < 100 ? 100 : 10),
                           .kernels = {seissol::proxy::Kernel::Local},
                           .mode = proxy::Mode::Cluster,
                           .verbose = false,
                           .executor = Executor::Host,
                           .layer = {}};
    const auto resultHost = proxy::runProxy(config);
    config.executor = Executor::Device;
    const auto resultDevice = proxy::runProxy(config);

    if (resultHost.time > resultDevice.time) {
      clusterSize -= 1;
      found = true;
      break;
    }

    clusterSize *= 2;
  }

  if (!found) {
    clusterSize = 0;
  }

  const auto summary = statistics::parallelSummary(clusterSize);

  logInfo() << "Switchpoint summary:" << "min:" << summary.min << "max" << summary.max
            << "mean:" << summary.mean << "median:" << summary.median << "stddev:" << summary.std;

  return 0;
}

} // namespace seissol::solver
