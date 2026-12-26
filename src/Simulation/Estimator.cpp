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
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"
#include "Simulation/Bench/Proxy.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/LocalIntegrationRecorder.h"
#include "WavePropagation/Solver/Solver.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <limits>
#include <mpi.h>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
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

/**
 * `proxyConfig` with as many of its cells as take an eighth of the memory of the device at most: a
 * cell can take more than 100 KiB (e.g. in a porous solid of a high order), and the ranks that
 * share a device time their loops at the same time. All ranks get the same number, so that their
 * times compare; on a host, all of the cells. Collective.
 */
auto withinDeviceMemory(proxy::ProxyConfig proxyConfig) -> proxy::ProxyConfig {
  constexpr double Share = 1.0 / 8;
  proxyConfig.cells =
      Mpi::mpi.allreduce(proxy::cellsWithinDeviceMemory(proxyConfig, Share), MPI_MIN);
  return proxyConfig;
}

/// The time per cell that the cost run of `config` takes, the best of a few runs against noise on
/// the machine. Collective.
auto measuredCost(ConfigId config) -> double {
  // enough cells to leave the caches of a host, and to keep a device busy
  constexpr unsigned Cells = isDeviceOn() ? 50000 : 10000;
  constexpr int Repetitions = 3;
  const auto proxyConfig = withinDeviceMemory(costProxyConfig(config, Cells));
  auto best = std::numeric_limits<double>::infinity();
  for (int i = 0; i < Repetitions; ++i) {
    best = std::min(best, proxy::runProxy(proxyConfig).time);
  }
  return best / static_cast<double>(proxyConfig.cells);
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

/// One step of the proxy run `proxyConfig`: the best of `repetitions` runs of `steps` steps each.
auto stepTime(proxy::ProxyConfig proxyConfig, unsigned steps, int repetitions) -> double {
  proxyConfig.timesteps = steps;
  auto best = std::numeric_limits<double>::infinity();
  for (int i = 0; i < repetitions; ++i) {
    best = std::min(best, proxy::runProxy(proxyConfig).time / steps);
  }
  return best;
}

/// One step of the cost run of `config` with `cells` cells, as stepTime().
auto layerStepTime(ConfigId config, unsigned cells, unsigned steps, int repetitions) -> double {
  return stepTime(costProxyConfig(config, cells), steps, repetitions);
}

/// The proxy run of the loops `kernels` of `cells` cells of `config` whose faces all lie on a fault
/// with the friction law `frictionLaw` (four faces of dynamic rupture per cell), as
/// costProxyConfig().
auto ruptureProxyConfig(ConfigId config,
                        unsigned cells,
                        std::vector<proxy::Kernel> kernels,
                        const proxy::FrictionLaw& frictionLaw) -> proxy::ProxyConfig {
  auto proxyConfig = costProxyConfig(config, cells);
  proxyConfig.kernels = std::move(kernels);
  proxyConfig.frictionLaw = frictionLaw;
  return proxyConfig;
}

/// What the proxy run `proxyConfig` costs: with `measure`, its time (the best of a few runs against
/// noise on the machine); otherwise its hardware FLOPs, weighted with the size of a real (see
/// estimatedCost()).
auto loopCost(const proxy::ProxyConfig& proxyConfig, bool measure) -> double {
  if (measure) {
    constexpr int Repetitions = 3;
    auto best = std::numeric_limits<double>::infinity();
    for (int i = 0; i < Repetitions; ++i) {
      best = std::min(best, proxy::runProxy(proxyConfig).time);
    }
    return best;
  }
  const auto flop = proxy::estimateProxy(proxyConfig).hardwareFlop;
  const auto realSize = sizeOfRealType(configValue(proxyConfig.config).precision);
  return static_cast<double>(flop) * static_cast<double>(realSize);
}

/// whether the material of `config` has dynamic rupture
auto hasRupture(ConfigId config) -> bool {
  return dispatchConfig(config, [](auto cfg) {
    using Cfg = decltype(cfg);
    return model::MaterialOf<Cfg>::SupportsDR;
  });
}

} // namespace

LayerCost::LayerCost(std::vector<std::pair<std::size_t, double>> points)
    : points_(std::move(points)) {
  // noise must not make a larger layer cheaper
  for (std::size_t i = 1; i < points_.size(); ++i) {
    points_[i].second = std::max(points_[i].second, points_[i - 1].second);
  }
}

double LayerCost::operator()(std::size_t cells) const {
  if (cells == 0 || points_.empty()) {
    return 0;
  }
  if (points_.size() == 1) {
    return points_.front().second;
  }
  // the stretch the size falls into; below the smallest size, the first one, and beyond the largest
  // size, the last one
  std::size_t upper = 1;
  while (upper + 1 < points_.size() && cells > points_[upper].first) {
    ++upper;
  }
  const auto [cells0, time0] = points_[upper - 1];
  const auto [cells1, time1] = points_[upper];
  const auto slope = (time1 - time0) / static_cast<double>(cells1 - cells0);
  return std::max(0.0, time0 + slope * (static_cast<double>(cells) - static_cast<double>(cells0)));
}

double LayerCost::combinedSaving(std::size_t first, std::size_t second) const {
  if (first == 0 || second == 0) {
    return 0;
  }
  return (*this)(first) + (*this)(second) - (*this)(first + second);
}

double LayerCost::fixedCells() const {
  if (points_.size() < 2 || points_.back().second <= points_.front().second) {
    return 0;
  }
  const auto [fewCells, fewTime] = points_.front();
  const auto [manyCells, manyTime] = points_.back();
  const auto cellTime = (manyTime - fewTime) / static_cast<double>(manyCells - fewCells);
  return std::max(0.0, (fewTime / cellTime) - static_cast<double>(fewCells));
}

auto measureLayerCost(ConfigId config) -> LayerCost {
  constexpr unsigned SmallestCells = 8;
  constexpr unsigned LargestCells = 16384;
  const auto largest = withinDeviceMemory(costProxyConfig(config, LargestCells));
  if constexpr (isDeviceOn()) {
    // a device that has been idle raises its clocks only under load (see miniSeisSol); a host needs
    // no such run, which takes minutes where the host is slow (e.g. emulated, or with sanitizers)
    auto warmup = largest;
    warmup.timesteps = 1;
    warmup.warmup = 0.3;
    proxy::runProxy(warmup);
  }

  // from where the fixed part of a layer dominates to where its cells do: up to where a step takes
  // longer than RunTime on all ranks, beyond which the fixed part weighs nothing and the time grows
  // along a line. Each size runs for about RunTime (by the time of the size before: twice the cells
  // take at most twice as long), with a few steps at least, the best of two runs against noise on
  // the machine.
  constexpr double RunTime = 0.02;
  constexpr unsigned ProbeSteps = 10;
  constexpr double MinSteps = 3;
  constexpr double MaxSteps = 10000;
  constexpr int Repetitions = 2;
  std::vector<std::size_t> sizes;
  std::vector<double> times;
  auto expected = layerStepTime(config, SmallestCells, ProbeSteps, 1);
  for (unsigned cells = SmallestCells; cells <= largest.cells; cells *= 2) {
    const auto steps = std::clamp(RunTime / expected, MinSteps, MaxSteps);
    sizes.push_back(cells);
    times.push_back(layerStepTime(config, cells, static_cast<unsigned>(steps), Repetitions));
    if (Mpi::mpi.allreduce(times.back(), MPI_MIN) > RunTime) {
      break;
    }
    expected = 2 * times.back();
  }

  // the same on all ranks: the median over them, size by size
  const auto ofRanks = Mpi::mpi.collectContainer(times);
  if (Mpi::mpi.rank() == 0) {
    for (std::size_t i = 0; i < times.size(); ++i) {
      std::vector<double> ofSize;
      ofSize.reserve(ofRanks.size());
      for (const auto& rankTimes : ofRanks) {
        ofSize.push_back(rankTimes[i]);
      }
      std::ranges::sort(ofSize);
      const auto middle = ofSize.size() / 2;
      times[i] =
          ofSize.size() % 2 == 1 ? ofSize[middle] : (ofSize[middle - 1] + ofSize[middle]) / 2;
    }
  }
  Mpi::mpi.broadcastContainer(times, 0);

  std::vector<std::pair<std::size_t, double>> points;
  points.reserve(sizes.size());
  for (std::size_t i = 0; i < sizes.size(); ++i) {
    points.emplace_back(sizes[i], times[i]);
  }
  return LayerCost(std::move(points));
}

auto keepingThreshold(double writing, double keeping, double launch) -> std::size_t {
  // the time of a kernel varies by a few percent from one measurement to the next
  constexpr double Resolution = 0.02;
  // The cells have to save a few times what the launch takes on an idle device: with the kernels of
  // other layers next to it, a launch also waits for its turn.
  constexpr double Margin = 4;
  const auto saving = writing - keeping;
  if (!(saving > Resolution * writing)) {
    return recording::NeverKeepDerivatives;
  }
  return static_cast<std::size_t>(std::ceil(Margin * launch / saving));
}

void chooseDerivativeKeeping(const std::vector<ConfigId>& configs, const std::string& setting) {
  std::vector<ConfigId> able;
  std::ranges::copy_if(configs, std::back_inserter(able), [](ConfigId config) {
    return dispatchConfig(config, [](auto cfg) {
      using Cfg = decltype(cfg);
      return kernels::Spacetime<Cfg>::KeepsDerivativesOnDevice;
    });
  });

  if (setting != "auto") {
    auto threshold = recording::NeverKeepDerivatives;
    if (setting != "off") {
      // the whole value as a number of cells: no sign, nothing after the digits
      const auto* end = setting.data() + setting.size();
      const auto [parsed, error] = std::from_chars(setting.data(), end, threshold);
      if (error != std::errc{} || parsed != end) {
        logError() << "SEISSOL_KEEP_DERIVATIVES has to be a number of cells, auto or off, not"
                   << setting;
      }
    }
    for (const auto config : able) {
      recording::setDerivativeKeepingThreshold(config, threshold);
    }
    return;
  }

  for (const auto config : able) {
    // enough cells that their derivatives take turns in the caches of a device, and so few that
    // they take but a few steps to time
    constexpr unsigned ManyCells = 32768;
    constexpr unsigned FewCells = 64;
    constexpr int Repetitions = 2;
    // with the kernels after the predictor, whose data the derivatives push out of the caches
    const auto time = [&](std::size_t threshold, unsigned cells, unsigned steps) {
      recording::setDerivativeKeepingThreshold(config, threshold);
      auto proxyConfig = costProxyConfig(config, cells);
      proxyConfig.kernels = {proxy::Kernel::Local};
      // a device that has been idle raises its clocks only under load (see miniSeisSol)
      proxyConfig.warmup = threshold == recording::NeverKeepDerivatives ? 0.3 : 0.0;
      return statistics::parallelSummary(stepTime(proxyConfig, steps, Repetitions)).median;
    };
    const auto writing = time(recording::NeverKeepDerivatives, ManyCells, 100) / ManyCells;
    const auto keeping = time(0, ManyCells, 100) / ManyCells;
    const auto launch = time(0, FewCells, 1000);
    auto threshold = keepingThreshold(writing, keeping, launch);
    // the same on all ranks
    Mpi::mpi.broadcast(&threshold, 0);
    recording::setDerivativeKeepingThreshold(config, threshold);

    const auto times = std::to_string(writing * 1e9) + " ns per cell and step, " +
                       std::to_string(keeping * 1e9) + " ns with them kept";
    if (threshold == recording::NeverKeepDerivatives) {
      logInfo() << "The predictor of" << configName(configValue(config)).c_str()
                << "writes out all time derivatives:" << times.c_str()
                << "(SEISSOL_KEEP_DERIVATIVES).";
    } else {
      logInfo() << "The predictor of" << configName(configValue(config)).c_str()
                << "keeps the time derivatives nobody reads from" << threshold
                << "such cells of a layer on:" << times.c_str() << "(SEISSOL_KEEP_DERIVATIVES).";
    }
  }
}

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
  proxyConfig = withinDeviceMemory(std::move(proxyConfig));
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

auto ruptureFaceCostFactors(const std::vector<ConfigId>& configs,
                            ConfigId reference,
                            const proxy::FrictionLaw& frictionLaw,
                            bool measure) -> std::vector<double> {
  try {
    proxy::checkConfig(ruptureProxyConfig(reference, 1, {proxy::Kernel::GodunovDR}, frictionLaw));
  } catch (const std::invalid_argument& error) {
    logInfo() << "A face of dynamic rupture weighs vertexWeightDynamicRupture:" << error.what();
    return {};
  }

  // as configCostFactors(): enough cells to leave the caches of a host, and to keep a device busy;
  // a quarter of them for the faces (four per cell), whose data take several times the memory of a
  // cell, and still enough of them to fill a device
  constexpr unsigned MeasuredCells = isDeviceOn() ? 50000 : 10000;
  constexpr unsigned MeasuredRuptureCells = MeasuredCells / 4;
  // the FLOPs per cell and per face barely depend on their number
  constexpr unsigned EstimatedCells = 1000;
  const auto sized = [&](const proxy::ProxyConfig& proxyConfig) {
    return measure ? withinDeviceMemory(proxyConfig) : proxyConfig;
  };
  logInfo() << "Determining the cost of a face of dynamic rupture (friction law"
            << proxy::Aux::frictionLaw2str(frictionLaw) << ") relative to a cell of"
            << configName(configValue(reference))
            << (measure ? "by running MiniSeisSol."
                        : "from the FLOPs of its kernels, which leave out the friction law.");

  const auto cellRun = sized(costProxyConfig(reference, measure ? MeasuredCells : EstimatedCells));
  const auto cellCost = loopCost(cellRun, measure) / static_cast<double>(cellRun.cells);
  std::vector<double> factors(builtConfigCount(), 0.0);
  for (const auto config : configs) {
    if (!hasRupture(config)) {
      continue;
    }
    const auto faceRun = sized(ruptureProxyConfig(config,
                                                  measure ? MeasuredRuptureCells : EstimatedCells,
                                                  {proxy::Kernel::GodunovDR},
                                                  frictionLaw));
    const auto cells = static_cast<double>(faceRun.cells);
    const auto costOf = [&](proxy::Kernel kernel) {
      auto run = faceRun;
      run.kernels = {kernel};
      return loopCost(run, measure);
    };
    const auto faces = costOf(proxy::Kernel::GodunovDR);
    const auto corrected = costOf(proxy::Kernel::NeighborDR);
    const auto regular = costOf(proxy::Kernel::Neighbor);
    // per face and cell at it: half of the loop of the faces, which the two cells at a face share,
    // and what the face adds to the correction of the cell; each cell of the proxy has its four
    // faces on the fault
    const auto perFaceAndCell =
        (0.5 * faces + std::max(0.0, corrected - regular)) / (Cell::NumFaces * cells);
    auto factor = perFaceAndCell / cellCost;
    if (measure) {
      // the same factors on all ranks, so that they all weight the cells alike
      const auto summary = statistics::parallelSummary(factor);
      factor = summary.median;
      Mpi::mpi.broadcast(&factor, 0);
      logInfo() << "Relative cost of a face of dynamic rupture at a cell of"
                << configName(configValue(config)) << ": median =" << factor
                << " min =" << summary.min << " max =" << summary.max;

      // What no weight per face carries: the fixed cost of a step of a small cluster of faces, as
      // the difference between the loops of a few faces and of many.
      constexpr unsigned FewCells = 4;
      const auto few = loopCost(
          ruptureProxyConfig(config, FewCells, {proxy::Kernel::GodunovDR}, frictionLaw), true);
      const auto steps = static_cast<double>(costProxyConfig(config, FewCells).timesteps);
      const auto perFace = (faces - few) / (steps * Cell::NumFaces * (cells - FewCells));
      const auto fixed = (few / steps) - (perFace * Cell::NumFaces * FewCells);
      const auto fixedSummary = statistics::parallelSummary(fixed);
      const auto perFaceSummary = statistics::parallelSummary(perFace);
      logInfo() << "A step of a cluster of faces of dynamic rupture costs about"
                << fixedSummary.median * 1e6 << "us plus" << perFaceSummary.median * 1e9
                << "ns per face (medians of the ranks), at cells of"
                << configName(configValue(config));
    } else {
      logInfo() << "Relative cost of a face of dynamic rupture at a cell of"
                << configName(configValue(config)) << ":" << factor;
    }
    factors[config] = factor;
  }
  return factors;
}

auto weightAdjustedCostShares(const std::vector<ConfigId>& configs) -> std::vector<double> {
  std::vector<double> shares(builtConfigCount(), 0.0);
  for (const auto config : configs) {
    shares[config] = dispatchConfig(config, [&](auto cfg) -> double {
      using Cfg = decltype(cfg);
      if constexpr (AlwaysWeightAdjusted<Cfg>) {
        // what a cell costs has it already
        return 0.0;
      }
      const kernels::Spacetime<Cfg> spacetime{};
      const kernels::Local<Cfg> local{};
      const kernels::Neighbor<Cfg> neighbor{};
      CellLocalInformation cellInformation;
      cellInformation.faceTypes.fill(FaceType::Regular);
      cellInformation.neighborConfigIds.fill(configIdOf<Cfg>());
      const std::array<CellDRMapping<Cfg>, Cell::NumFaces> drMapping{};
      auto regular = spacetime.metrics();
      regular += local.metrics(cellInformation.faceTypes);
      regular += neighbor.metrics(cellInformation, drMapping).first;
      return regular.hardwareFlop == 0
                 ? 0.0
                 : static_cast<double>(neighbor.weightAdjustMetrics().hardwareFlop) /
                       static_cast<double>(regular.hardwareFlop);
    });
  }
  return shares;
}

} // namespace seissol::solver
