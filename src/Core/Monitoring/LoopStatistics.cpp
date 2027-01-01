// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "LoopStatistics.h"

#include "Core/Common/Json.h"
#include "Core/Common/Unit.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Monitoring/Stopwatch.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <ctime>
#include <iterator>
#include <mpi.h>
#include <mutex>
#include <optional>
#include <string>
// clock_gettime is POSIX and only declared by the C header
#include <time.h> // NOLINT(modernize-deprecated-headers)
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol {

LoopStatistics::Region::Region(std::string name, bool includeInSummary)
    : name(std::move(name)), includeInSummary(includeInSummary) {}

void LoopStatistics::addRegion(const std::string& name, bool includeInSummary) {
  regions_.emplace_back(name, includeInSummary);
}

unsigned LoopStatistics::getRegion(const std::string& name) const {
  const auto first = regions_.cbegin();
  const auto it =
      std::find_if(first, regions_.cend(), [&name](const auto& elem) { return elem.name == name; });
  assert(it != regions_.end());
  return std::distance(first, it);
}

timespec LoopStatistics::begin() {
  timespec beginTime{};
  (void)clock_gettime(CLOCK_MONOTONIC, &beginTime);
  return beginTime;
}

void LoopStatistics::end(unsigned region,
                         unsigned numIterations,
                         unsigned subRegion,
                         const timespec& begin) {
  timespec endTime{};
  (void)clock_gettime(CLOCK_MONOTONIC, &endTime);
  addSample(region, numIterations, subRegion, begin, endTime);
}

void LoopStatistics::addSample(
    unsigned region, unsigned numIterations, unsigned subRegion, timespec begin, timespec end) {
  addTime(region, numIterations, subRegion, seconds(difftime(begin, end)));
}

void LoopStatistics::addTime(unsigned region,
                             unsigned numIterations,
                             unsigned subRegion,
                             double time) {
  if (numIterations > 0) {
    const std::scoped_lock lock(samplesMutex_);
    auto& vars = regions_[region].variables;
    vars.x += numIterations;
    vars.x2 += static_cast<double>(numIterations) * static_cast<double>(numIterations);
    vars.xy += static_cast<double>(numIterations) * time;
    vars.y += time;
    vars.y2 += time * time;
    ++vars.n;

    // only the kernels; the other regions, such as the actor states, overlap with them
    if (recordLayers_ && regions_[region].includeInSummary) {
      if (layers_.size() <= region) {
        layers_.resize(region + 1);
      }
      auto& layers = layers_[region];
      if (layers.size() <= subRegion) {
        layers.resize(subRegion + 1);
      }
      auto& samples = layers[subRegion];
      if (samples.times.size() < MaxLayerSamples) {
        samples.times.push_back(time);
      }
      ++samples.loops;
      samples.iterations = numIterations;
    }
  }
}

void LoopStatistics::addUntimed(
    unsigned region, unsigned numIterations, unsigned subRegion, std::size_t loops, double time) {
  if (numIterations == 0) {
    return;
  }
  const std::scoped_lock lock(samplesMutex_);
  const auto count = static_cast<double>(loops);
  auto& untimed = regions_[region].untimed;
  untimed.loops += count;
  untimed.iterations += count * static_cast<double>(numIterations);
  untimed.time += count * time;

  // the loops of a layer that were timed tell what these take
  if (region < layers_.size() && subRegion < layers_[region].size()) {
    layers_[region][subRegion].loops += loops;
  }
}

LoopStatistics::LayerLoops LoopStatistics::layerLoops(unsigned region, unsigned subRegion) const {
  if (region >= layers_.size() || subRegion >= layers_[region].size()) {
    return {};
  }
  const auto& samples = layers_[region][subRegion];
  if (samples.times.empty()) {
    return {};
  }
  auto times = samples.times;
  const auto middle = times.begin() + static_cast<std::ptrdiff_t>(times.size() / 2);
  std::nth_element(times.begin(), middle, times.end());
  return {.time = *middle, .loops = samples.loops, .iterations = samples.iterations};
}

double LoopStatistics::layerTime(unsigned region, unsigned subRegion) const {
  const auto loops = layerLoops(region, subRegion);
  return loops.time * static_cast<double>(loops.loops);
}

void LoopStatistics::reset() {
  for (auto& region : regions_) {
    region.variables = StatisticVariables();
    region.untimed = Untimed();
  }
  layers_.clear();
}

double LoopStatistics::kernelTime() const {
  double time = 0.0;
  for (const auto& region : regions_) {
    // the regions that are not, such as the actor states, overlap with the kernels
    if (region.includeInSummary) {
      time += region.time();
    }
  }
  return time;
}

json::Value LoopStatistics::printSummary(MPI_Comm comm) {
  const auto nRegions = regions_.size();
  constexpr int NumSumComponents = 9;
  auto sums = std::vector<double>(NumSumComponents * nRegions);
  const double totalTimePerRank = kernelTime();

  // Helper functions to access sums
  const auto getNumIters = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 0];
  };
  const auto getNumItersSquared = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 1];
  };
  const auto getTimeTimesNumIters = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 2];
  };
  const auto getTime = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 3];
  };
  const auto getTimeSquared = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 4];
  };
  const auto getNumberOfSamples = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 5];
  };
  const auto getUntimed = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 6];
  };
  const auto getUntimedIters = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 7];
  };
  const auto getUntimedTime = [&sums](std::size_t region) -> double& {
    return sums[NumSumComponents * region + 8];
  };

  for (unsigned region = 0; region < nRegions; ++region) {
    getNumIters(region) = regions_[region].variables.x;
    getNumItersSquared(region) = regions_[region].variables.x2;
    getTimeTimesNumIters(region) = regions_[region].variables.xy;
    getTime(region) = regions_[region].variables.y;
    getTimeSquared(region) = regions_[region].variables.y2;
    getNumberOfSamples(region) = regions_[region].variables.n;
    getUntimed(region) = regions_[region].untimed.loops;
    getUntimedIters(region) = regions_[region].untimed.iterations;
    getUntimedTime(region) = regions_[region].untimed.time;
  }

  const int rank = seissol::Mpi::rankOf(comm);

  const auto summary = seissol::statistics::parallelSummary(totalTimePerRank);
  logInfo() << "Time spent in compute kernels: mean =" << summary.mean << " std =" << summary.std
            << " min =" << summary.min << " median =" << summary.median << " max =" << summary.max;

  const auto loadImbalance = 1.0 - summary.mean / summary.max;
  logInfo() << "Load imbalance:" << 100.0 * loadImbalance << "%";

  // the time of every region per rank, which the sums below fold together
  std::vector<seissol::statistics::Summary> regionTimes;
  regionTimes.reserve(nRegions);
  for (unsigned region = 0; region < nRegions; ++region) {
    regionTimes.push_back(seissol::statistics::parallelSummary(regions_[region].time()));
  }

  seissol::Mpi::mpi.allreduceContainer(sums, MPI_SUM, comm);

  // time = constant + slope * numIters, over the samples of all ranks
  std::vector<std::optional<seissol::statistics::Regression>> regressions;
  regressions.reserve(nRegions);
  for (unsigned region = 0; region < nRegions; ++region) {
    regressions.push_back(seissol::statistics::regression({.x = getNumIters(region),
                                                           .x2 = getNumItersSquared(region),
                                                           .xy = getTimeTimesNumIters(region),
                                                           .y = getTime(region),
                                                           .y2 = getTimeSquared(region),
                                                           .n = getNumberOfSamples(region)}));
  }

  if (rank == 0) {
    double totalTime = 0.0;
    double timedLoops = 0.0;
    double untimedLoops = 0.0;
    logInfo() << "Regression analysis of compute kernels:";
    for (unsigned region = 0; region < nRegions; ++region) {
      if (!regions_[region].includeInSummary) {
        continue;
      }
      const double y = getTime(region);
      const double n = getNumberOfSamples(region);
      const double time = y + getUntimedTime(region);

      logInfo() << regions_[region].name << "(total time):" << time
                << "s ( =" << UnitTime.formatTime(time).c_str() << ")";

      const std::string constant = "constant";
      const std::string perElement = "per element";
      if (const auto& regression = regressions[region]; regression.has_value()) {
        logInfo() << regions_[region].name << "(" << constant << "):" << regression->constant
                  << "(sample size:" << n << ", standard error:" << regression->constantError
                  << ")";
        logInfo() << regions_[region].name << "(" << perElement << "):" << regression->slope
                  << "(sample size:" << n << ", standard error:" << regression->slopeError << ")";
      } else if (n > 0) {
        // e.g. one cluster on one rank: all loops run over the same elements
        logInfo() << regions_[region].name << "(" << perElement << "):" << y / getNumIters(region)
                  << "(sample size:" << n
                  << ", no regression: the loops do not differ in their size)";
      }
      totalTime += time;
      timedLoops += n;
      untimedLoops += getUntimed(region);
    }

    logInfo() << "Total time spent in compute kernels:" << totalTime
              << "s ( =" << UnitTime.formatTime(totalTime).c_str() << ")";
    if (untimedLoops > 0) {
      logInfo() << "Of the loops of the compute kernels,"
                << 100.0 * timedLoops / (timedLoops + untimedLoops)
                << "% were timed, and the others count with the mean time of these.";
    }
  }

  json::Value result;
  result["total"] = monitoring::toJson(summary);
  result["loadImbalance"] = loadImbalance;
  auto& regions = result["regions"] = json::Value::object();
  for (unsigned region = 0; region < nRegions; ++region) {
    auto& entry = regions[regions_[region].name];
    entry["includedInTotal"] = regions_[region].includeInSummary;
    entry["time"] = monitoring::toJson(regionTimes[region]);
    entry["iterations"] = getNumIters(region) + getUntimedIters(region);
    entry["loops"] = getNumberOfSamples(region) + getUntimed(region);
    entry["samples"] = getNumberOfSamples(region);
    // the regions outside of the total time count no elements, but states
    const auto& regression = regressions[region];
    if (regions_[region].includeInSummary && regression.has_value()) {
      entry["regression"]["constant"] = regression->constant;
      entry["regression"]["constantError"] = regression->constantError;
      entry["regression"]["perElement"] = regression->slope;
      entry["regression"]["perElementError"] = regression->slopeError;
    }
  }
  return result;
}

} // namespace seissol
