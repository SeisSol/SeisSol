// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Rettenberger

#include "FlopCounter.h"

#include "Core/Common/Json.h"
#include "Core/Common/Unit.h"
#include "Core/IO/WrittenFiles.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/Statistics.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <mpi.h>
#include <mutex>
#include <optional>
#include <ostream>
#include <string>
#include <utils/logger.h>
#include <vector>

// counted into by the matrix kernels
// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
long long libxsmm_num_total_flops = 0;
// NOLINTNEXTLINE(cppcoreguidelines-avoid-non-const-global-variables)
long long pspamm_num_total_flops = 0;

namespace seissol::monitoring {

void FlopCounter::init(const std::string& outputFileNamePrefix,
                       const std::string& runId,
                       io::WrittenFiles& files) {
  runId_ = runId;
  const std::string outputFileName = outputFileNamePrefix + "-flops.csv";
  const int rank = seissol::Mpi::mpi.rank();
  const auto worldSize = static_cast<size_t>(seissol::Mpi::mpi.size());
  if (rank == 0) {
    files.add(outputFileName, "flops");
    out_.open(outputFileName);
    out_ << "time,";
    const auto datasetHeaders = [&](const std::string& suffix) {
      for (size_t i = 0; i < worldSize; ++i) {
        out_ << "rank_" << i << "_" << suffix << ",";
      }
    };
    datasetHeaders("hw_accumulated");
    datasetHeaders("hw_epoch");
    datasetHeaders("nz_accumulated");
    datasetHeaders("nz_epoch");
    datasetHeaders("kb_accumulated");
    datasetHeaders("kb_epoch");
    out_ << "runId" << '\n' << std::flush;
  }
}

void FlopCounter::registerCounters(Counters& counters) {
  const auto total = [this](std::uint64_t PerformanceEstimate::* member) {
    return [this, member]() -> std::optional<CounterValue> {
      // (the kernels add to the metrics from the threads that run them)
      const std::scoped_lock lock(mutex_);
      std::uint64_t sum = 0;
      for (const auto& metric : metrics_) {
        sum += metric.estimate.*member;
      }
      return CounterValue{.amount = static_cast<double>(sum), .time = {}};
    };
  };
  counters.add(CounterInfo{.name = "hardwareFlop",
                           .rateName = "hardwareFlopPerSecond",
                           .unit = &UnitFlop,
                           .rateUnit = &UnitFlopPerS},
               total(&PerformanceEstimate::hardwareFlop));
  counters.add(CounterInfo{.name = "nonzeroFlop",
                           .rateName = "nonzeroFlopPerSecond",
                           .unit = &UnitFlop,
                           .rateUnit = &UnitFlopPerS},
               total(&PerformanceEstimate::nonzeroFlop));
  counters.add(CounterInfo{.name = "kernelBytes",
                           .rateName = "kernelBytesPerSecond",
                           .unit = &UnitByte,
                           .rateUnit = &UnitBytePerS},
               total(&PerformanceEstimate::kernelBytes));
}

void FlopCounter::printPerformanceUpdate(double wallTime) {
  const int rank = seissol::Mpi::mpi.rank();
  const auto worldSize = static_cast<size_t>(seissol::Mpi::mpi.size());

  auto estimate = PerformanceEstimate{};
  {
    const std::scoped_lock lock(mutex_);
    for (const auto& metric : metrics_) {
      estimate = estimate + metric.estimate;
    }
  }

  const auto diffHWFlops = estimate.hardwareFlop - previousEstimate_.hardwareFlop;
  const auto diffNZFlops = estimate.nonzeroFlop - previousEstimate_.nonzeroFlop;
  const auto diffKB = estimate.kernelBytes - previousEstimate_.kernelBytes;

  previousEstimate_ = estimate;

  const double diffTime = wallTime - previousWallTime_;
  previousWallTime_ = wallTime;

  const double accumulatedHWGflopsPerSecond = estimate.hardwareFlop * 1.e-9 / wallTime;
  const double accumulatedNZGflopsPerSecond = estimate.nonzeroFlop * 1.e-9 / wallTime;
  const double accumulatedKBPerSecond = estimate.kernelBytes * 1.e-9 / wallTime;
  const double previousHWGflopsPerSecond = diffHWFlops * 1.e-9 / diffTime;
  const double previousNZGflopsPerSecond = diffNZFlops * 1.e-9 / diffTime;
  const double previousKBPerSecond = diffKB * 1.e-9 / diffTime;

  if (rank == 0) {
    out_ << wallTime << ",";
  }

  const auto handleFlopsDataset = [&](auto local, const SIUnit& unit, const std::string& message) {
    const auto localOnRanks = seissol::Mpi::mpi.collect(local);

    if (rank == 0) {
      const auto localSummary = seissol::statistics::Summary(localOnRanks);
      // for now, we calculate everything in GFLOP/s, and switch back to FLOP/s for output only
      logInfo() << message.c_str() << unit.formatPrefix(localSummary.sum * 1e9).c_str()
                << "(per rank:"
                << unit.formatPrefix(localSummary.mean * 1e9, localSummary.std * 1e9).c_str()
                << ")";
      for (size_t i = 0; i < worldSize; i++) {
        out_ << localOnRanks[i] << ",";
      }
    }
  };

  // make sure to keep it the same width. Otherwise, if may become confusing
  handleFlopsDataset(accumulatedHWGflopsPerSecond, UnitFlopPerS, "HW-FLOP/s since start:");
  handleFlopsDataset(previousHWGflopsPerSecond, UnitFlopPerS, "HW-FLOP/s last epoch: ");
  handleFlopsDataset(accumulatedNZGflopsPerSecond, UnitFlopPerS, "NZ-FLOP/s since start:");
  handleFlopsDataset(previousNZGflopsPerSecond, UnitFlopPerS, "NZ-FLOP/s last epoch: ");
  handleFlopsDataset(accumulatedKBPerSecond, UnitBytePerS, "Kernel B/s since start:");
  handleFlopsDataset(previousKBPerSecond, UnitBytePerS, "Kernel B/s last epoch: ");

  if (rank == 0) {
    // a row per epoch, on disk at once: for reading the file during the run, and so that a run
    // that ends in an abort keeps its last epochs
    out_ << runId_ << '\n' << std::flush;
  }
}

/**
 * Prints the measured FLOP/s.
 */
json::Value FlopCounter::printPerformanceSummary(double wallTime) const {
  // LIBXSMM + PSpaMM
  constexpr std::size_t CodegenFlops = 2;
  constexpr std::size_t BroadcastEntries = 3;

  std::vector<double> flops{};

  flops.push_back(libxsmm_num_total_flops);
  flops.push_back(pspamm_num_total_flops);

  // total first; then by category
  {
    const std::scoped_lock lock(mutex_);
    auto estimate = PerformanceEstimate{};
    for (const auto& metric : metrics_) {
      estimate = estimate + metric.estimate;
    }
    flops.push_back(estimate.nonzeroFlop);
    flops.push_back(estimate.hardwareFlop);
    flops.push_back(estimate.kernelBytes);

    for (const auto& [_, handles] : metricCategories_) {
      auto estimate = PerformanceEstimate{};
      for (const auto& handle : handles) {
        estimate = estimate + metrics_[handle].estimate;
      }
      flops.push_back(estimate.nonzeroFlop);
      flops.push_back(estimate.hardwareFlop);
      flops.push_back(estimate.kernelBytes);
    }
  }

  Mpi::mpi.allreduceContainer(flops, MPI_SUM);

#ifndef NDEBUG
  logInfo() << "Total    libxsmm HW-FLOP: " << UnitFlop.formatPrefix(flops[0]).c_str();
  logInfo() << "Total     pspamm HW-FLOP: " << UnitFlop.formatPrefix(flops[1]).c_str();
#endif
  const auto totalNonZeroFlops = flops[CodegenFlops + 0];
  const auto totalHardwareFlops = flops[CodegenFlops + 1];
  const auto totalKernelBytes = flops[CodegenFlops + 2];

  const auto percentageUsefulFlops = totalNonZeroFlops / totalHardwareFlops * 100;

#ifdef ACL_DEVICE
  if constexpr (KernelHardwareFlopSource == HardwareFlopSource::HostKernels) {
    logInfo() << "The HW-FLOP are those of the host kernels: the device code generator does not "
                 "report the arithmetic it emits.";
  }
#endif
  logInfo() << "Total calculated HW-FLOP: " << UnitFlop.formatPrefix(totalHardwareFlops).c_str();
  logInfo() << "Total calculated NZ-FLOP: " << UnitFlop.formatPrefix(totalNonZeroFlops).c_str();
  logInfo() << "Total calculated Kernel B: " << UnitByte.formatPrefix(totalKernelBytes).c_str();
  logInfo() << "NZ part of HW-FLOP:" << percentageUsefulFlops << "%";
  logInfo() << "Total calculated HW-FLOP/s: "
            << UnitFlopPerS.formatPrefix(totalHardwareFlops / wallTime).c_str();
  logInfo() << "Total calculated NZ-FLOP/s: "
            << UnitFlopPerS.formatPrefix(totalNonZeroFlops / wallTime).c_str();
  logInfo() << "Total calculated Kernel B/s: "
            << UnitBytePerS.formatPrefix(totalKernelBytes / wallTime).c_str();

  json::Value summary;
  // whose hardware FLOP and kernel bytes these are: of the host kernels, or of the device kernels
  summary["hardwareFlopOf"] = std::string(hardwareFlopSourceName(KernelHardwareFlopSource));
  summary["hardwareFlop"] = totalHardwareFlops;
  summary["nonzeroFlop"] = totalNonZeroFlops;
  summary["kernelBytes"] = totalKernelBytes;
  summary["hardwareFlopPerSecond"] = totalHardwareFlops / wallTime;
  summary["nonzeroFlopPerSecond"] = totalNonZeroFlops / wallTime;
  summary["kernelBytesPerSecond"] = totalKernelBytes / wallTime;
  auto& categories = summary["categories"] = json::Value::object();

  std::size_t i = 0;
  for (const auto& [catname, _] : metricCategories_) {
    logInfo()
        << catname.c_str() << "calculated HW-FLOP: "
        << UnitFlop.formatPrefix(flops[CodegenFlops + (i + 1) * BroadcastEntries + 1]).c_str();
    logInfo()
        << catname.c_str() << "calculated NZ-FLOP: "
        << UnitFlop.formatPrefix(flops[CodegenFlops + (i + 1) * BroadcastEntries + 0]).c_str();
    logInfo()
        << catname.c_str() << "calculated Kernel B: "
        << UnitByte.formatPrefix(flops[CodegenFlops + (i + 1) * BroadcastEntries + 2]).c_str();
    auto& category = categories[catname];
    category["hardwareFlop"] = flops[CodegenFlops + (i + 1) * BroadcastEntries + 1];
    category["nonzeroFlop"] = flops[CodegenFlops + (i + 1) * BroadcastEntries + 0];
    category["kernelBytes"] = flops[CodegenFlops + (i + 1) * BroadcastEntries + 2];
    ++i;
  }
  return summary;
}

void FlopCounter::incrementMetric(std::size_t handle, const PerformanceEstimate& data) {
  const std::scoped_lock lock(mutex_);
  metrics_[handle].estimate = metrics_[handle].estimate + data;
}

PerformanceEstimate FlopCounter::estimate(const std::vector<std::string>& names) const {
  const std::scoped_lock lock(mutex_);
  auto estimate = PerformanceEstimate{};
  for (const auto& metric : metrics_) {
    if (std::ranges::find(names, metric.name) != names.end()) {
      estimate = estimate + metric.estimate;
    }
  }
  return estimate;
}

std::size_t FlopCounter::addMetric(const std::string& name, const std::string& category) {
  const std::scoped_lock lock(mutex_);
  const auto handle = metrics_.size();

  metrics_.emplace_back(
      Metric{.estimate = PerformanceEstimate{}, .name = name, .category = category});

  metricCategories_[category].push_back(handle);

  return handle;
}

} // namespace seissol::monitoring
