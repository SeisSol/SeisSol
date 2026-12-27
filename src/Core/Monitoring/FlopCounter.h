// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer

#ifndef SEISSOL_SRC_CORE_MONITORING_FLOPCOUNTER_H_
#define SEISSOL_SRC_CORE_MONITORING_FLOPCOUNTER_H_

#include "Core/Common/Json.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Monitoring/Metric.h"

#include <fstream>
#include <map>
#include <mutex>
#include <string>
#include <vector>

// Floating point operations performed in the matrix kernels.
// Remark: These variables are updated by the matrix kernels (subroutine.cpp) only in debug builds.
// The GEMM generators write these names into the kernels.

// NOLINTNEXTLINE(readability-identifier-naming,cppcoreguidelines-avoid-non-const-global-variables)
extern long long libxsmm_num_total_flops;
// NOLINTNEXTLINE(readability-identifier-naming,cppcoreguidelines-avoid-non-const-global-variables)
extern long long pspamm_num_total_flops;

namespace seissol::io {
class WrittenFiles;
} // namespace seissol::io

namespace seissol::monitoring {

/// The floating point operations and the bytes of the kernels of a run on this rank, counted by
/// metrics (e.g. the local loops of the wave propagation) that belong to categories. It reports
/// them after every epoch, with the rates of each rank in `<prefix>-flops.csv`, and at the end of
/// the run.
struct FlopCounter {
  public:
  /// Opens the table `<outputFileNamePrefix>-flops.csv` on rank 0 and adds it to `files`; before
  /// the first printPerformanceUpdate().
  void init(const std::string& outputFileNamePrefix,
            const std::string& runId,
            io::WrittenFiles& files);

  /**
   * @brief Registers the hardware and non-zero FLOP and the kernel bytes, summed over all metrics,
   * as counters of the run.
   */
  void registerCounters(Counters& counters);

  /**
   * @brief Prints the rates since the start and of the epoch that ended at @p wallTime, and writes
   * them per rank to the FLOP table.
   *
   * Collective.
   */
  void printPerformanceUpdate(double wallTime);

  /**
   * @brief Prints the FLOP and bytes of the whole simulation, which took @p wallTime.
   *
   * Collective. Returns what it printed, for the run summary.
   */
  json::Value printPerformanceSummary(double wallTime) const;

  /**
   * @brief Counts @p data for the metric; from any thread (e.g. that of host work for the device).
   */
  void incrementMetric(std::size_t handle, const PerformanceEstimate& data);

  /// Adds a metric, and returns its handle for incrementMetric(). Several may have the same name
  /// (see estimate()).
  [[nodiscard]] std::size_t addMetric(const std::string& name, const std::string& category);

  /**
   * @brief What the metrics with one of the @p names have counted on this rank so far.
   */
  [[nodiscard]] PerformanceEstimate estimate(const std::vector<std::string>& names) const;

  private:
  std::ofstream out_;
  std::string runId_;

  /// What the work counted under one handle (see addMetric()) has added up to on this rank.
  struct Metric {
    PerformanceEstimate estimate;
    std::string name;
    std::string category;
  };

  std::vector<Metric> metrics_;
  // for the estimates of the metrics, which work on other threads may increment
  mutable std::mutex mutex_;
  std::map<std::string, std::vector<std::size_t>> metricCategories_;

  PerformanceEstimate previousEstimate_;
  double previousWallTime_ = 0;
};
} // namespace seissol::monitoring

#endif // SEISSOL_SRC_CORE_MONITORING_FLOPCOUNTER_H_
