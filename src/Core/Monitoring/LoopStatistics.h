// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_MONITORING_LOOPSTATISTICS_H_
#define SEISSOL_SRC_CORE_MONITORING_LOOPSTATISTICS_H_

#include "Core/Common/Json.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <fstream>
#include <iomanip>
#include <mutex>
#include <string>
#include <time.h>
#include <unordered_map>
#include <vector>

namespace seissol {
/// The times that the loops of a run take on this rank, summed up by region (e.g. a kernel over the
/// cells of a layer), for the times of the kernels and a regression of the time of a loop over the
/// number of its iterations. Loops may be added from any thread.
class LoopStatistics {
  public:
  /// Adds a region; before any loop gets added. Only those with `includeInSummary` count as kernels
  /// (see kernelTime()); the others overlap with them, such as the states of the clusters.
  void addRegion(const std::string& name, bool includeInSummary = true);

  [[nodiscard]] unsigned getRegion(const std::string& name) const;

  /**
   * The time a loop of a region starts at, for end(). Loops of several clusters can run at the same
   * time (e.g. in a task graph), so each one keeps its own.
   */
  [[nodiscard]] static timespec begin();

  void end(unsigned region, unsigned numIterations, unsigned subRegion, const timespec& begin);

  void addSample(
      unsigned region, unsigned numIterations, unsigned subRegion, timespec begin, timespec end);

  /// adds a loop that took `time` seconds (e.g. on a device, see DeviceTimer)
  void addTime(unsigned region, unsigned numIterations, unsigned subRegion, double time);

  /// Adds loops that nobody has timed, but that take about `time` seconds each: they count for the
  /// time of the kernels, but not for the regression.
  void addUntimed(
      unsigned region, unsigned numIterations, unsigned subRegion, std::size_t loops, double time);

  void reset();

  /**
   * @brief Prints the time spent in the regions, and a regression of it over the iterations.
   *
   * Collective. Returns what it printed, for the run summary (complete on rank 0 only).
   */
  json::Value printSummary(MPI_Comm comm);

  //! @brief The time this rank spent in the regions that count towards the total, the kernels.
  [[nodiscard]] double kernelTime() const;

  //! @brief The regions, by their names; and the time this rank spent in each so far.
  [[nodiscard]] std::size_t regionCount() const { return regions_.size(); }
  [[nodiscard]] const std::string& regionName(unsigned region) const {
    return regions_[region].name;
  }
  [[nodiscard]] double regionTime(unsigned region) const { return regions_[region].time(); }

  /**
   * @brief Keeps the time of the loops per layer as well, from now on: the sub-region of a loop of
   * the time stepping is the layer it computes (its color). For the measured vertex weights; off by
   * default.
   */
  void recordLayers() { recordLayers_ = true; }
  [[nodiscard]] bool recordsLayers() const { return recordLayers_; }

  /// The loops of one region on one layer.
  struct LayerLoops {
    /// The median time of a loop, in seconds. It leaves out the few loops that take much longer
    /// than the others, such as the first ones, which e.g. capture graphs or touch memory for the
    /// first time.
    double time{0};
    std::size_t loops{0};
    /// the number of iterations of a loop, e.g. the cells of the layer
    std::size_t iterations{0};
  };

  //! @brief The loops of `region` on the layer `subRegion` since recordLayers().
  [[nodiscard]] LayerLoops layerLoops(unsigned region, unsigned subRegion) const;

  /**
   * @brief The time the loops of `region` spent on the layer `subRegion` since recordLayers(): the
   * median time of a loop, times the number of loops. Zero for a layer without loops.
   */
  [[nodiscard]] double layerTime(unsigned region, unsigned subRegion) const;

  private:
  //! The loops of one region on one layer.
  struct LayerSamples {
    //! the times of the first MaxLayerSamples loops, for their median
    std::vector<double> times;
    std::size_t loops{0};
    std::size_t iterations{0};
  };
  static constexpr std::size_t MaxLayerSamples = 4096;

  /// The sums over the loops of a region that a regression needs: x is the number of iterations of
  /// a loop, y its time in seconds, n the number of loops.
  struct StatisticVariables {
    double x = 0;
    double x2 = 0;
    double xy = 0;
    double y = 0;
    double y2 = 0;
    unsigned long long n = 0;
  };

  /// The loops of a region that nobody has timed: how many, over how many elements, and for how
  /// long, in seconds.
  struct Untimed {
    double loops = 0;
    double iterations = 0;
    double time = 0;
  };

  /// A region, with what its loops on this rank have summed up to.
  struct Region {
    std::string name;
    bool includeInSummary;
    StatisticVariables variables;
    Untimed untimed;

    [[nodiscard]] double time() const { return variables.y + untimed.time; }

    Region(std::string name, bool includeInSummary);
  };

  std::vector<Region> regions_;
  // the samples of loops that run at the same time
  std::mutex samplesMutex_;

  bool recordLayers_{false};
  //! by region, then by layer
  std::vector<std::vector<LayerSamples>> layers_;
};
} // namespace seissol

#endif // SEISSOL_SRC_CORE_MONITORING_LOOPSTATISTICS_H_
