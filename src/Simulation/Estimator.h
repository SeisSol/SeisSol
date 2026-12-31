// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: David Schneller

#ifndef SEISSOL_SRC_SIMULATION_ESTIMATOR_H_
#define SEISSOL_SRC_SIMULATION_ESTIMATOR_H_

#include "Core/Common/ConfigRegistry.h"
#include "Simulation/Bench/Proxy.h"

#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::solver {

/// The time in seconds that the local kernel of `config` takes on this rank, for an amount of work
/// that is the same on all ranks. Collective.
auto miniSeisSol(ConfigId config) -> double;

/// How the work of a cell depends on its configuration: the cost of a cell of each configuration in
/// `configs` relative to a cell of `reference`, indexed by the id of the configuration; 1 for the
/// configurations built that are not in `configs`.
///
/// With `measure`, every rank times the time, local and neighbor kernels of each configuration with
/// the proxy, and all ranks take the median of the ratios over the ranks; collective then.
/// Otherwise, the ratios are those of the hardware FLOPs the kernels count, weighted with the size
/// of a real; that sees nothing of the machine.
auto configCostFactors(const std::vector<ConfigId>& configs, ConfigId reference, bool measure)
    -> std::vector<double>;

/// What a face of dynamic rupture costs each of the two cells at it, relative to a cell of
/// `reference`, for each configuration in `configs` whose material has dynamic rupture, indexed by
/// the id of the configuration; 0 for the others built. Each cell carries half of the work of the
/// faces of a cluster with the friction law `frictionLaw` (the loop of the fault faces, the
/// friction law included) and what the face adds to its own correction.
///
/// With `measure`, every rank times these loops with the proxy, on as many faces as a large cluster
/// has (so that the fixed costs of a loop do not count), and all ranks take the median of the
/// ratios over the ranks; collective then. It also reports what a loop of a few faces costs, the
/// fixed cost of a step of a small cluster of faces, which no weight per face can carry. Otherwise,
/// the ratios are those of the hardware FLOPs the kernels count, weighted with the size of a real;
/// they leave out the friction law. Empty if the proxy has no benchmark of the friction law.
auto ruptureFaceCostFactors(const std::vector<ConfigId>& configs,
                            ConfigId reference,
                            const proxy::FrictionLaw& frictionLaw,
                            bool measure) -> std::vector<double>;

/// What a weight-adjusted cell of each configuration in `configs` adds to the work of a cell of it
/// whose faces are all regular, in proportion to that work, as the clusters count the work (see
/// WeightAdjustable), indexed by the id of the configuration; 0 for the configurations that adjust
/// no cell, for those that adjust every cell (AlwaysWeightAdjusted), where the work of a cell has
/// it already, and for the ones built that are not in `configs`.
auto weightAdjustedCostShares(const std::vector<ConfigId>& configs) -> std::vector<double>;

/**
 * What a step of the time, local and neighbor kernels of a layer costs over the number of its
 * cells: measured at a few sizes, linear in between and, below the smallest and beyond the largest
 * size, along the first and the last stretch (not below zero). A layer of no cells costs nothing.
 * The measured times become non-decreasing, so that noise cannot make a larger layer cheaper than a
 * smaller one.
 */
class LayerCost {
  public:
  LayerCost() = default;

  /// `points`: numbers of cells, increasing, with the time of a step of a layer of that many
  explicit LayerCost(std::vector<std::pair<std::size_t, double>> points);

  /// the time of a step of a layer of `cells` cells
  [[nodiscard]] double operator()(std::size_t cells) const;

  /**
   * What one layer of `first + second` cells saves over a layer of `first` and one of `second`
   * cells, per step: the fixed part of the second layer, and what the smaller layers do not fill of
   * the device or the threads; nothing if one of them is empty.
   */
  [[nodiscard]] double combinedSaving(std::size_t first, std::size_t second) const;

  /// The fixed part of the time of a small layer, as the number of cells that take as long in a
  /// large one.
  [[nodiscard]] double fixedCells() const;

  [[nodiscard]] const std::vector<std::pair<std::size_t, double>>& points() const {
    return points_;
  }

  private:
  std::vector<std::pair<std::size_t, double>> points_;
};

/**
 * Times a step of the time, local and neighbor kernels of a layer of `config` with the proxy, with
 * 8 cells and twice as many each time up to 16384 (on a device, as many of them as fit into an
 * eighth of its memory), or until a step takes longer than 20 ms on all ranks; on every rank (on
 * the device in device builds, with the threads of the rank otherwise).
 * Each size is the median over the ranks: the same on all of them. Collective; takes a few
 * seconds (some 20 ms per size and run, the setup of each run, a warm-up of 0.3 s).
 */
auto measureLayerCost(ConfigId config) -> LayerCost;

/**
 * From how many cells on a launch of their own pays off that takes `launch` seconds, for cells the
 * predictor takes `keeping` seconds for with it, and `writing` seconds without: where they save
 * several times what the launch costs. recording::NeverKeepDerivatives if they save nothing, or no
 * more than the noise of the measurement.
 */
auto keepingThreshold(double writing, double keeping, double launch) -> std::size_t;

/**
 * Sets for each configuration in `configs` from how many cells of a layer on its predictor keeps
 * the time derivatives that nobody reads on the device (see
 * recording::derivativeKeepingThreshold()), if its kernel can: `leastCells` for all of them, or
 * without a value what pays off on this device: then the proxy times the predictor of a large
 * layer, with all cells writing their derivatives and with all keeping them, and that of a few
 * cells, which is what a launch costs; the median over the ranks counts. Collective.
 */
void chooseDerivativeKeeping(const std::vector<ConfigId>& configs,
                             std::optional<std::size_t> leastCells);

} // namespace seissol::solver

#endif // SEISSOL_SRC_SIMULATION_ESTIMATOR_H_
