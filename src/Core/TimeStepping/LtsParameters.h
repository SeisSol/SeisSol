// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LTSPARAMETERS_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LTSPARAMETERS_H_

#include "Core/TimeStepping/Clustering/ClusterCostModel.h"

#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace seissol::initializer::parameters {

/// The vertex weights of the partition, by their number in the parameter file (LtsWeightTypeId);
/// see WeightsModels.h for what each of them balances. `Count` is how many there are.
enum class LtsWeightsTypes : int {
  ExponentialWeights = 0,
  ExponentialBalancedWeights,
  EncodedBalancedWeights,
  Count
};

/// How the cells weigh in the partition of the mesh: by what a cell and each of its faces of
/// dynamic rupture and of a free surface with gravity cost relative to each other, or by costs
/// measured in a run before.
struct VertexWeightParameters {
  std::uint64_t weightElement{100};
  std::uint64_t weightDynamicRupture{100};
  std::uint64_t weightFreeSurfaceWithGravity{100};
  //! the costs of the cells measured in a run before (output.vertexweightoutput), to partition by
  //! in place of the weights above; none if empty
  std::string measuredCosts;
  //! how many short runs go before the run, each measuring the costs of the cells for the
  //! partition of the next one
  unsigned cycles{0};
  //! how long each of these runs is, in time steps of the largest time cluster
  unsigned cycleSteps{20};
};

/// The cost that merging clusters is compared with.
enum class AutoMergeCostBaseline {
  /// Use cost without wiggle and cluster merge as baseline
  MaxWiggleFactor,
  /// First find best wiggle factor (without merge) and use this as baseline
  BestWiggleFactor,
};

/// How the rates and the wiggle factor of the clustering get chosen (see LadderSearch).
enum class LtsClusteringSearch {
  /// Sweep the wiggle factor on a grid, merging clusters from the top. The rate vector is
  /// taken as given.
  Legacy,
  /// Choose the rate vector as well, by shortest path on the divisor lattice.
  Lattice,
};

/// How the cells get clustered by their time steps (ClusteredLTS and the Lts... fields of
/// `&Discretization`); by default, all cells take the same time step. The constructor aborts the
/// run for values that make no sense.
class LtsParameters {
  private:
  // a single rate of 1: global time stepping
  std::vector<uint64_t> rate_{1};
  double wiggleFactorMinimum_{1.0};
  double wiggleFactorStepsize_{0.01};
  bool wiggleFactorEnforceMaximumDifference_{true};
  int maxNumberOfClusters_{std::numeric_limits<int>::max() - 1};
  bool autoMergeClusters_{false};
  // no loss allowed
  double allowedPerformanceLossRatioAutoMerge_{1.0};
  AutoMergeCostBaseline autoMergeCostBaseline_{AutoMergeCostBaseline::BestWiggleFactor};
  LtsWeightsTypes ltsWeightsType_{LtsWeightsTypes::ExponentialWeights};
  LtsClusteringSearch clusteringSearch_{LtsClusteringSearch::Legacy};
  double costUpdate_{1.0};
  double costLaunch_{0.0};
  double costFill_{0.0};
  std::uint64_t maxRate_{0};

  public:
  [[nodiscard]] std::vector<uint64_t> getRate() const;
  [[nodiscard]] bool isWiggleFactorUsed() const;
  [[nodiscard]] double getWiggleFactorMinimum() const;
  [[nodiscard]] double getWiggleFactorStepsize() const;
  [[nodiscard]] bool getWiggleFactorEnforceMaximumDifference() const;
  [[nodiscard]] int getMaxNumberOfClusters() const;
  [[nodiscard]] bool isAutoMergeUsed() const;
  [[nodiscard]] double getAllowedPerformanceLossRatioAutoMerge() const;
  [[nodiscard]] AutoMergeCostBaseline getAutoMergeCostBaseline() const;
  [[nodiscard]] LtsWeightsTypes getLtsWeightsType() const;
  [[nodiscard]] LtsClusteringSearch getClusteringSearch() const;
  /// Upper bound on a single ratio between adjacent clusters; 0 means unbounded. Only the
  /// lattice search can honor this, because the legacy search does not choose the rates.
  [[nodiscard]] std::uint64_t getMaxRate() const;
  [[nodiscard]] ClusterCostModel getClusterCostModel() const;

  LtsParameters() = default;

  LtsParameters(const std::vector<uint64_t>& rates,
                double wiggleFactorMinimum,
                double wiggleFactorStepsize,
                bool wigleFactorEnforceMaximumDifference,
                int maxNumberOfClusters,
                bool ltsAutoMergeClusters,
                double allowedPerformanceLossRatioAutoMerge,
                AutoMergeCostBaseline autoMergeCostBaseline,
                LtsWeightsTypes ltsWeightsType,
                LtsClusteringSearch clusteringSearch = LtsClusteringSearch::Legacy,
                double costUpdate = 1.0,
                double costLaunch = 0.0,
                double costFill = 0.0,
                std::uint64_t maxRate = 0);
};

/// How the largest time step of a cell follows from its shape, its order and its wave speed (see
/// CellTimestep).
enum class CflRule {
  /// by the radius of the insphere and the order
  Insphere,
  /// by the trace constant of the cell
  TraceConstant
};

/// The time stepping of a run: the CFL number, the largest time step (`fixtimestep`) and the end
/// time in seconds, the clustering, and the weights of the partition.
struct TimeSteppingParameters {
  VertexWeightParameters vertexWeight{};
  /// the CFL number of the rule `cflRule`
  double cfl{0.5};
  CflRule cflRule{CflRule::Insphere};
  // without attenuation; with it, the reader derives the default from its central frequency
  double maxTimestepWidth{5000.0};
  double endTime{15.0};
  LtsParameters lts;

  TimeSteppingParameters() = default;

  TimeSteppingParameters(VertexWeightParameters vertexWeight,
                         double cfl,
                         CflRule cflRule,
                         double maxTimestepWidth,
                         double endTime,
                         LtsParameters lts);
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LTSPARAMETERS_H_
