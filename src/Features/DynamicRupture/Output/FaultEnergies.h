// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTENERGIES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTENERGIES_H_

#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/HostData.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "WavePropagation/Output/Energies.h"

#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace seissol::dr::output {

/**
 * When the energy output stops a run because its faults are at rest: once the slip rates of all
 * faces stayed below their threshold (see DRParameters::terminatorSlipRateThreshold), or the
 * seismic moment rate below `momentRateThreshold`, for longer than `maxTimePostRupture`; the
 * moment rate over the time `interval` between two energy outputs. Neither by default.
 */
struct FaultStop {
  double maxTimePostRupture{std::numeric_limits<double>::max()};
  double momentRateThreshold{-std::numeric_limits<double>::infinity()};
  double interval{};
};

/**
 * The energies of the faults of a run for the energy output: the frictional work (total and
 * static), the seismic moment and the potency of the faces of `faults`, whose sides in another
 * configuration are in `sides`; and the stop of the run once the faults are at rest (FaultStop).
 */
class FaultEnergies : public writer::EnergyContribution {
  public:
  FaultEnergies(DynamicRupture::Storage& faults,
                const FaultSides::Storage& sides,
                GlobalDataStore& globalData,
                FaultStop stop);

  void addEnergies(writer::EnergiesStorage& energies, std::size_t simulationCount) override;

  void addHostData(seissol::initializer::HostData& hostData) override;

  void computeEnergies(writer::EnergiesStorage& energies, bool volume) override;

  void energiesSummed(const writer::EnergiesStorage& energies, double time) override;

  void printEnergies(const writer::EnergiesStorage& energies,
                     std::size_t sim,
                     const writer::EnergyPrinting& printing,
                     bool volume) const override;

  [[nodiscard]] bool mayStop() override;

  private:
  /// whether the times `timeSinceThreshold` (by simulation) since the faults are at rest allow the
  /// run to stop, as `prefixMessage` reports them
  [[nodiscard]] bool mayStop(const std::vector<double>& timeSinceThreshold,
                             const std::string& prefixMessage) const;

  DynamicRupture::Storage& faults_;
  const FaultSides::Storage& sides_;
  GlobalDataStore& globalData_;
  FaultStop stop_;
  bool stopBySlipRate_{false};
  bool stopByMomentRate_{false};
  std::size_t simulationCount_{1};
  std::vector<double> minTimeSinceSlipRateBelowThreshold_;
  std::vector<double> minTimeSinceMomentRateBelowThreshold_;
  std::vector<double> seismicMomentPrevious_;
};

} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTENERGIES_H_
