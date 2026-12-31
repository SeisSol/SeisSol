// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_EQUILIBRIUMFEATURE_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_EQUILIBRIUMFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/Equilibrium/EquilibriumParameters.h"
#include "Features/Equilibrium/Output/RestMonitor.h"

#include <functional>
#include <memory>
#include <string>

namespace seissol::equilibrium {

/**
 * The pre-run for the equilibrium as a feature of a run (see docs/initial-stress.rst): it starts
 * from the stress that an easi file gives, lets the weight pull at the cells, and takes the energy
 * of the motion out of them, until the stress is at rest and carries the weight. It adds the rates
 * at which the cells change by their weight and by what holds the model to the storage of the
 * cells, a cell stage per cluster, and a module that ends the run and writes the stress.
 */
class EquilibriumFeature : public solver::Feature {
  public:
  /// What the pre-run works with.
  struct Settings {
    initializer::parameters::EquilibriumParameters parameters;
    double gravitationalAcceleration;
    /// the file that the stress goes to
    std::string file;
    /// ends the run
    std::function<void()> stop;
  };

  EquilibriumFeature(RunContext& run,
                     Settings settings,
                     GlobalDataStore& globalData,
                     const geometry::MeshReader& mesh);

  [[nodiscard]] const char* name() const override { return "equilibrium"; }

  void addStorage(LTS::Storage& cells) override;

  void recordBatches(LTS::Storage& cells) override;

  /// the start state of the cells, what pulls and holds them, and how the motion fades: all of that
  /// goes by the materials
  void initSideConditions(solver::TimeManager& timeManager, LTS::Storage& cells) override;

  /// the simulated time after which the pre-run gives up; after initSideConditions()
  [[nodiscard]] double endTime() const override { return endTime_; }

  private:
  RunContext& run_;
  Settings settings_;
  GlobalDataStore& globalData_;
  const geometry::MeshReader& mesh_;
  std::unique_ptr<RestMonitor> monitor_;
  /// the rate at which the motion fades [1/s]; the stages read it in every step
  double damping_{0};
  double endTime_{0};
};

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SETUP_EQUILIBRIUMFEATURE_H_
