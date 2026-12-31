// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_EQUILIBRIUMSTAGE_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_EQUILIBRIUMSTAGE_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/Equilibrium/Solver/Storage.h"
#include "GeneratedCode/kernel.h"

#include <cstddef>
#include <type_traits>

namespace seissol::equilibrium {

/**
 * The pre-run for the equilibrium in the cells of a cell cluster: the weight pulls at them, what
 * holds the boundary of the model pushes back, and their motion fades (see
 * codegen/kernels/equilibrium.py). The weight is in the predictions as well, so that a state at
 * rest stays as it is, however wide the steps of the cells and those of their neighbors are.
 */
template <typename Cfg>
class EquilibriumStage : public solver::CellStage<Cfg> {
  public:
  using real = Real<Cfg>;

  /// Whether the build has the kernels where the cells compute: a solver needs a Taylor expansion
  /// in time for them, and a device TensorForge.
#ifdef ACL_DEVICE
  static constexpr bool Available = !std::is_void_v<kernel::gpu_equilibrium<Cfg>>;
#else
  static constexpr bool Available = !std::is_void_v<kernel::equilibrium<Cfg>>;
#endif

  /// The gravity `gravitationalAcceleration` pulls down (along -z); the motion fades at the rate
  /// `damping` (in 1/s), which each step reads anew, and which so has to outlive the stage.
  EquilibriumStage(monitoring::FlopCounter& flopCounter,
                   CompoundGlobalData<Cfg> globalData,
                   LTS::Layer& layer,
                   double gravitationalAcceleration,
                   const double& damping);

  [[nodiscard]] bool predicts() const override { return true; }
  void beginPrediction(const solver::StepParams& params) override;
  void predictCell(std::size_t cell,
                   LTS::Ref<Cfg>& data,
                   real* integral,
                   real* derivatives) override;
  void predictDevice(const solver::StepParams& params,
                     parallel::runtime::StreamRuntime& runtime) override;

  void beginCorrection(const solver::StepParams& params) override;
  std::size_t correctCell(std::size_t cell, LTS::Ref<Cfg>& data) override;
  void correctDevice(const solver::StepParams& params,
                     bool recurring,
                     parallel::runtime::StreamRuntime& runtime) override;
  void countCorrection() override;

  private:
  /// what the velocity gains by the weight, integrated over a step of the width `timestep`
  [[nodiscard]] double integratedWeight(double timestep) const;
  /// the share of the velocities that is lost over a step of the width `timestep`
  [[nodiscard]] double loss(double timestep) const;

  monitoring::FlopCounter& flopCounter_;
  CompoundGlobalData<Cfg> globalData_;
  LTS::Layer& layer_;
  double gravitationalAcceleration_;
  const double& damping_;

  // what the cells share in the current step
  double integratedWeight_{0};
  double timestep_{0};
  double loss_{0};
  const LTSEquilibrium::RateArray<Cfg>* rate_{nullptr};

  std::size_t metric_{};
};

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_SOLVER_EQUILIBRIUMSTAGE_H_
