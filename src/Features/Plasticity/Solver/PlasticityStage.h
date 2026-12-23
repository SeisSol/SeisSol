// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITYSTAGE_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITYSTAGE_H_

#include "Core/Common/Executor.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "Features/Plasticity/Solver/Storage.h"

#include <cstddef>
#include <cstdint>

namespace seissol::kernels {

/**
 * The plasticity of the cells of a cell cluster, which yield after each correction where the
 * stress exceeds the yield criterion; with the relaxation time `tv`.
 */
template <typename Cfg>
class PlasticityStage : public seissol::solver::CellStage<Cfg> {
  public:
  using real = Real<Cfg>;

  PlasticityStage(monitoring::FlopCounter& flopCounter,
                  double tv,
                  CompoundGlobalData<Cfg> globalData,
                  LTS::Layer& layer);

  void beginCorrection(const seissol::solver::StepParams& params) override;
  /// counts the cells whose nodes were checked, and those that yielded
  seissol::solver::CellCounts correctCell(std::size_t cell, LTS::Ref<Cfg>& data) override;
  void endCorrection(const seissol::solver::CellCounts& counts) override;
  void correctDevice(const seissol::solver::StepParams& params,
                     bool recurring,
                     parallel::runtime::StreamRuntime& runtime) override;
  void countCorrection(Executor executor) override;
  void finishPhase() override;

  private:
  monitoring::FlopCounter& flopCounter_;
  double tv_;
  CompoundGlobalData<Cfg> globalData_;
  LTS::Layer& layer_;

  // what the cells share in the current correction
  double timestep_{0};
  real oneMinusIntegratingFactor_{0};
  const model::PlasticityData<Cfg>* plasticity_{nullptr};
  LTSPlasticity::PStrainArray<Cfg>* pstrain_{nullptr};

  // the cells with plasticity, and the FLOPs of the correction of a cell on the host and on the
  // device
  std::size_t plasticCells_{0};
  PlasticityEstimate estimateHost_;
  PlasticityEstimate estimateDevice_;
  std::size_t checkHandle_{};
  std::size_t yieldHandle_{};

  // the corrections on the device that checked the nodes of a cell, for every cell of the layer,
  // and behind them, those in which it yielded; the sums of both, on the device as well; and what
  // these were at the end of the last phase
  memory::MemkindArray<std::int32_t> steps_;
  memory::MemkindArray<std::int64_t> sums_;
  std::int64_t checked_{0};
  std::int64_t yielded_{0};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITYSTAGE_H_
