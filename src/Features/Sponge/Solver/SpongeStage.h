// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SOLVER_SPONGESTAGE_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SOLVER_SPONGESTAGE_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Features/Sponge/Solver/Storage.h"

#include <cstddef>
#include <optional>

#ifdef ACL_DEVICE
#include "GeneratedCode/kernel.h"

#include <type_traits>
#endif

namespace seissol::kernels {

/**
 * The sponge in the cells of a cell cluster: after each correction, the waves of the cells that
 * belong to it decay over the time step.
 */
template <typename Cfg>
class SpongeStage : public seissol::solver::CellStage<Cfg> {
  public:
  using real = Real<Cfg>;

  /// Whether the build has the kernel of the sponge where the cells compute: for a device, only
  /// TensorForge generates the exponential in it.
#ifdef ACL_DEVICE
  static constexpr bool Available = !std::is_void_v<kernel::gpu_sponge<Cfg>>;
#else
  static constexpr bool Available = true;
#endif

  SpongeStage(monitoring::FlopCounter& flopCounter,
              CompoundGlobalData<Cfg> globalData,
              LTS::Layer& layer);

  [[nodiscard]] seissol::solver::CorrectionOrder order() const override {
    return seissol::solver::CorrectionOrder::Damping;
  }

  void beginCorrection(const seissol::solver::StepParams& params) override;
  std::size_t correctCell(std::size_t cell, LTS::Ref<Cfg>& data) override;
  void correctDevice(const seissol::solver::StepParams& params,
                     bool recurring,
                     parallel::runtime::StreamRuntime& runtime) override;
  void countCorrection() override;

  private:
  monitoring::FlopCounter& flopCounter_;
  CompoundGlobalData<Cfg> globalData_;
  LTS::Layer& layer_;

  // what the cells share in the current correction
  double timestep_{0};
  const LTSSponge::RateArray<Cfg>* rate_{nullptr};

  // the cells of the sponge, counted in the first correction: they are not known before the model
  // of the run is
  std::optional<std::size_t> cells_;
  std::size_t metric_{};
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_SPONGE_SOLVER_SPONGESTAGE_H_
