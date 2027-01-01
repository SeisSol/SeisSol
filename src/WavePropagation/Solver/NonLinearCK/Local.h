// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_LOCAL_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_LOCAL_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Solver/Local.h"

namespace seissol::kernels::solver::nonlinearck {

/// What a damaged cell owes itself: the volume term and the source of the quantities that carry no
/// flux, both constant maps on what the predictor produced, and the trace of what it transports on
/// each of its faces. Every face flux is formed in the neighbouring integration, where both traces
/// of a face are -- the faces without a neighbour too, whose ghost rule is folded into their pair.
template <typename Cfg>
class Local : public LocalKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;
  void computeIntegral(real* timeIntegratedDoFs,
                       LTS::Ref<Cfg>& data,
                       LocalTmp<Cfg>& tmp,
                       double time,
                       double timeStepWidth) override;

  void computeBatchedIntegral(recording::ConditionalTable& dataTable,
                              double timeStepWidth,
                              seissol::parallel::runtime::StreamRuntime& runtime) override;

  void evaluateBatchedTimeDependentBc(recording::ConditionalTable& dataTable,
                                      LTS::Layer& layer,
                                      const double* time,
                                      double timeStepWidth,
                                      seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] PerformanceEstimate
      metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const override;

  private:
  kernel::damageCellIntegral<Cfg> cellIntegralPrototype_;
  kernel::faceTrace<Cfg> faceTracePrototype_;

#ifdef ACL_DEVICE
  kernel::gpu_damageCellIntegral<Cfg> deviceCellIntegralPrototype_;
  kernel::gpu_faceTrace<Cfg> deviceFaceTracePrototype_;
#endif
};

} // namespace seissol::kernels::solver::nonlinearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_LOCAL_H_
