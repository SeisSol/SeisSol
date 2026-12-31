// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_LOCAL_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_LOCAL_H_

#include "Core/Common/Real.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/CurvedSplit.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Local.h"
#include "WavePropagation/Solver/LocalBoundary.h"

#include <memory>

#ifdef ACL_DEVICE
#include "WavePropagation/Solver/FaceOutputs.h"
#endif

namespace seissol::kernels::solver::linearckanelastic {
/// The local integration of the anelastic solver, which keeps the memory variables apart from the
/// quantities: the volume integral and the fluxes go into extended unknowns (Qext), which get
/// folded into the unknowns and the memory variables at the end.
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
                              bool resetBuffers,
                              const Substeps<Cfg>& substeps,
                              seissol::parallel::runtime::StreamRuntime& runtime) override;

  void evaluateBatchedTimeDependentBc(recording::ConditionalTable& dataTable,
                                      LTS::Layer& layer,
                                      const double* time,
                                      double timeStepWidth,
                                      seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] PerformanceEstimate
      metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const override;

  protected:
  kernel::volumeExt<Cfg> volumeKernelPrototype_;
  kernel::faceTrace<Cfg> faceTraceKernelPrototype_;
  kernel::local<Cfg> localKernelPrototype_;

  //! the volume term of a cell that may be curved
  CurvedSplitT<Cfg> curvedSplit_;

  //! the boundary conditions that the local integral computes
  LocalBoundary<Cfg> boundary_;

#ifdef ACL_DEVICE
  // the traces of the four faces of a cell at once, with the side of each face as data
  kernels::FaceOutputs<Cfg> faceOutputs_;
  kernel::gpu_local<Cfg> deviceLocalKernelPrototype_;
  // folds the extended DOFs into the DOFs and the memory variables, as the neighbor integral does
  kernel::gpu_neighbor<Cfg> deviceFoldKrnlPrototype_;
#endif
};
} // namespace seissol::kernels::solver::linearckanelastic

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_LOCAL_H_
