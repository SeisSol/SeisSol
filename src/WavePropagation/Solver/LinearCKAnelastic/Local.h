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

#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/AnalyticalBoundary.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Local.h"

#include <memory>

namespace seissol::kernels::solver::linearckanelastic {
class Local : public LocalKernel {
  public:
  void setGlobalData(const CompoundGlobalData& global) override;

  void computeIntegral(real* timeIntegratedDoFs,
                       LTS::Ref& data,
                       LocalTmp& tmp,
                       double time,
                       double timeStepWidth) override;

  void computeBatchedIntegral(recording::ConditionalPointersToRealsTable& dataTable,
                              recording::ConditionalIndicesTable& indicesTable,
                              double timeStepWidth,
                              seissol::parallel::runtime::StreamRuntime& runtime) override;

  void evaluateBatchedTimeDependentBc(recording::ConditionalPointersToRealsTable& dataTable,
                                      recording::ConditionalIndicesTable& indicesTable,
                                      LTS::Layer& layer,
                                      double time,
                                      double timeStepWidth,
                                      seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] PerformanceEstimate
      metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes) const override;

  protected:
  kernel::volumeExt volumeKernelPrototype_;
  kernel::localFluxExt localFluxKernelPrototype_;
  kernel::local localKernelPrototype_;

  kernel::fsgFlux fsgFlux_;
  kernel::dirichletFlux dirichletFlux_;
  kernel::localFluxNodal nodalLfKrnlPrototype_;

  kernels::AnalyticalBoundary analyticalBoundary_;

#ifdef ACL_DEVICE
  kernel::gpu_volumeExt deviceVolumeKernelPrototype_;
  kernel::gpu_localFluxExt deviceLocalFluxKernelPrototype_;
  kernel::gpu_local deviceLocalKernelPrototype_;
  kernel::gpu_fluxLocalAll deviceFluxLocalAllKernelPrototype_;
#endif
};
} // namespace seissol::kernels::solver::linearckanelastic

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_LOCAL_H_
