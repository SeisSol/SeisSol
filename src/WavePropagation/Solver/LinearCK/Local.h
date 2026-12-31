// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_LOCAL_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_LOCAL_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Solver/CurvedSplit.h"
#include "WavePropagation/Solver/Local.h"
#include "WavePropagation/Solver/LocalBoundary.h"

#include <memory>

#ifdef ACL_DEVICE
#include "WavePropagation/Solver/FaceOutputs.h"

#include <Device/device.h>
#endif

namespace seissol::kernels::solver::linearck {

/// The local integration of the linear Cauchy-Kovalevskaya solver. The solver with the space-time
/// predictor (STP) takes it as well.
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
  kernel::volume<Cfg> volumeKernelPrototype_;
  kernel::faceTrace<Cfg> faceTraceKernelPrototype_;
  // the volume term of the cells of a configuration whose cells may be curved
  kernels::CurvedSplitT<Cfg> curvedSplit_;

  //! the boundary conditions that the local integral computes
  LocalBoundary<Cfg> boundary_;

#ifdef ACL_DEVICE
  // the traces of the four faces of a cell at once, with the side of each face as data
  kernels::FaceOutputs<Cfg> faceOutputs_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif
};

} // namespace seissol::kernels::solver::linearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_LOCAL_H_
