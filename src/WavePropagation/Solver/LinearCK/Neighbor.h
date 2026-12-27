// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_NEIGHBOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_NEIGHBOR_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/Neighbor.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/WeightAdjustment.h"
#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::kernels::solver::linearck {

/// The neighbor integration of the linear Cauchy-Kovalevskaya solver. The solver with the
/// space-time predictor (STP) takes it as well.
template <typename Cfg>
class Neighbor : public NeighborKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;

  void computeNeighborsIntegral(LTS::Ref<Cfg>& data,
                                const std::array<const real*, Cell::NumFaces>& neighborTraces,
                                const std::array<const real*, Cell::NumFaces>* coupledTraces,
                                double timeStepWidth) override;

  void computeBatchedNeighborsIntegral(recording::ConditionalTable& table,
                                       seissol::parallel::runtime::StreamRuntime& runtime,
                                       double timeStepWidth) override;

  [[nodiscard]] std::pair<PerformanceEstimate, PerformanceEstimate>
      metrics(const CellLocalInformation& cellInformation,
              const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const override;

  [[nodiscard]] PerformanceEstimate weightAdjustMetrics() const override {
    return decltype(weightAdjustment_)::metrics();
  }

  protected:
  kernel::faceCorrector<Cfg> correctorKrnlPrototype_;
  dynamicRupture::kernel::nodalFlux<Cfg> drKrnlPrototype_;
  // the faces of a companion towards a medium of another kind
  CoupledCorrectorT<Cfg> coupledCorrector_;
  WeightAdjustmentT<Cfg> weightAdjustment_;

#ifdef ACL_DEVICE
  // the correctors of the four faces of a cell at once, with the side of each face as data
  kernel::gpu_faceCorrectors<Cfg> deviceCorrectorsKrnlPrototype_;
  dynamicRupture::kernel::gpu_nodalFlux<Cfg> deviceDrKrnlPrototype_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif
};

} // namespace seissol::kernels::solver::linearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_NEIGHBOR_H_
