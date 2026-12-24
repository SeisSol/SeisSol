// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_NEIGHBOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_NEIGHBOR_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/Neighbor.h"

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

#include <type_traits>

namespace seissol::kernels::solver::nonlinearck {

/// The corrector of every face of a damaged cell: the flux of the face, formed from the cell's own
/// trace of what it transports and the one its neighbour wrote there (a trace of zeros where there
/// is no neighbour, whose ghost rule the pair of the face carries), the flux a fault imposes on its
/// faces, and on the faces towards another medium the corrector of their own (CoupledCorrector).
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

  private:
  /// Stands in for a kernel a configuration does not have.
  struct NoKernel {};

  kernel::faceCorrector<Cfg> correctorPrototype_;
  dynamicRupture::kernel::nodalFlux<Cfg> drPrototype_;
  // the faces towards another medium
  CoupledCorrectorT<Cfg> coupledCorrector_;
  // the inverse of the mass matrix weighed with the Jacobian determinant, which a cell that may be
  // curved applies to what its faces lifted (CurvedParameters)
  std::conditional_t<CurvedParameters<Cfg>, kernel::damageWeightAdjust<Cfg>, NoKernel>
      weightAdjustPrototype_;

#ifdef ACL_DEVICE
  kernel::gpu_faceCorrector<Cfg> deviceCorrectorPrototype_;
  dynamicRupture::kernel::gpu_nodalFlux<Cfg> deviceDrPrototype_;
  std::conditional_t<CurvedParameters<Cfg>, kernel::gpu_damageWeightAdjust<Cfg>, NoKernel>
      deviceWeightAdjustPrototype_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif
};

} // namespace seissol::kernels::solver::nonlinearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_NEIGHBOR_H_
