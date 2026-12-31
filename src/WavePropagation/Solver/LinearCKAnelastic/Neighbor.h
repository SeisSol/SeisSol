// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_NEIGHBOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_NEIGHBOR_H_

#include "Core/Common/Real.h"
#include "Core/Memory/CellLocalInformation.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/FaultLift.h"
#include "WavePropagation/Solver/Neighbor.h"
#include "WavePropagation/Solver/WeightAdjustment.h"

#ifdef ACL_DEVICE
#include "WavePropagation/Solver/FaceTraces.h"
#endif

namespace seissol::kernels::solver::linearckanelastic {
/// The neighbor integration of the anelastic solver: the fluxes go into extended unknowns (Qext) as
/// in Local, which get folded into the unknowns and the memory variables at the end.
template <typename Cfg>
class Neighbor : public NeighborKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;

  void computeNeighborsIntegral(
      LTS::Ref<Cfg>& data,
      const std::array<const real*, Cell::NumFaces>& neighborTraces,
      const std::array<const real*, Cell::NumFaces>* coupledTraces) override;

  void computeBatchedFaceCorrectors(recording::ConditionalTable& table,
                                    std::size_t substep,
                                    seissol::parallel::runtime::StreamRuntime& runtime) override;

  void computeBatchedFaultFluxes(recording::ConditionalTable& table,
                                 seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] std::pair<PerformanceEstimate, PerformanceEstimate>
      metrics(const CellLocalInformation& cellInformation,
              const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const override;

  [[nodiscard]] PerformanceEstimate weightAdjustMetrics() const override {
    return decltype(weightAdjustment_)::metrics();
  }

  protected:
  kernel::faceCorrector<Cfg> correctorKrnlPrototype_;
  kernel::neighbor<Cfg> nKrnlPrototype_;
  // the faces of a companion towards a medium of another kind
  CoupledCorrectorT<Cfg> coupledCorrector_;
  // the faces of faults that hand the cells the state the friction law imposes
  FaultLiftT<Cfg> faultLift_;
  WeightAdjustmentT<Cfg> weightAdjustment_;

#ifdef ACL_DEVICE
  // the correctors of the four faces of a cell at once, with the side of each face as data
  kernels::BatchedFaceCorrectors<Cfg> deviceCorrectorsKrnlPrototype_;
  kernel::gpu_neighbor<Cfg> deviceNKrnlPrototype_;
#endif
};
} // namespace seissol::kernels::solver::linearckanelastic

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_NEIGHBOR_H_
