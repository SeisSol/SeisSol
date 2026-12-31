// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHBOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHBOR_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Kernel.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Interface.h"

namespace seissol::kernels {

/// The neighbor integration of the cells of the configuration `Cfg`, the second part of the
/// corrector: the fluxes on their faces, from the traces of both sides, and those from the dynamic
/// rupture. Each solver implements it; the threads of a cluster call the same object at once.
template <typename Cfg>
class NeighborKernel : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;

  ~NeighborKernel() override = default;

  /**
   * @brief Apply the corrector of every face of the cell to its two traces, and the flux the
   * fault supplies on its faces.
   *
   * This step equals the second part of the ADER-DG "corrector": the corrector of a face reads the
   * trace the cell wrote on it after its predictor and the one the neighbor wrote there, applies
   * the flux to the two and lifts the result into the cell; a dynamic rupture face adds the flux of
   * the fault. The neighbor's trace has to be over the time step of the cell: the neighbor wrote it
   * so (same time step, or accumulated over its smaller steps), or it was evaluated from the traces
   * of the neighbor's time derivatives via the TimeKernel (in the case of LTS, if our neighbor is a
   * cell from a larger time cluster).
   *
   * @param data Cell data reference object (contains references to all stored data arrays for that
   * cell)
   * @param neighborTraces The trace of the neighbor on each face, over the time step of the cell;
   * a trace of zeros on a face without neighbor (LTS::ZeroFaceTrace)
   * @param coupledTraces The converted trace of a neighbor whose medium is of another kind (see
   * ConfigBoundary), on such a face, null on the others; or null for none at all
   */
  virtual void
      computeNeighborsIntegral(LTS::Ref<Cfg>& data,
                               const std::array<const real*, Cell::NumFaces>& neighborTraces,
                               const std::array<const real*, Cell::NumFaces>* coupledTraces) = 0;

  /**
   * @brief As computeNeighborsIntegral(), on the device, for the cells of the batches in `table`
   * (see recording::NeighIntegrationRecorder): both of the parts below. `substep` is which of the
   * steps of the cells within one of a neighbor with a larger time step this is (StepParams).
   *
   * The traces of the neighbors have to be there before (see
   * TimeCommon::computeBatchedNeighborTraces() and ConfigBoundary::computeBatchedFromCanonical()).
   */
  void computeBatchedNeighborsIntegral(recording::ConditionalTable& table,
                                       std::size_t substep,
                                       seissol::parallel::runtime::StreamRuntime& runtime) {
    computeBatchedFaceCorrectors(table, substep, runtime);
    computeBatchedFaultFluxes(table, runtime);
  }

  /// The first part: the correctors of the faces. They do not need the flux the fault supplies, but
  /// the traction where it hands the cells that (FaultHandsTraction).
  virtual void computeBatchedFaceCorrectors(recording::ConditionalTable& table,
                                            std::size_t substep,
                                            seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /// The second part: the flux the fault supplies on its faces, and what is left to do for a cell
  /// once it has all of its fluxes.
  virtual void computeBatchedFaultFluxes(recording::ConditionalTable& table,
                                         seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /// What the neighbor integral of a cell with the information `cellInformation` costs: its regular
  /// part, but for the weight of a weight-adjusted cell (weightAdjustMetrics), and what the fault
  /// supplies.
  [[nodiscard]] virtual std::pair<PerformanceEstimate, PerformanceEstimate>
      metrics(const CellLocalInformation& cellInformation,
              const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const = 0;

  /// What a weight-adjusted cell adds to the neighbour integral (see WeightAdjustable): nothing,
  /// where the solver adjusts no cell.
  [[nodiscard]] virtual PerformanceEstimate weightAdjustMetrics() const { return {}; }
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHBOR_H_
