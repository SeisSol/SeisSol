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
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Interface.h"

namespace seissol::kernels {

/// The neighbor integration of the cells of the configuration `Cfg`, the second part of the
/// corrector: the fluxes from their neighbors, and those from the dynamic rupture. Each solver
/// implements it; the threads of a cluster call the same object at once.
template <typename Cfg>
class NeighborKernel : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;

  ~NeighborKernel() override = default;

  /**
   * @brief Compute the flux contribution of neighboring cells onto the cell, given time-integrated
   * neighbor cell DoFs.
   *
   * This step equals the second part of the ADER-DG "corrector"; meaning that we add the flux
   * contributions from the neighboring cells as well as the dynamic rupture faces. We assume that
   * we have the neighboring values already present in a time-integrated manner. We either take them
   * from the neighboring cells directly (they are usually precomputed), or need to have them
   * pre-computed via the TimeKernel (mostly in the case of LTS, if our neighbor is a cell from a
   * larger time cluster).
   *
   * @param data Cell data reference object (contains references to all stored data arrays for that
   * cell)
   * @param timeIntegrated The time-integrated DoFs of neighboring cells (usually ONLY for regular
   * faces; DR is handled via the data object normally)
   * @param faceNeighborsPrefetch Per face, the data of the flux that is computed next, for the
   * kernels to prefetch
   */
  virtual void
      computeNeighborsIntegral(LTS::Ref<Cfg>& data,
                               const std::array<real*, Cell::NumFaces>& timeIntegrated,
                               const std::array<real*, Cell::NumFaces>& faceNeighborsPrefetch) = 0;

  /**
   * @brief As computeNeighborsIntegral(), on the device, for the cells of the batches in `table`
   * (see recording::NeighIntegrationRecorder).
   *
   * The time integrals of the neighbors have to be computed before (see
   * TimeCommon::computeBatchedIntegrals() and ConfigBoundary::computeBatchedIntegrals()).
   */
  virtual void
      computeBatchedNeighborsIntegral(recording::ConditionalTable& table,
                                      seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  /// The work for a cell: for its regular faces, and for its faces of dynamic rupture.
  [[nodiscard]] virtual std::pair<PerformanceEstimate, PerformanceEstimate>
      metrics(const std::array<FaceType, Cell::NumFaces>& faceTypes,
              const std::array<std::array<uint8_t, 2>, Cell::NumFaces>& neighboringIndices,
              const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const = 0;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NEIGHBOR_H_
