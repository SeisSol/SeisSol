// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOMMON_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOMMON_H_

#include "Core/Common/Real.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Solver.h"

namespace seissol::kernels {
/// The time integration of the neighbors of a cell of the configuration `Cfg`.
template <typename Cfg>
struct TimeCommon {
  using real = Real<Cfg>;

  /**
   * Provides the time integrals of the neighbors at the regular faces of a cell, over the time step
   * of the cell: the one that the neighbor holds, if it provides one (see
   * LtsSetup::neighborBuffer()), or else that of its derivatives. Faces whose neighbor computes in
   * another configuration are left to ConfigBoundary.
   *
   * @param time the kernel that integrates the derivatives
   * @param cellInformation the face types, the configurations of the face neighbors and the LTS
   * setup of the cell
   * @param timeCoeffs time integration basis coefficients for the neighbors with the same time step
   * @param subtimeCoeffs time integration basis coefficients for the neighbors with a larger time
   * step: for the part of it that the step of the cell covers
   * @param timeDofs pointers to the time integrals or the time derivatives of the four neighboring
   * cells (see LTS::FaceNeighbors)
   * @param integrationBuffer memory for the integrals of the derivatives: a buffer per face, which
   * no other thread may use at the same time
   * @param timeIntegrated output: pointers to the time integrals of the four neighboring cells, in
   * `timeDofs` or in `integrationBuffer`; the entries of the other faces are left as they are
   **/
  static void computeIntegrals(Time<Cfg>& time,
                               const CellLocalInformation& cellInformation,
                               const real* timeCoeffs,
                               const real* subtimeCoeffs,
                               const std::array<void*, Cell::NumFaces>& timeDofs,
                               const std::array<real*, Cell::NumFaces>& integrationBuffer,
                               std::array<real*, Cell::NumFaces>& timeIntegrated);

  /// The integrals that computeIntegrals() computes, on the device: those of the derivatives of the
  /// neighbors in the batches of `table` (see recording::NeighIntegrationRecorder).
  static void computeBatchedIntegrals(Time<Cfg>& time,
                                      const real* timeCoeffs,
                                      const real* subtimeCoeffs,
                                      recording::ConditionalTable& table,
                                      seissol::parallel::runtime::StreamRuntime& runtime);

  TimeCommon() = delete;
};
} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOMMON_H_
