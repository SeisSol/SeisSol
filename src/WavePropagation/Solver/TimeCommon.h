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
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

namespace seissol::kernels {
/// The traces of the neighbors of a cell of the configuration `Cfg` over its time step.
template <typename Cfg>
struct TimeCommon {
  using real = Real<Cfg>;

  /**
   * The trace of each neighbor on its face over the time step of the cell, which the corrector of
   * the face reads: what the neighbor wrote there where that is a trace over the time step already
   * (LtsSetup::neighborBuffer is StepIntegrals or AccumulatedIntegrals), or has one over each of
   * the steps of the cell within the larger one of the neighbor (SubstepIntegrals), or the traces
   * of its time derivatives evaluated over the interval of the cell (Derivatives), which a neighbor
   * writes where these would be too many; the trace of the traction that a fault imposes, where it
   * hands the cell that (FaultHandsTraction); the zero trace of the layer on any other face without
   * neighbor,
   * whose corrector applies the cell's own trace alone.
   *
   * @param time the evaluation of time derivatives
   * @param cellInformation the information of the cell: its LTS setup, the types of its faces, and
   * the configurations of its neighbors (a neighbor of another configuration is converted by
   * ConfigBoundary, which sets the trace of that face).
   * @param subtimeCoeffs the time integration coefficients of the interval of the cell within the
   * time step of a neighbor that takes a larger one
   * @param substep which of the steps of the cell within that time step this is
   * @param faceNeighbors what the four neighbors wrote on the faces (LTS::FaceNeighbors).
   * @param drMapping what the faces of faults take from there (LTS::DRMapping).
   * @param zeroTrace a trace of zeros (LTS::ZeroFaceTrace).
   * @param traceBuffers memory where an evaluated trace goes. Ensure thread safety!
   * @param neighborTraces the four traces over the time step of the cell (either in faceNeighbors,
   * in the storage of the faults, in traceBuffers, or zeroTrace).
   **/
  static void computeNeighborTraces(Time<Cfg>& time,
                                    const CellLocalInformation& cellInformation,
                                    const TimeCoefficients<Cfg>& subtimeCoeffs,
                                    std::size_t substep,
                                    const std::array<void*, Cell::NumFaces>& faceNeighbors,
                                    const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& drMapping,
                                    const real* zeroTrace,
                                    const std::array<real*, Cell::NumFaces>& traceBuffers,
                                    std::array<const real*, Cell::NumFaces>& neighborTraces);

  /**
   * The traces computeNeighborTraces evaluates, for the batches the recorder noted (see
   * recording::NeighIntegrationRecorder); the others the corrector reads where they are.
   **/
  static void computeBatchedNeighborTraces(Time<Cfg>& time,
                                           const TimeCoefficients<Cfg>& subtimeCoeffs,
                                           recording::ConditionalTable& table,
                                           void* stream);

  /// Whether there are traces to evaluate for computeBatchedNeighborTraces().
  static bool hasBatchedNeighborTraces(const recording::ConditionalTable& table);

  TimeCommon() = delete;
};
} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIMECOMMON_H_
