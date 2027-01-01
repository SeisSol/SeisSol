// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIME_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIME_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Kernel.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cassert>
#include <cstddef>
#include <memory>

namespace seissol::kernels {

/// Evaluates the evolution of the unknowns of a cell that the SpacetimeKernel of the same solver
/// computes: at a point in time, its derivatives, or its integral, as the coefficients of the time
/// basis of the solver say (see kernels::timeBasis()).
template <typename Cfg>
class TimeKernel : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;
  /// what an operation in time takes, as the solver of `Cfg` says (see TimeCoefficients)
  using Coefficients = TimeCoefficients<Cfg>;

  ~TimeKernel() override = default;

  /**
    @brief Evaluates a given space-time representation in time.

    Can be used for both point evaluation, derivative computation, and integration.

    Takes the coefficients of the operation from the time basis of the solver (timeBasis<Cfg>()).

    @param coeffs The time basis coefficients.
    @param timeDerivatives A pointer to the input space-time data.
    @param timeEvaluated A pointer to the returned time-evaluated data.
  */
  virtual void
      evaluate(const Coefficients& coeffs, const real* timeDerivatives, real* timeEvaluated) = 0;

  /**
    @brief Evaluates the traces of a space-time representation on a face in time, as `evaluate`
    does in the volume, with the same coefficients.

    @param coeffs The time basis coefficients.
    @param faceDerivatives A pointer to the traces (SpacetimeKernel::computeFaceDerivatives).
    @param faceTrace A pointer to the returned time-evaluated trace.
  */
  virtual void
      evaluateTrace(const Coefficients& coeffs, const real* faceDerivatives, real* faceTrace) = 0;

  /**
    @brief Evaluates the traces of space-time representations on faces in time.

    Cf. the comments to `evaluateTrace`.

    @param coeffs The time basis coefficients.
    @param faceDerivatives A batch pointer to the traces.
    @param faceTraces A batch pointer to the returned time-evaluated traces.
    @param numElements The number of traces to evaluate.
    @param runtime The stream to place the operations on.
  */
  virtual void evaluateTraceBatched(const Coefficients& coeffs,
                                    const real** faceDerivatives,
                                    real** faceTraces,
                                    std::size_t numElements,
                                    seissol::parallel::runtime::StreamRuntime& runtime) = 0;

  [[nodiscard]] virtual PerformanceEstimate metrics() const = 0;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_TIME_H_
