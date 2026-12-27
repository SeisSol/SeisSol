// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_TIME_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_TIME_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/NonLinearCK/Data.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Spacetime.h"
#include "WavePropagation/Solver/Time.h"

namespace seissol::kernels::solver::nonlinearck {

/// The predictor of the nonlinear solver: a cell transports by an operator that is fixed for the
/// step, and its sources are evaluated at points in time.
template <typename Cfg>
class Spacetime : public SpacetimeKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;
  /// `coeffs` holds the integral over the step of both expansions and the rule the step samples
  /// its flux with (CompoundStep): a question about the step and not about a cell, so it is
  /// answered once per step.
  void computeAder(const StepCoefficients<Cfg>& coeffs,
                   double timeStepWidth,
                   LTS::Ref<Cfg>& data,
                   LocalTmp<Cfg>& tmp,
                   real* timeIntegrated,
                   real* timeDerivativesOrSTP,
                   bool updateDisplacement) override;
  void computeBatchedAder(const StepCoefficients<Cfg>& coeffs,
                          double timeStepWidth,
                          LTS::Layer& layer,
                          LocalTmp<Cfg>& tmp,
                          recording::ConditionalTable& dataTable,
                          bool updateDisplacement,
                          seissol::parallel::runtime::StreamRuntime& runtime) override;

  void computeFaceDerivatives(const real* timeDerivativesOrSTP,
                              std::size_t face,
                              real* faceDerivatives) override;
  void computeBatchedFaceDerivatives(recording::ConditionalTable& dataTable,
                                     seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] PerformanceEstimate metrics() const override;
  [[nodiscard]] PerformanceEstimate faceDerivativesMetrics() const override;

  private:
  kernel::damageTransport<Cfg> transportPrototype_;
  kernel::derivative<Cfg> derivativePrototype_;
  kernel::damageStep<Cfg> stepPrototype_;
  kernel::damagePointStep<Cfg> pointStepPrototype_;
  kernel::faceDerivatives<Cfg> faceDerivativesPrototype_;
#ifdef ACL_DEVICE
  kernel::gpu_damageTransport<Cfg> deviceTransportPrototype_;
  kernel::gpu_derivative<Cfg> deviceDerivativePrototype_;
  kernel::gpu_damageStep<Cfg> deviceStepPrototype_;
  kernel::gpu_damagePointStep<Cfg> devicePointStepPrototype_;
  kernel::gpu_faceDerivatives<Cfg> deviceFaceDerivativesPrototype_;
#endif
};

/// Evaluates and integrates in time what a cell of the nonlinear solver transports: its time
/// derivatives hold both the state and what the flux needs besides.
template <typename Cfg>
class Time : public TimeKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;
  /// `coeffs` holds the coefficients of both expansions (CompoundCoefficients).
  void evaluate(const TimeCoefficients<Cfg>& coeffs,
                const real* timeDerivatives,
                real timeEvaluated[tensor::I<Cfg>::size()]) override;
  void evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                     const real* faceDerivatives,
                     real* faceTrace) override;
  void evaluateTraceBatched(const TimeCoefficients<Cfg>& coeffs,
                            const real** faceDerivatives,
                            real** faceTraces,
                            std::size_t numElements,
                            seissol::parallel::runtime::StreamRuntime& runtime) override;
  [[nodiscard]] PerformanceEstimate metrics() const override;

  /// What a cell transports at one instant, from its state at that instant: the stress it
  /// evaluates, its internal variables and the bounds of its waves there.
  static void
      stateToTransport(const real* dofs, const NonLinearLocalData<Cfg>& local, real* transported);
};

} // namespace seissol::kernels::solver::nonlinearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_TIME_H_
