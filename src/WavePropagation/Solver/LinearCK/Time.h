// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_TIME_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_TIME_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Spacetime.h"
#include "WavePropagation/Solver/Time.h"

#ifdef ACL_DEVICE
#include <Device/device.h>
#include <iterator>
#endif // ACL_DEVICE

namespace seissol::kernels::solver::linearck {

/// The predictor of the linear Cauchy-Kovalevskaya solver: the time derivatives of the unknowns at
/// the start of the step, each computed from the one before by the equation, and the integral of
/// their Taylor series.
template <typename Cfg>
class Spacetime : public SpacetimeKernel<Cfg> {
  public:
  using real = Real<Cfg>;

#ifdef ACL_DEVICE
  /// With the second member of the kernel, which the code generator writes where it can keep the
  /// derivatives on the chip (predictorKeepsDerivatives in codegen/kernels/aderdg/linearck.py).
  static constexpr bool KeepsDerivativesOnDevice =
      std::size(kernel::gpu_derivative<Cfg>::ExecutePtrs) > 1;
#endif

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;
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
                                     std::size_t face,
                                     seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] PerformanceEstimate metrics() const override;
  [[nodiscard]] PerformanceEstimate faceDerivativesMetrics() const override;

  protected:
  kernel::derivative<Cfg> krnlPrototype_;
  kernel::faceDerivatives<Cfg> faceDerivativesKrnlPrototype_;

  kernel::fsgKernel<Cfg> fsgKernelPrototype_;

#ifdef ACL_DEVICE
  kernel::gpu_derivative<Cfg> deviceKrnlPrototype_;
  kernel::gpu_faceDerivatives<Cfg> deviceFaceDerivativesKrnlPrototype_;
  kernel::gpu_fsgKernel<Cfg> deviceFsgKernelPrototype_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif
};

/// Evaluates the Taylor series of the time derivatives that Spacetime computes.
template <typename Cfg>
class Time : public TimeKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;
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
                            void* stream) override;
  [[nodiscard]] PerformanceEstimate metrics() const override;

  private:
  // the Taylor sum of the derivatives, with the global matrices it reads bound (the elevations
  // of the degrees where the derivatives are kept in the bases of their degrees)
  kernel::derivativeTaylorExpansion<Cfg> evaluateKrnlPrototype_;
};

} // namespace seissol::kernels::solver::linearck

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_TIME_H_
