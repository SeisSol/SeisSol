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
#include "WavePropagation/Solver/Substeps.h"
#include "WavePropagation/Solver/Time.h"

#ifdef ACL_DEVICE
#include <Device/device.h>
#include <iterator>
#include <type_traits>
#include <variant>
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
  /// (joinsSteps in the same file)
  static constexpr bool JoinsStepsOnDevice = !std::is_void_v<kernel::gpu_joinedStep<Cfg>>;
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
                          const Substeps<Cfg>& substeps,
                          bool updateDisplacement,
                          seissol::parallel::runtime::StreamRuntime& runtime) override;

#ifdef ACL_DEVICE
  /**
   * @brief The correctors of the faces of a cell, and computeBatchedAder for its next step, in one
   * kernel: for the cells of the batches `joined` (see recording::JoinedStep).
   *
   * @param coeffs What the predictor of the next step takes.
   * @param dataTable The batches of the layer.
   * @param substep Which of the steps of the cells within one of a neighbor with a larger time step
   * the correctors belong to.
   */
  void computeBatchedJoinedStep(const StepCoefficients<Cfg>& coeffs,
                                recording::ConditionalTable& dataTable,
                                recording::ConditionalTable& joined,
                                std::size_t substep,
                                seissol::parallel::runtime::StreamRuntime& runtime)
    requires JoinsStepsOnDevice;
#endif

  void computeFaceDerivatives(const real* timeDerivativesOrSTP,
                              std::size_t face,
                              real* faceDerivatives) override;
  [[nodiscard]] PerformanceEstimate metrics() const override;
  [[nodiscard]] PerformanceEstimate faceDerivativesMetrics() const override;

  protected:
  kernel::derivative<Cfg> krnlPrototype_;
  kernel::faceDerivatives<Cfg> faceDerivativesKrnlPrototype_;

  kernel::fsgKernel<Cfg> fsgKernelPrototype_;

#ifdef ACL_DEVICE
  /// Runs the members `member` of a kernel that predicts cells of a layer side by side, each over
  /// the cells of its batch in `table`, if there is one: the first member writes the derivatives
  /// out, the second one keeps them, and further ones do so as well, but leave the integrals over
  /// the steps `substeps` of the neighbors. `bind(krnl, batch)` hands the kernel what it takes
  /// beyond the operands of the predictor, which it finds in the batches of the layer, `dataTable`.
  template <typename KernelT, typename BindT>
  void predictCells(const KernelT& prototype,
                    const StepCoefficients<Cfg>& coeffs,
                    recording::ConditionalTable& dataTable,
                    recording::ConditionalTable& table,
                    const Substeps<Cfg>& substeps,
                    seissol::parallel::runtime::StreamRuntime& runtime,
                    const BindT& bind);

  kernel::gpu_derivative<Cfg> deviceKrnlPrototype_;
  std::conditional_t<JoinsStepsOnDevice, kernel::gpu_joinedStep<Cfg>, std::monostate>
      deviceJoinedStepKrnlPrototype_;
  // (not where the surface hands its cells a trace, see LocalBoundary::moveSurfaceBatched)
  std::conditional_t<SurfaceHandsPressure<Cfg>, std::monostate, kernel::gpu_fsgKernel<Cfg>>
      deviceFsgKernelPrototype_;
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
