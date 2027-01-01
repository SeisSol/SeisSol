// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_TIME_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_TIME_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Spacetime.h"
#include "WavePropagation/Solver/Time.h"

#ifdef ACL_DEVICE
#include "Core/Common/TensorTraits.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <Device/device.h>
#include <type_traits>
#endif // ACL_DEVICE

namespace seissol::kernels::solver::stp {

#ifdef ACL_DEVICE
/// The kernels that predict the cells of a batch: one for all, or where the material varies inside
/// a cell, a chain of them (predictorInSteps in codegen/kernels/aderdg/stp.py), whose temporaries
/// fit into what a block of threads of a device shares.
template <typename Cfg, bool InSteps = !std::is_void_v<kernel::gpu_predictorOperator<Cfg>>>
struct DevicePredictor {
  kernel::gpu_spaceTimePredictor<Cfg> whole;

  void bindGlobals(const GlobalData<Cfg>& global) { whole.bindGlobals(global); }

  [[nodiscard]] static PerformanceEstimate metrics() {
    return PerformanceEstimate::fromKernel<kernel::gpu_spaceTimePredictor<Cfg>>();
  }
};

template <typename Cfg>
struct DevicePredictor<Cfg, true> {
  /// The start of the fixed point: the time system of a cell without its operator.
  kernel::gpu_predictorStart<Cfg> start;
  /// A step of the fixed point: the operator on the predictor so far, which leaves the right-hand
  /// side of the time system in its place, once for each function of the time basis, and the time
  /// system.
  kernel::gpu_predictorOperator<Cfg> levelOperator;
  kernel::gpu_predictorSystem<Cfg> system;
  /// The time integral of the predictor, and the volume term of the corrector where the predictor
  /// applies it.
  kernel::gpu_predictorFinish<Cfg> finish;

  /// How many steps there are: every one gains an order in time, and the start has the first.
  static constexpr std::size_t Steps = Cfg::ConvergenceOrder - 1;

  /// The functions of the time basis, and how many reals apart the parts of the predictor lie that
  /// belong to them.
  static constexpr std::size_t Levels = Cfg::ConvergenceOrder;
  static constexpr std::size_t LevelDistance = kernels::LastStride<init::spaceTimePredictor<Cfg>>;
  static_assert(kernels::LastStride<init::predictorLevel<Cfg>> *
                        model::MaterialOf<Cfg>::NumQuantities ==
                    LevelDistance,
                "the operator takes such a part to lie as the predictor itself does");

  void bindGlobals(const GlobalData<Cfg>& global) {
    start.bindGlobals(global);
    levelOperator.bindGlobals(global);
    system.bindGlobals(global);
    finish.bindGlobals(global);
  }

  [[nodiscard]] static PerformanceEstimate metrics() {
    return PerformanceEstimate::fromKernel<kernel::gpu_predictorStart<Cfg>>() +
           PerformanceEstimate::fromKernel<kernel::gpu_predictorOperator<Cfg>>() *
               (Steps * Levels) +
           PerformanceEstimate::fromKernel<kernel::gpu_predictorSystem<Cfg>>() * Steps +
           PerformanceEstimate::fromKernel<kernel::gpu_predictorFinish<Cfg>>();
  }
};
#endif // ACL_DEVICE

/// The space-time predictor, for materials with a stiff source term: the unknowns over the time
/// step as polynomials in space and time. Their coefficients follow from small systems in time,
/// solved one degree and quantity after the other, with the stiff rows of the source term implicit.
template <typename Cfg>
class Spacetime : public SpacetimeKernel<Cfg> {
  public:
  using real = Real<Cfg>;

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

  private:
  // the predictor of a cell, its time integral, and the volume term of the corrector where the
  // build forms it here (LocalTmp::volumeFused)
  void executeSTP(double timeStepWidth,
                  LTS::Ref<Cfg>& data,
                  real* timeIntegrated,
                  real* stp,
                  real* volumeFused);

  kernel::spaceTimePredictor<Cfg> krnlPrototype_;
  kernel::faceDerivatives<Cfg> faceDerivativesKrnlPrototype_;

#ifdef ACL_DEVICE
  DevicePredictor<Cfg> devicePredictor_;
  kernel::gpu_faceDerivatives<Cfg> deviceFaceDerivativesKrnlPrototype_;
#endif
};

/// Evaluates the polynomials that Spacetime computes in time (see numerical::LegendreBasis).
template <typename Cfg>
class Time : public TimeKernel<Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;
  void evaluate(const TimeCoefficients<Cfg>& coeffs,
                const real* timeDerivatives,
                real* timeEvaluated) override;
  void evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                     const real* faceDerivatives,
                     real* faceTrace) override;
  void evaluateTraceBatched(const TimeCoefficients<Cfg>& coeffs,
                            const real** faceDerivatives,
                            real** faceTraces,
                            std::size_t numElements,
                            void* stream) override;
  [[nodiscard]] PerformanceEstimate metrics() const override;
};

} // namespace seissol::kernels::solver::stp

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_TIME_H_
