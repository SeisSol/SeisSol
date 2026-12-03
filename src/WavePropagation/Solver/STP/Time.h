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
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Solver/Spacetime.h"
#include "WavePropagation/Solver/Time.h"

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif // ACL_DEVICE

namespace seissol::kernels::solver::stp {

class Spacetime : public SpacetimeKernel {
  public:
  void setGlobalData(const CompoundGlobalData& global) override;
  void computeAder(const real* coeffs,
                   double timeStepWidth,
                   LTS::Ref& data,
                   LocalTmp& tmp,
                   real* timeIntegrated,
                   real* timeDerivativesOrSTP = nullptr,
                   bool updateDisplacement = false) override;
  void computeBatchedAder(const real* coeffs,
                          double timeStepWidth,
                          LTS::Layer& layer,
                          LocalTmp& tmp,
                          recording::ConditionalPointersToRealsTable& dataTable,
                          bool updateDisplacement,
                          seissol::parallel::runtime::StreamRuntime& runtime) override;

  void computeFaceDerivatives(const real* timeDerivativesOrSTP,
                              std::size_t face,
                              std::size_t side,
                              real* faceDerivatives) override;
  void computeBatchedFaceDerivatives(recording::ConditionalPointersToRealsTable& dataTable,
                                     seissol::parallel::runtime::StreamRuntime& runtime) override;

  [[nodiscard]] PerformanceEstimate metrics() const override;
  [[nodiscard]] PerformanceEstimate faceDerivativesMetrics() const override;

  private:
  // the predictor of a cell, its time integral, and the volume term of the corrector where the
  // build forms it here (LocalTmp::volumeFused)
  void executeSTP(
      double timeStepWidth, LTS::Ref& data, real* timeIntegrated, real* stp, real* volumeFused);

  kernel::spaceTimePredictor krnlPrototype_;
  kernel::faceDerivatives faceDerivativesKrnlPrototype_;

#ifdef ACL_DEVICE
  kernel::gpu_spaceTimePredictor deviceKrnlPrototype_;
  kernel::gpu_faceDerivatives deviceFaceDerivativesKrnlPrototype_;
#endif
};

class Time : public TimeKernel {
  public:
  void setGlobalData(const CompoundGlobalData& global) override;
  void evaluate(const real* coeffs, const real* timeDerivatives, real* timeEvaluated) override;
  void evaluateTrace(const real* coeffs, const real* faceDerivatives, real* faceTrace) override;
  void evaluateTraceBatched(const real* coeffs,
                            const real** faceDerivatives,
                            real** faceTraces,
                            std::size_t numElements,
                            seissol::parallel::runtime::StreamRuntime& runtime) override;
  [[nodiscard]] PerformanceEstimate metrics() const override;
};

} // namespace seissol::kernels::solver::stp

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_TIME_H_
