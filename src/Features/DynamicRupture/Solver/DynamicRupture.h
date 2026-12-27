// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Kernel.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <vector>

namespace seissol::kernels {

/// The state of both sides of a fault face at its points and the points in time the friction law
/// is evaluated at, for the configuration `Cfg`, from the traces of their time derivatives on the
/// face (LTS::FaceBuffers). Each side writes those in its own parametrisation of the face, which
/// the member of the kernel for that side reads: the plus side with the face basis at the points,
/// the minus side through the reflection of the face as well. A member reads any face of a cell.
template <typename Cfg>
class DynamicRupture : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;

  private:
  dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> krnlPrototype_;
  kernels::Time<Cfg> timeKernel_;
#ifdef ACL_DEVICE
  dynamicRupture::kernel::gpu_projectTracesToDR<Cfg> gpuCombinedKrnlPrototype_;
#endif

  public:
  DynamicRupture() = default;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;

  /// What both sides have at the points of the face, in its coordinates, at the points in time of
  /// the friction law.
  ///
  /// @param godunovData the rotation into the coordinates of the face
  /// @param timeDerivativePlus the traces of the time derivatives of the plus side on the face
  /// @param timeDerivativeMinus the same for the minus side
  /// @param qInterpolatedPlus the result for the plus side
  /// @param qInterpolatedMinus the same for the minus side
  /// @param coeffs the coefficients of the evaluations at the points in time of the friction law
  /// (one per point, see TimeBasis::collocate)
  void spaceTimeInterpolation(
      const DRGodunovData<Cfg>* godunovData,
      const real* timeDerivativePlus,
      const real* timeDerivativeMinus,
      real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
      real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>]
                             [seissol::tensor::QInterpolated<Cfg>::size()],
      const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs);

  void batchedSpaceTimeInterpolation(recording::ConditionalTable& table,
                                     const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs,
                                     seissol::parallel::runtime::StreamRuntime& runtime);

  /// what one fault face takes
  [[nodiscard]] PerformanceEstimate metrics() const;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_
