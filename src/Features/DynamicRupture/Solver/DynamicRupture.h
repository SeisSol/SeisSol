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
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <type_traits>
#include <vector>

namespace seissol::kernels {

/// What the friction law reads of the waves on a fault face, at its points and the points in time
/// that the law is evaluated at, for the configuration `Cfg`, from the traces of the time
/// derivatives of both sides on the face (LTS::FaceBuffers): the Riemann problem of the face where
/// the fault hands its cells the traction (FaultHandsTraction), and the states of the two sides
/// otherwise. Each side writes its traces in its own parametrisation of the face: the points are
/// stated in the one of the plus side, and the traces of the minus side are read through the
/// reflection of the face. Any face of a cell is read in the same way.
template <typename Cfg>
class DynamicRupture : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;

  private:
  /// on the host: all points in time at once for the Riemann problem of the face, or a side at a
  /// point in time from its trace there
  std::conditional_t<FaultHandsTraction<Cfg>,
                     dynamicRupture::kernel::projectFaultLoad<Cfg>,
                     dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg>>
      krnlPrototype_;
  kernels::Time<Cfg> timeKernel_;
#ifdef ACL_DEVICE
  std::conditional_t<FaultHandsTraction<Cfg>,
                     dynamicRupture::kernel::gpu_projectFaultLoad<Cfg>,
                     dynamicRupture::kernel::gpu_projectTracesToDR<Cfg>>
      gpuCombinedKrnlPrototype_;
#endif

  public:
  DynamicRupture() = default;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;

  /// What the friction law reads of the waves of both sides on a face, in the coordinates of the
  /// face. Of the three results, only those that the configuration uses are written.
  ///
  /// @param godunovData the matrices of the face
  /// @param timeDerivativePlus the traces of the time derivatives of the plus side on the face
  /// @param timeDerivativeMinus the same for the minus side
  /// @param faultLoad the Riemann problem of the face, where the fault hands its cells the traction
  /// @param qInterpolatedPlus otherwise, the state of the plus side
  /// @param qInterpolatedMinus the same for the minus side
  /// @param coeffs the coefficients of the evaluations at the points in time of the friction law
  /// (one per point, see TimeBasis::collocate)
  void spaceTimeInterpolation(
      const DRGodunovData<Cfg>* godunovData,
      const real* timeDerivativePlus,
      const real* timeDerivativeMinus,
      real faultLoad[dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::Load],
      real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::State],
      real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>][dr::FaultLoadLayout<Cfg>::State],
      const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs);

  /// The same on the device for the faces of a layer whose cells are in its configuration, with the
  /// batches in its table (see recording::DynamicRuptureRecorder).
  void batchedSpaceTimeInterpolation(recording::ConditionalTable& table,
                                     const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs,
                                     seissol::parallel::runtime::StreamRuntime& runtime);

  /// what one fault face takes
  [[nodiscard]] PerformanceEstimate metrics() const;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_
