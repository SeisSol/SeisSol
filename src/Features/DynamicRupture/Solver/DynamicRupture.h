// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_

#include "Core/Kernels/Kernel.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Solver.h"

namespace seissol::kernels {

class DynamicRupture : public Kernel {
  private:
  dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints krnlPrototype_;
  kernels::Time timeKernel_;
#ifdef ACL_DEVICE
  dynamicRupture::kernel::gpu_evaluateAndRotateQAtInterpolationPoints gpuKrnlPrototype_;
  dynamicRupture::kernel::gpu_projectToDR gpuCombinedKrnlPrototype_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif

  public:
  DynamicRupture() = default;

  void setGlobalData(const CompoundGlobalData& global) override;

  void spaceTimeInterpolation(
      const DRFaceInformation& faceInfo,
      const DRGodunovData* godunovData,
      const real* timeDerivativePlus,
      const real* timeDerivativeMinus,
      real qInterpolatedPlus[dr::misc::TimeSteps][seissol::tensor::QInterpolated::size()],
      real qInterpolatedMinus[dr::misc::TimeSteps][seissol::tensor::QInterpolated::size()],
      const real* timeDerivativePlusPrefetch,
      const real* timeDerivativeMinusPrefetch,
      const std::vector<TimeCoefficients>& coeffs);

  // NOLINTNEXTLINE
  void batchedSpaceTimeInterpolation(recording::DrConditionalPointersToRealsTable& table,
                                     const std::vector<TimeCoefficients>& coeffs,
                                     seissol::parallel::runtime::StreamRuntime& runtime);

  [[nodiscard]] PerformanceEstimate metrics(const DRFaceInformation& faceInfo) const;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_
