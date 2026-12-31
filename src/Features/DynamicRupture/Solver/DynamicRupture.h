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

#include <type_traits>
#include <variant>

namespace seissol::kernels {

/// The interpolation of the space-time predictor onto the faults, for the configuration `Cfg`.
template <typename Cfg>
class DynamicRupture : public Kernel<Cfg> {
  public:
  using real = Real<Cfg>;

  private:
  dynamicRupture::kernel::evaluateAndRotateQAtInterpolationPoints<Cfg> krnlPrototype_;
  kernels::Time<Cfg> timeKernel_;
  // (the kernels of a configuration whose cells cannot have further stress fields are void)
  template <typename KernelT>
  using IfAvailable = std::conditional_t<std::is_void_v<KernelT>, std::monostate, KernelT>;
  IfAvailable<weakSymmetry::kernel::addTraction<Cfg>> tractionKrnlPrototype_;
#ifdef ACL_DEVICE
  dynamicRupture::kernel::gpu_evaluateAndRotateQAtInterpolationPoints<Cfg> gpuKrnlPrototype_;
  dynamicRupture::kernel::gpu_projectToDR<Cfg> gpuCombinedKrnlPrototype_;
  IfAvailable<weakSymmetry::kernel::gpu_addTraction<Cfg>> gpuTractionKrnlPrototype_;
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif

  public:
  DynamicRupture() = default;

  void setGlobalData(const CompoundGlobalData<Cfg>& global) override;

  void spaceTimeInterpolation(
      const DRFaceInformation& faceInfo,
      const DRGodunovData<Cfg>* godunovData,
      const real* timeDerivativePlus,
      const real* timeDerivativeMinus,
      real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
      real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>]
                             [seissol::tensor::QInterpolated<Cfg>::size()],
      const real* timeDerivativePlusPrefetch,
      const real* timeDerivativeMinusPrefetch,
      const real* coeffs);

  /// Adds the tractions of the further stress fields of both cells (see LTSWeakSymmetry) to what
  /// spaceTimeInterpolation() gives; `tractionOfFieldsPlus` and `tractionOfFieldsMinus` are the
  /// matrices of the face for them (see seissol::DynamicRupture::TractionOfFieldsPlus).
  void addTractionOfFields(
      const DRFaceInformation& faceInfo,
      const real* timeDerivativePlus,
      const real* timeDerivativeMinus,
      const real* tractionOfFieldsPlus,
      const real* tractionOfFieldsMinus,
      real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
      real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>]
                             [seissol::tensor::QInterpolated<Cfg>::size()]) const;

  /// As spaceTimeInterpolation() for all faces of a layer, with the tractions of the fields where
  /// its batches have them.
  void batchedSpaceTimeInterpolation(recording::ConditionalTable& table,
                                     const real* coeffs,
                                     seissol::parallel::runtime::StreamRuntime& runtime);

  /// `withFields`: whether the tractions of the further stress fields get added
  [[nodiscard]] PerformanceEstimate metrics(const DRFaceInformation& faceInfo,
                                            bool withFields = false) const;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_DYNAMICRUPTURE_H_
