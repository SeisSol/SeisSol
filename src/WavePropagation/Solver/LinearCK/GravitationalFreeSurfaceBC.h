// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_GRAVITATIONALFREESURFACEBC_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_GRAVITATIONALFREESURFACEBC_H_

#include "Core/Common/Real.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <utility>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"

#include <Device/device.h>
#endif

namespace seissol {

/// The gravitational free-surface boundary condition of the configuration `Cfg`.
template <typename Cfg>
class GravitationalFreeSurfaceBc {
  public:
  using real = Real<Cfg>;

  private:
  double gravitationalAcceleration_;

  /// What the kernel weighs the terms of the series in time by, for a step of the width
  /// `timeStepWidth` (by the index of the operands): those of the displacement (coeff, from 1 on)
  /// and those of its integral over the step (fsgpower).
  struct StepWeights {
    std::array<double, Cfg::ConvergenceOrder + 1> displacement{};
    std::array<double, Cfg::ConvergenceOrder + 1> integral{};

    explicit StepWeights(double timeStepWidth) {
      double coeffTmp = 1;
      double powerTmp = timeStepWidth;
      integral[0] = timeStepWidth;
      for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
        coeffTmp *= timeStepWidth / static_cast<double>(i + 1);
        powerTmp *= timeStepWidth / static_cast<double>(i + 2);
        displacement[i + 1] = coeffTmp;
        integral[i + 1] = powerTmp;
      }
    }
  };

  public:
  explicit GravitationalFreeSurfaceBc(double gravitationalAcceleration)
      : gravitationalAcceleration_(gravitationalAcceleration) {};

  constexpr static PerformanceEstimate metrics(int8_t face) {
    return SEISSOL_KERNEL_ESTIMATE(kernel::fsgKernel<Cfg>, kernel::gpu_fsgKernel<Cfg>)(face);
  }

  template <typename MappingKrnl>
  void evaluate(int8_t faceIdx,
                MappingKrnl&& fsgKernelBase,
                const GravitationalFreeSurfaceFace<Cfg>& boundaryFace,
                real* displacementNodalData,
                real* integratedDisplacementNodalData,
                const real* derivatives,
                const real* /*power*/,
                double timeStepWidth,
                CellMaterialData& materialData) {
    // The material constants are shared by every fused simulation, since those
    // share the cell they run in.
    kernel::fsgKernel<Cfg> kernel = std::forward<MappingKrnl>(fsgKernelBase);

    const double rho = materialData.local->getDensity();
    const double g = gravitationalAcceleration_; // [m/s^2]
    const double z = std::sqrt(materialData.local->getLambdaBar() * rho);
    const real invImp = 1 / z;
    const real rhoG = rho * g;

    const StepWeights weights(timeStepWidth);
    kernels::bindOperands<Cfg>(
        kernel,
        kernels::operand<tensor::invImp>(&invImp),
        kernels::operand<tensor::rhoG>(&rhoG),
        kernels::operand<tensor::coeff>(weights.displacement),
        kernels::operand<tensor::fsgpower>(weights.integral),
        kernels::operand<tensor::dQ>(derivatives),
        kernels::operand<tensor::faceDisplacement>(displacementNodalData),
        kernels::operand<tensor::Iint>(integratedDisplacementNodalData),
        // the rotation of the face, or its normal where that turns along the face
        kernels::heldBy(boundaryFace));
    kernel.execute(faceIdx);
  }

#ifdef ACL_DEVICE
  template <typename MappingKrnl>
  void evaluateOnDevice(unsigned faceIdx,
                        MappingKrnl&& fsgKernelBase,
                        recording::ConditionalTable& dataTable,
                        double timeStepWidth,
                        device::DeviceInstance& /*device*/,
                        seissol::parallel::runtime::StreamRuntime& runtime) {

    using namespace seissol::recording;
    const ConditionalKey key(
        *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, faceIdx);
    if (dataTable.contains(key)) {
      kernel::gpu_fsgKernel<Cfg> kernel = std::forward<MappingKrnl>(fsgKernelBase);
      const StepWeights weights(timeStepWidth);
      kernels::bindOperandsBatched<Cfg>(
          kernel,
          dataTable[key],
          kernels::operand<tensor::coeff>(weights.displacement),
          kernels::operand<tensor::fsgpower>(weights.integral),
          kernels::operand<tensor::dQ>(inner_keys::Wp::Id::Derivatives),
          kernels::operand<tensor::faceDisplacement>(inner_keys::Wp::Id::FaceDisplacement),
          kernels::operand<tensor::Iint>(inner_keys::Wp::Id::NodalAvgDisplacements),
          kernels::heldBy<GravitationalFreeSurfaceFace<Cfg>>(inner_keys::Wp::Id::BoundaryFace));
      kernels::runBatched<Cfg>(kernel, runtime, faceIdx);
    }
  }
#endif // ACL_DEVICE
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_GRAVITATIONALFREESURFACEBC_H_
