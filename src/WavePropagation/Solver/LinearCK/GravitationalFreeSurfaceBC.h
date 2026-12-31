// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_GRAVITATIONALFREESURFACEBC_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_GRAVITATIONALFREESURFACEBC_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/ODEInt.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"

#include <utility>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalTable.h"

#include <Device/device.h>
#include <tuple>
#include <yateto.h>
#endif

namespace seissol {

/// The gravitational free-surface boundary condition of the configuration `Cfg`.
template <typename Cfg>
class GravitationalFreeSurfaceBc {
  public:
  using real = Real<Cfg>;

  private:
  double gravitationalAcceleration_;

  public:
  explicit GravitationalFreeSurfaceBc(double gravitationalAcceleration)
      : gravitationalAcceleration_(gravitationalAcceleration) {};

  constexpr static PerformanceEstimate metrics(int8_t face) {
#ifdef ACL_DEVICE
    if constexpr (SurfaceHandsPressure<Cfg>) {
      // with the traces of the time derivatives that the face reads
      return PerformanceEstimate::fromKernel<kernel::gpu_fsgTrace<Cfg>>() +
             PerformanceEstimate::fromKernel<kernel::faceDerivatives<Cfg>>(face);
    } else {
      return PerformanceEstimate::fromKernels<kernel::fsgKernel<Cfg>, kernel::gpu_fsgKernel<Cfg>>(
          face);
    }
#else
    return PerformanceEstimate::fromKernel<kernel::fsgKernel<Cfg>>(face);
#endif
  }

  /// Sets the coefficients of the Taylor series of the displacement over a step of the width
  /// `timeStepWidth`: at its end (coeff), and of the integral over it (fsgpower).
  template <typename KernelT>
  static void setSeries(KernelT& kernel, double timeStepWidth) {
    double atEnd = 1;
    double integral = timeStepWidth;
    kernel.fsgpower(0) = integral;
    for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
      atEnd *= timeStepWidth / static_cast<double>(i + 1);
      integral *= timeStepWidth / static_cast<double>(i + 2);
      kernel.coeff(i + 1) = atEnd;
      kernel.fsgpower(i + 1) = integral;
    }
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

    if constexpr (Curvilinear<Cfg>) {
      // the normal turns along a face that may be curved
      kernel.surfaceNormal = boundaryFace.surfaceNormal;
      kernel.surfaceStress = boundaryFace.surfaceStress;
    } else {
      // the kernel reads the rotation in the layout it was generated for, so it
      // takes the stored values rather than anything a view hands out
      kernel.T = boundaryFace.dataT;
      kernel.Tinv = boundaryFace.dataTinv;
    }
    kernel.faceDisplacement = displacementNodalData;
    kernel.Iint = integratedDisplacementNodalData;

    for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
      kernel.dQ(i) = derivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
    setSeries(kernel, timeStepWidth);

    const double rho = materialData.local->getDensity();
    const double g = gravitationalAcceleration_; // [m/s^2]
    const double z = std::sqrt(materialData.local->getLambdaBar() * rho);
    const real invImp = 1 / z;
    const real rhoG = rho * g;

    kernel.invImp = &invImp;
    kernel.rhoG = &rhoG;

    kernel.execute(faceIdx);
  }

#ifdef ACL_DEVICE
  /// The same for the sides `faceIdx` of the cells of the table `dataTable`, on the device; where
  /// the surface hands its cells a trace, kernels::LocalBoundary::moveSurfaceBatched does that
  /// instead.
  template <typename MappingKrnl>
  void evaluateOnDevice(unsigned faceIdx,
                        MappingKrnl&& fsgKernelBase,
                        recording::ConditionalTable& dataTable,
                        double timeStepWidth,
                        device::DeviceInstance& /*device*/,
                        seissol::parallel::runtime::StreamRuntime& runtime)
    requires(!SurfaceHandsPressure<Cfg>)
  {

    using namespace seissol::recording;
    auto* deviceStream = runtime.stream();
    const ConditionalKey key(
        *KernelNames::BoundaryConditions, *ComputationKind::FreeSurfaceGravity, faceIdx);
    if (dataTable.contains(key)) {
      const size_t numElements{
          dataTable[key].get<real*>(inner_keys::Wp::Id::Derivatives)->getSize()};

      auto** constantData =
          dataTable[key].get<real*>(inner_keys::Wp::Id::FSGData)->getDeviceDataPtr();

      auto** derivativesPtrs =
          dataTable[key].get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr();

      auto** displacementsPtrs =
          dataTable[key].get<real*>(inner_keys::Wp::Id::FaceDisplacement)->getDeviceDataPtr();
      auto** integratedDisplacementNodalPtrs =
          dataTable[key].get<real*>(inner_keys::Wp::Id::NodalAvgDisplacements)->getDeviceDataPtr();

      kernel::gpu_fsgKernel<Cfg> kernel = std::forward<MappingKrnl>(fsgKernelBase);

      kernel.invImp = const_cast<const real**>(constantData);
      kernel.rhoG = const_cast<const real**>(constantData);
      kernel.extraOffset_invImp = 0;
      kernel.extraOffset_rhoG = 1;

      for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
        kernel.dQ(i) = const_cast<const real**>(derivativesPtrs);
        kernel.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
      }
      const auto perFace = [&](auto id) {
        return const_cast<const real**>(dataTable[key].template get<real*>(id)->getDeviceDataPtr());
      };
      if constexpr (Curvilinear<Cfg>) {
        // the normal turns along a face that may be curved
        kernel.surfaceNormal = perFace(inner_keys::Wp::Id::SurfaceNormal);
        kernel.surfaceStress = perFace(inner_keys::Wp::Id::SurfaceStress);
      } else {
        kernel.Tinv = perFace(inner_keys::Wp::Id::Tinv);
        kernel.T = perFace(inner_keys::Wp::Id::T);
      }
      kernel.faceDisplacement = displacementsPtrs;
      kernel.Iint = integratedDisplacementNodalPtrs;

      setSeries(kernel, timeStepWidth);

      const auto maxTmpMem = yateto::getMaxTmpMemRequired(kernel);
      auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * numElements) / sizeof(real));

      kernel.numElements = numElements;
      kernel.linearAllocator.initialize(tmpMem.get());
      kernel.streamPtr = deviceStream;
      kernel.execute(faceIdx);
    }
  }
#endif // ACL_DEVICE
};

} // namespace seissol

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCK_GRAVITATIONALFREESURFACEBC_H_
