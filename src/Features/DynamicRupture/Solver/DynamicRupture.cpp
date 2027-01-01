// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "DynamicRupture.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <vector>
#include <yateto.h>
#include <yateto/InitTools.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels {

#ifdef ACL_DEVICE
static_assert(*seissol::recording::DrFaceRelations::Count ==
              Cell::NumFaces * dr::misc::NumFaceRelations);
#endif

template <typename Cfg>
void DynamicRupture<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);
  gpuCombinedKrnlPrototype_.bindGlobals(*global.onDevice);
#endif

  timeKernel_.setGlobalData(global);
}

template <typename Cfg>
void DynamicRupture<Cfg>::spaceTimeInterpolation(
    const DRGodunovData<Cfg>* godunovData,
    const real* timeDerivativePlus,
    const real* timeDerivativeMinus,
    real qInterpolatedPlus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
    real qInterpolatedMinus[dr::misc::TimeSteps<Cfg>][seissol::tensor::QInterpolated<Cfg>::size()],
    const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs) {
  // The lift of the fault into a cell is indexed by the side and the face relation. Relation 0
  // addresses the plus side, relation 1 the minus side at a zero face orientation index, which the
  // canonical vertex numbering guarantees on every interior face.
  static_assert(std::size(dynamicRupture::kernel::nodalFlux<Cfg>::ExecutePtrs) ==
                Cell::NumFaces * dr::misc::NumFaceRelations);
  static_assert(std::size(tensor::V3mTo2nTWDivM<Cfg>::Size) ==
                Cell::NumFaces * dr::misc::NumFaceRelations);

  assert(timeDerivativePlus != nullptr);
  assert(timeDerivativeMinus != nullptr);
  assert((reinterpret_cast<uintptr_t>(&qInterpolatedPlus[0])) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(&qInterpolatedMinus[0])) % Vectorsize == 0);

  // the trace of a side at one point in time, in its own parametrisation of the face: the member
  // of the evaluation is the side, which reads the minus side through the reflection of the face
  alignas(PagesizeStack) real tracePlus[tensor::faceTraceNeighbor<Cfg>::size()];
  alignas(PagesizeStack) real traceMinus[tensor::faceTraceNeighbor<Cfg>::size()];

  dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg> krnl = krnlPrototype_;
  const auto toPoints = [&](std::size_t side, const real* trace, real* qInterpolated) {
    kernels::bindOperands<Cfg>(krnl,
                               kernels::heldBy(*godunovData),
                               kernels::operand<tensor::faceTraceNeighbor>(trace),
                               kernels::operand<tensor::QInterpolated>(qInterpolated));
    krnl.execute(side);
  };
  for (std::size_t timeInterval = 0; timeInterval < dr::misc::TimeSteps<Cfg>; ++timeInterval) {
    timeKernel_.evaluateTrace(coeffs[timeInterval], timeDerivativePlus, tracePlus);
    timeKernel_.evaluateTrace(coeffs[timeInterval], timeDerivativeMinus, traceMinus);
    toPoints(0, tracePlus, qInterpolatedPlus[timeInterval]);
    toPoints(1, traceMinus, qInterpolatedMinus[timeInterval]);
  }
}

template <typename Cfg>
void DynamicRupture<Cfg>::batchedSpaceTimeInterpolation(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM const std::vector<kernels::TimeCoefficients<Cfg>>& coeffs,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  // all points in time of a side of every face in one kernel, a batch per side: a side writes its
  // traces in its own parametrisation of the face, and the member of the kernel is the side, which
  // reads the minus side through the reflection of the face. The two batches write apart, so they
  // run as branches of their own, side by side.
  const auto keyOf = [](std::size_t side) {
    return ConditionalKey(*KernelNames::DrSpaceMap, *ComputationKind::None, side);
  };
  runtime.envMany(
      dr::misc::NumFaceRelations,
      [&](void* stream, std::size_t side) {
        // the coefficients that evaluate a derivative at a point in time, those of the first point
        // first
        const auto coefficientsOf = [&](std::size_t index) -> const auto& {
          return coeffs[index / Cfg::ConvergenceOrder];
        };
        auto krnl = gpuCombinedKrnlPrototype_;
        kernels::bindOperandsBatched<Cfg>(
            krnl,
            table[keyOf(side)],
            kernels::operand<tensor::QDR>(inner_keys::Dr::Id::QInterpolated),
            kernels::operand<tensor::faceDerivatives>(inner_keys::Dr::Id::FaceDerivatives),
            kernels::operand<tensor::TinvT, tensor::TinvTPoints>(inner_keys::Dr::Id::TinvT),
            // where the kernel forms the trace at a point in time apart
            kernels::operand<tensor::faceTraceNeighbor>(inner_keys::Dr::Id::Trace),
            kernels::operand<tensor::coeffDR>([&](std::size_t index) {
              return coefficientsOf(index).state[index % Cfg::ConvergenceOrder];
            }),
            // a predictor that carries a second expansion in a basis of its own (NonLinearCK): what
            // a face reads at a point in time is both, and the kernel sums them
            kernels::operand<tensor::extraCoeffDR>([&](std::size_t index) {
              if constexpr (requires { coeffs[0].extra; }) {
                return coefficientsOf(index).extra[index % Cfg::ConvergenceOrder];
              } else {
                return real{0};
              }
            }));
        kernels::runBatched<Cfg>(krnl, stream, side);
      },
      [&](std::size_t side) { return table.contains(keyOf(side)); });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate DynamicRupture<Cfg>::metrics() const {
  if (isDeviceOn()) {
    return PerformanceEstimate::fromKernel<dynamicRupture::kernel::projectTracesToDR<Cfg>>(0) +
           PerformanceEstimate::fromKernel<dynamicRupture::kernel::projectTracesToDR<Cfg>>(1);
  } else {
    auto estimate = PerformanceEstimate::fromKernel<kernel::faceDerivativesAtTime<Cfg>>();
    // both sides cost the same
    estimate += PerformanceEstimate::fromKernel<
        dynamicRupture::kernel::evaluateAndRotateTraceAtInterpolationPoints<Cfg>>(0);

    // both sides, every point in time
    estimate *= 2 * dr::misc::TimeSteps<Cfg>;

    // legacy CPU memory estimate
    estimate.bytes = (sizeof(DRGodunovData<Cfg>::dataTinvT) / sizeof(real) +
                      tensor::QInterpolated<Cfg>::size() * 2 * dr::misc::TimeSteps<Cfg> +
                      kernels::SolverOf<Cfg>::FaceDerivativesSize * 2) *
                     sizeof(real);

    return estimate;
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class DynamicRupture<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
