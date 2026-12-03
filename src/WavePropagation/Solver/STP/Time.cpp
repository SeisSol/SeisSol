// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Time.h"

#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Kernels/MemoryOps.h"
#include "Core/Monitoring/Metric.h"
#include "Kernels/FaceTraces.h"
#include "Kernels/StarOperands.h"
#include "WavePropagation/Solver/STP/Setup.h"

#include <Eigen/Dense>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <stdint.h>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#endif

#ifndef NDEBUG
extern long long libxsmm_num_total_flops;
#endif

GENERATE_HAS_MEMBER(ET)
GENERATE_HAS_MEMBER(sourceMatrix)
GENERATE_HAS_MEMBER(volumeFused)

namespace seissol::kernels::solver::stp {

void Spacetime::setGlobalData(const CompoundGlobalData& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  faceDerivativesKrnlPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  deviceKrnlPrototype_.bindGlobals(*global.onDevice);
  deviceFaceDerivativesKrnlPrototype_.bindGlobals(*global.onDevice);
#endif
}

void Spacetime::executeSTP(
    double timeStepWidth, LTS::Ref& data, real* timeIntegrated, real* stp, real* volumeFused) {
  assert((reinterpret_cast<uintptr_t>(stp)) % Vectorsize == 0);
  std::fill(stp, stp + tensor::spaceTimePredictor::size(), 0);
  kernel::spaceTimePredictor krnl = krnlPrototype_;

  // the timestep scales the operator, and the kernel applies it: a cell that
  // carries coefficients rather than matrices has nothing to scale beforehand
  kernels::bindStarOperands(krnl, data.get<LTS::LocalIntegration>());
  kernels::bindSourceDeviationOperands(krnl, data.get<LTS::LocalIntegration>());

  for (std::size_t i = 0; i < generated::StiffSourceRowCount; ++i) {
    krnl.G(i) = data.get<LTS::LocalIntegration>().specific.G[i] * timeStepWidth;
  }

  krnl.Q = const_cast<real*>(data.get<LTS::Dofs>());
  krnl.I = timeIntegrated;
  krnl.timestep = timeStepWidth;
  krnl.spaceTimePredictor = stp;
  // where the predictor solves its time system exactly, it hands the corrector of the cell its
  // volume term, the field at the end of the step less the one at its start
  set_volumeFused(krnl, volumeFused);

  // The matrix Zinv depends on the timestep
  // If the timestep is not as expected e.g. when approaching a sync point
  // we have to recalculate it

  // beware of float comparison errors with the timestep

  const auto defaultTimestep =
      std::abs((data.get<LTS::LocalIntegration>().specific.typicalTimeStepWidth - timeStepWidth) /
               timeStepWidth) < 1e-7;

  // the members of the Zinv family are stored back to back
  const auto zinvOffset = [](std::size_t i) {
    return yateto::computeFamilySize<tensor::Zinv>(1, i);
  };

  if (!defaultTimestep) {
    auto sourceMatrix =
        init::ET::view::create(data.get<LTS::LocalIntegration>().specific.sourceMatrix);
    real zinvData[kernels::familySize<tensor::Zinv>()];
    model::ZInvInitializer<seissol::model::MaterialT,
                           0,
                           seissol::model::MaterialT::NumQuantities,
                           decltype(sourceMatrix)>(zinvData, sourceMatrix, timeStepWidth);
    for (std::size_t i = 0; i < seissol::model::MaterialT::NumQuantities; i++) {
      krnl.Zinv(i) = zinvData + zinvOffset(i);
    }
    // krnl.execute has to be run here: zinvData is only allocated locally
    krnl.execute();
  } else {
    const real* zinvData = data.get<LTS::LocalIntegration>().specific.Zinv;
    for (std::size_t i = 0; i < seissol::model::MaterialT::NumQuantities; i++) {
      krnl.Zinv(i) = zinvData + zinvOffset(i);
    }
    krnl.execute();
  }
}

void Spacetime::computeAder(const real* coeffs,
                            double timeStepWidth,
                            LTS::Ref& data,
                            LocalTmp& tmp,
                            real* timeIntegrated,
                            real* timeDerivatives,
                            bool updateDisplacement) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(data.get<LTS::Dofs>())) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeIntegrated)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeDerivatives)) % Vectorsize == 0 ||
         timeDerivatives == nullptr);

  alignas(Alignment) real temporaryBuffer[tensor::spaceTimePredictor::size()];
  real* stpBuffer = (timeDerivatives != nullptr) ? timeDerivatives : temporaryBuffer;
  executeSTP(timeStepWidth, data, timeIntegrated, stpBuffer, tmp.volumeFused);
}

void Spacetime::computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                       std::size_t face,
                                       std::size_t side,
                                       real* faceDerivatives) {
  kernel::faceDerivatives krnl = faceDerivativesKrnlPrototype_;
  krnl.spaceTimePredictor = timeDerivativesOrSTP;
  kernels::bindFaceDerivatives(krnl, faceDerivatives);
  krnl.execute(face, side);
}

void Spacetime::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalPointersToRealsTable& dataTable,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernels::internal::runFaceBatches(
      deviceFaceDerivativesKrnlPrototype_,
      *KernelNames::FaceTrace,
      *ComputationKind::WithDerivatives,
      inner_keys::Wp::Id::FaceBuffer,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        krnl.spaceTimePredictor = const_cast<const real**>(
            entry.get(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr());
        kernels::bindFaceDerivativesBatched(
            krnl, entry.get(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr());
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

PerformanceEstimate Spacetime::faceDerivativesMetrics() const {
  return PerformanceEstimate::fromKernel<kernel::faceDerivatives>(0, 0);
}

PerformanceEstimate Spacetime::metrics() const {
  auto estimate = PerformanceEstimate::fromKernel<kernel::spaceTimePredictor>();

  estimate.nonzeroFlop += 3 * init::star::size(0);
  estimate.hardwareFlop += 3 * init::star::size(0);

  // legacy memory estimate
  std::uint64_t reals = 0;

  // DOFs load, tDOFs load, tDOFs write
  reals += tensor::Q::size() + 2 * tensor::I::size();
  // star matrices, source matrix
  reals += yateto::computeFamilySize<tensor::star>();
  // Zinv
  reals += yateto::computeFamilySize<tensor::Zinv>();
  // G
  reals += 3;

  /// \todo incorporate derivatives

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

void Spacetime::computeBatchedAder(
    SEISSOL_GPU_PARAM const real* coeffs,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    SEISSOL_GPU_PARAM LocalTmp& tmp,
    SEISSOL_GPU_PARAM recording::ConditionalPointersToRealsTable& dataTable,
    SEISSOL_GPU_PARAM bool updateDisplacement,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;
  kernel::gpu_spaceTimePredictor krnl = deviceKrnlPrototype_;

  ConditionalKey timeVolumeKernelKey(KernelNames::Time || KernelNames::Volume);
  if (dataTable.find(timeVolumeKernelKey) != dataTable.end()) {
    auto& entry = dataTable[timeVolumeKernelKey];

    const auto numElements = (entry.get(inner_keys::Wp::Id::Dofs))->getSize();
    krnl.numElements = numElements;

    krnl.I = (entry.get(inner_keys::Wp::Id::Idofs))->getDeviceDataPtr();
    // the field at the start of the step, to which the kernel adds the volume term of the corrector
    // once it has solved the time system; the device has no volume kernel
    krnl.Q = (entry.get(inner_keys::Wp::Id::Dofs))->getDeviceDataPtr();
    krnl.timestep = timeStepWidth;

    krnl.spaceTimePredictor = (entry.get(inner_keys::Wp::Id::Derivatives))->getDeviceDataPtr();

    // the operator in whichever shape the cells carry it
    kernels::bindStarOperandsBatched(
        krnl,
        const_cast<const real**>(
            (entry.get(inner_keys::Wp::Id::LocalIntegrationData))->getDeviceDataPtr()));
    kernels::bindSourceDeviationOperandsBatched(
        krnl,
        const_cast<const real**>(
            (entry.get(inner_keys::Wp::Id::LocalIntegrationData))->getDeviceDataPtr()));

    SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData, specific.G);
    for (std::size_t i = 0; i < generated::StiffSourceRowCount; ++i) {
      krnl.Gt(i) = const_cast<const real**>(
          (entry.get(inner_keys::Wp::Id::LocalIntegrationData))->getDeviceDataPtr());
      krnl.extraOffset_Gt(i) = SEISSOL_ARRAY_OFFSET(LocalIntegrationData, specific.G, i);
    }

    // checking the first cell should suffice; if we always work on the same cluster.
    // (which we currently always do)
    const auto defaultTimestep =
        std::abs(
            (layer.var<LTS::LocalIntegration>()[0].specific.typicalTimeStepWidth - timeStepWidth) /
            timeStepWidth) < 1e-7;

    if (defaultTimestep) {
      // Zinv is one flat family, so its members are not spaced by the size of a single entry
      SEISSOL_OFFSET_ASSERT(LocalIntegrationData, specific.Zinv);
      for (std::size_t i = 0; i < seissol::model::MaterialT::NumQuantities; ++i) {
        krnl.Zinv(i) = const_cast<const real**>(
            (entry.get(inner_keys::Wp::Id::LocalIntegrationData))->getDeviceDataPtr());
        krnl.extraOffset_Zinv(i) = SEISSOL_OFFSET(LocalIntegrationData, specific.Zinv) +
                                   yateto::computeFamilySize<tensor::Zinv>(1, i);
      }
    } else {
      auto* layerZinvData = layer.var<LTS::ZinvExtra>();
      const auto* layerLocalIntegration = layer.var<LTS::LocalIntegration>();
      runtime.enqueueLoop(numElements, [=](std::size_t i) {
        auto* zinvData = layerZinvData + yateto::computeFamilySize<tensor::Zinv>() * i;
        const auto& localIntegration = layerLocalIntegration[i];

        const auto sourceMatrix = init::ET::view::create(localIntegration.specific.sourceMatrix);
        model::ZInvInitializer<seissol::model::MaterialT,
                               0,
                               seissol::model::MaterialT::NumQuantities,
                               decltype(sourceMatrix)>(zinvData, sourceMatrix, timeStepWidth);
      });
      for (std::size_t i = 0; i < seissol::model::MaterialT::NumQuantities; ++i) {
        krnl.Zinv(i) = const_cast<const real**>(
            (entry.get(inner_keys::Wp::Id::ZinvExtra))->getDeviceDataPtr());
        krnl.extraOffset_Zinv(i) = yateto::computeFamilySize<tensor::Zinv>(1, i);
      }
    }

    krnl.streamPtr = runtime.stream();

    // TODO: integrate into the following kernel
    device.algorithms.setToValue(krnl.spaceTimePredictor,
                                 static_cast<real>(0.0),
                                 tensor::spaceTimePredictor::size(),
                                 krnl.numElements,
                                 krnl.streamPtr);

    krnl.execute();
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

void Time::evaluate(const real* coeffs, const real* timeDerivatives, real* timeEvaluated) {
  kernel::evaluateDOFSAtTimeSTP krnl;
  krnl.spaceTimePredictor = timeDerivatives;
  krnl.QAtTimeSTP = timeEvaluated;
  krnl.timeBasisFunctionsAtPoint = coeffs;
  krnl.execute();
}

void Time::evaluateTrace(const real* coeffs, const real* faceDerivatives, real* faceTrace) {
  kernel::faceDerivativesAtTime krnl;
  krnl.faceTraceNeighbor = faceTrace;
  kernels::bindFaceDerivatives(krnl, faceDerivatives);
  for (std::size_t i = 0; i < ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs[i];
  }
  krnl.execute();
}

void Time::evaluateTraceBatched(
    SEISSOL_GPU_PARAM const real* coeffs,
    SEISSOL_GPU_PARAM const real** faceDerivatives,
    SEISSOL_GPU_PARAM real** faceTraces,
    SEISSOL_GPU_PARAM std::size_t numElements,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime krnl;
  krnl.numElements = numElements;
  krnl.faceTraceNeighbor = faceTraces;
  kernels::bindFaceDerivativesBatched(krnl, faceDerivatives);
  for (std::size_t i = 0; i < ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs[i];
  }
  krnl.streamPtr = runtime.stream();
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

PerformanceEstimate Time::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::evaluateDOFSAtTimeSTP>();
}

void Time::setGlobalData(const CompoundGlobalData& global) {}

} // namespace seissol::kernels::solver::stp
