// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Time.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/STP/Setup.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Dense>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Trace.h"
#include "WavePropagation/Solver/CellData.h"

#include <type_traits>
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

GENERATE_HAS_MEMBER(ET)
GENERATE_HAS_MEMBER(sourceMatrix)
GENERATE_HAS_MEMBER(volumeFused)

namespace seissol::kernels::solver::stp {

template <typename Cfg>
void Spacetime<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  krnlPrototype_.bindGlobals(*global.onHost);
  faceDerivativesKrnlPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  devicePredictor_.bindGlobals(*global.onDevice);
  deviceFaceDerivativesKrnlPrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Spacetime<Cfg>::executeSTP(
    double timeStepWidth, LTS::Ref<Cfg>& data, real* timeIntegrated, real* stp, real* volumeFused) {
  assert((reinterpret_cast<uintptr_t>(stp)) % Vectorsize == 0);
  std::fill(stp, stp + tensor::spaceTimePredictor<Cfg>::size(), 0);
  kernel::spaceTimePredictor<Cfg> krnl = krnlPrototype_;

  // the timestep scales the operator, and the kernel applies it: a cell that carries coefficients
  // rather than matrices has nothing to scale beforehand
  kernels::bindStarOperands<Cfg>(krnl, data.template get<LTS::LocalIntegration>());
  kernels::bindSourceDeviationOperands(krnl, data.template get<LTS::LocalIntegration>());

  for (std::size_t i = 0; i < model::MaterialOf<Cfg>::StiffSourceRows.size(); ++i) {
    krnl.G(i) = data.template get<LTS::LocalIntegration>().specific.G[i] * timeStepWidth;
  }

  krnl.Q = const_cast<real*>(data.template get<LTS::Dofs>());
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
      std::abs((data.template get<LTS::LocalIntegration>().specific.typicalTimeStepWidth -
                timeStepWidth) /
               timeStepWidth) < 1e-7;

  // the members of the Zinv family are stored back to back
  const auto zinvOffset = [](std::size_t i) {
    return yateto::computeFamilySize<tensor::Zinv<Cfg>>(1, i);
  };

  if (!defaultTimestep) {
    const auto sourceMatrix = init::ET<Cfg>::view::create(
        data.template get<LTS::LocalIntegration>().specific.sourceMatrix);
    alignas(Alignment) real zinvData[kernels::familySize<tensor::Zinv<Cfg>>()];
    model::ZInvInitializer<Cfg,
                           seissol::model::MaterialOf<Cfg>,
                           0,
                           seissol::model::MaterialOf<Cfg>::NumQuantities,
                           decltype(sourceMatrix)>(zinvData, sourceMatrix, timeStepWidth);
    for (std::size_t i = 0; i < seissol::model::MaterialOf<Cfg>::NumQuantities; i++) {
      krnl.Zinv(i) = zinvData + zinvOffset(i);
    }
    // krnl.execute has to be run here: zinvData is only allocated locally
    krnl.execute();
  } else {
    const real* zinvData = data.template get<LTS::LocalIntegration>().specific.Zinv;
    for (std::size_t i = 0; i < seissol::model::MaterialOf<Cfg>::NumQuantities; i++) {
      krnl.Zinv(i) = zinvData + zinvOffset(i);
    }
    krnl.execute();
  }
}

template <typename Cfg>
void Spacetime<Cfg>::computeAder(const StepCoefficients<Cfg>& /*coeffs*/,
                                 double timeStepWidth,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 real* timeIntegrated,
                                 real* timeDerivatives,
                                 bool /*updateDisplacement*/) {
  /*
   * assert alignments.
   */
  assert((reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>())) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeIntegrated)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeDerivatives)) % Vectorsize == 0 ||
         timeDerivatives == nullptr);

  alignas(Alignment) real temporaryBuffer[tensor::spaceTimePredictor<Cfg>::size()];
  real* stpBuffer = (timeDerivatives != nullptr) ? timeDerivatives : temporaryBuffer;
  executeSTP(timeStepWidth, data, timeIntegrated, stpBuffer, tmp.volumeFused);
}

template <typename Cfg>
void Spacetime<Cfg>::computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                            std::size_t face,
                                            real* faceDerivatives) {
  kernel::faceDerivatives<Cfg> krnl = faceDerivativesKrnlPrototype_;
  krnl.spaceTimePredictor = timeDerivativesOrSTP;
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
  krnl.execute(face);
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM std::size_t face,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernels::internal::runFaceBatch<Cfg>(
      deviceFaceDerivativesKrnlPrototype_,
      kernels::faceDerivativesKey(face),
      face,
      inner_keys::Wp::Id::FaceBuffer,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry) {
        krnl.spaceTimePredictor = const_cast<const real**>(
            entry.template get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr());
        kernels::bindFaceDerivativesBatched<Cfg>(
            krnl, entry.template get<real*>(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr());
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate Spacetime<Cfg>::faceDerivativesMetrics() const {
  // every face costs the same
  return PerformanceEstimate::fromKernel<kernel::faceDerivatives<Cfg>>(0);
}

template <typename Cfg>
PerformanceEstimate Spacetime<Cfg>::metrics() const {
  auto estimate = PerformanceEstimate::fromKernel<kernel::spaceTimePredictor<Cfg>>();
#ifdef ACL_DEVICE
  estimate = estimate.runAs(DevicePredictor<Cfg>::metrics());
#endif

  estimate.nonzeroFlop += 3 * init::star<Cfg>::size(0);
  estimate.hardwareFlop += 3 * init::star<Cfg>::size(0);

  // legacy memory estimate
  std::uint64_t reals = 0;

  // DOFs load, tDOFs load, tDOFs write
  reals += tensor::Q<Cfg>::size() + 2 * tensor::I<Cfg>::size();
  // star matrices, source matrix
  reals += yateto::computeFamilySize<tensor::star<Cfg>>();
  // Zinv
  reals += yateto::computeFamilySize<tensor::Zinv<Cfg>>();
  // G
  reals += 3;

  /// \todo incorporate derivatives

  estimate.bytes = reals * sizeof(real);

  return estimate;
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedAder(
    const StepCoefficients<Cfg>& /*coeffs*/,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    LocalTmp<Cfg>& /*tmp*/,
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    bool /*updateDisplacement*/,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;

  const ConditionalKey timeVolumeKernelKey(KernelNames::Time || KernelNames::Volume);
  if (dataTable.contains(timeVolumeKernelKey)) {
    auto& entry = dataTable[timeVolumeKernelKey];

    const auto numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    const auto data = [&](auto id) { return entry.template get<real*>(id)->getBatchData(); };
    const auto predictors = data(inner_keys::Wp::Id::Derivatives);
    const auto localIntegration = data(inner_keys::Wp::Id::LocalIntegrationData);

    // checking the first cell should suffice; if we always work on the same cluster.
    // (which we currently always do)
    const auto defaultTimestep =
        std::abs((layer.var<LTS::LocalIntegration>(Cfg())[0].specific.typicalTimeStepWidth -
                  timeStepWidth) /
                 timeStepWidth) < 1e-7;

    if (!defaultTimestep) {
      auto* layerZinvData = layer.var<LTS::ZinvExtra>(Cfg());
      const auto* layerLocalIntegration = layer.var<LTS::LocalIntegration>(Cfg());
      static const auto TraceName = monitoring::Trace::name("space-time predictor");
      const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
      runtime.enqueueLoop(numElements, [=](std::size_t i) {
        auto* zinvData = layerZinvData + yateto::computeFamilySize<tensor::Zinv<Cfg>>() * i;
        const auto& localIntegration = layerLocalIntegration[i];

        const auto sourceMatrix =
            init::ET<Cfg>::view::create(localIntegration.specific.sourceMatrix);
        model::ZInvInitializer<Cfg,
                               seissol::model::MaterialOf<Cfg>,
                               0,
                               seissol::model::MaterialOf<Cfg>::NumQuantities,
                               decltype(sourceMatrix)>(zinvData, sourceMatrix, timeStepWidth);
      });
    }

    // what a kernel of the predictor reads and writes, by its part in it
    const auto bindPredictor = [&](auto& krnl) {
      krnl.timestep = timeStepWidth;
      SEISSOL_BIND_BATCH(krnl, spaceTimePredictor, predictors, 0);
    };
    const auto bindField = [&](auto& krnl) {
      SEISSOL_BIND_BATCH(krnl, Q, data(inner_keys::Wp::Id::Dofs), 0);
    };
    // the time system
    const auto bindSystem = [&](auto& krnl) {
      SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.G);
      for (std::size_t i = 0; i < model::MaterialOf<Cfg>::StiffSourceRows.size(); ++i) {
        SEISSOL_BIND_BATCH(krnl,
                           Gt,
                           localIntegration,
                           SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, specific.G, i),
                           i);
      }
      SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.Zinv);
      const auto zinv = defaultTimestep ? localIntegration : data(inner_keys::Wp::Id::ZinvExtra);
      const std::size_t zinvOffset =
          defaultTimestep ? SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.Zinv) : 0;
      for (std::size_t i = 0; i < seissol::model::MaterialOf<Cfg>::NumQuantities; ++i) {
        // Zinv is one flat family, so its members are not spaced by the size of a single entry
        SEISSOL_BIND_BATCH(
            krnl, Zinv, zinv, zinvOffset + yateto::computeFamilySize<tensor::Zinv<Cfg>>(1, i), i);
      }
    };
    // the operator, in whichever shape the cells carry it
    const auto bindOperator = [&](auto& krnl) {
      kernels::bindStarOperandsBatched<Cfg>(krnl, localIntegration);
      kernels::bindSourceDeviationOperandsBatched<Cfg>(krnl, localIntegration);
    };
    const auto bindIntegral = [&](auto& krnl) {
      SEISSOL_BIND_BATCH(krnl, I, data(inner_keys::Wp::Id::Idofs), 0);
    };

    const auto execute = [&](auto& krnl) {
      static_assert(std::decay_t<decltype(krnl)>::TmpMaxMemRequiredInBytes == 0);
      krnl.numElements = numElements;
      // (a kernel forgets its stream once it has run)
      krnl.streamPtr = runtime.stream();
      krnl.execute();
    };

    auto predictor = devicePredictor_;
    if constexpr (requires { predictor.whole; }) {
      // TODO: integrate into the following kernel
      device::DeviceInstance::instance().algorithms().setToValue(
          predictors.table,
          static_cast<real>(0.0),
          tensor::spaceTimePredictor<Cfg>::size(),
          numElements,
          runtime.stream());

      // it adds the volume term of the corrector to the field at the start of the step once it has
      // solved the time system; the device has no volume kernel
      bindPredictor(predictor.whole);
      bindField(predictor.whole);
      bindSystem(predictor.whole);
      bindOperator(predictor.whole);
      bindIntegral(predictor.whole);
      if constexpr (requires { predictor.whole.ET; }) {
        // in single precision, that volume term is the one of the time integral
        SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.sourceMatrix);
        SEISSOL_BIND_BATCH(predictor.whole,
                           ET,
                           localIntegration,
                           SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.sourceMatrix));
      }
      execute(predictor.whole);
    } else {
      using Chain = DevicePredictor<Cfg>;
      bindPredictor(predictor.start);
      bindField(predictor.start);
      bindSystem(predictor.start);
      execute(predictor.start);

      predictor.levelOperator.timestep = timeStepWidth;
      bindField(predictor.levelOperator);
      bindOperator(predictor.levelOperator);
      bindPredictor(predictor.system);
      bindSystem(predictor.system);
      const auto atStart =
          init::wHat<Cfg>::view::create(const_cast<real*>(init::wHat<Cfg>::Values));
      static_assert(Chain::LevelSize == tensor::predictorLevel<Cfg>::size());
      for (std::size_t i = 0; i < Chain::Steps; ++i) {
        for (std::size_t level = 0; level < Chain::Levels; ++level) {
          predictor.levelOperator.timeBasisAtStart = atStart(level);
          SEISSOL_BIND_BATCH(
              predictor.levelOperator, predictorLevel, predictors, level * Chain::LevelSize);
          execute(predictor.levelOperator);
        }
        execute(predictor.system);
      }

      bindPredictor(predictor.finish);
      bindIntegral(predictor.finish);
      if constexpr (!Curvilinear<Cfg>) {
        // the volume term of the corrector, as above; that of a cell that may be curved goes
        // through its weight (see CurvedSplit)
        bindField(predictor.finish);
        kernels::bindStarOperandsBatched<Cfg>(predictor.finish, localIntegration);
        kernels::bindSourceOperandsBatched<Cfg>(predictor.finish, localIntegration);
      }
      execute(predictor.finish);
    }
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void Time<Cfg>::evaluate(const TimeCoefficients<Cfg>& coeffs,
                         const real* timeDerivatives,
                         real* timeEvaluated) {
  kernel::evaluateDOFSAtTimeSTP<Cfg> krnl;
  krnl.spaceTimePredictor = timeDerivatives;
  krnl.QAtTimeSTP = timeEvaluated;
  krnl.timeBasisFunctionsAtPoint = coeffs.data();
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                              const real* faceDerivatives,
                              real* faceTrace) {
  kernel::faceDerivativesAtTime<Cfg> krnl;
  krnl.faceTraceNeighbor = faceTrace;
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
  }
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTraceBatched(SEISSOL_GPU_PARAM const TimeCoefficients<Cfg>& coeffs,
                                     SEISSOL_GPU_PARAM const real** faceDerivatives,
                                     SEISSOL_GPU_PARAM real** faceTraces,
                                     SEISSOL_GPU_PARAM std::size_t numElements,
                                     SEISSOL_GPU_PARAM void* stream) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime<Cfg>::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime<Cfg> krnl;
  krnl.numElements = numElements;
  krnl.faceTraceNeighbor = faceTraces;
  kernels::bindFaceDerivativesBatched<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
  }
  krnl.streamPtr = stream;
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate Time<Cfg>::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::evaluateDOFSAtTimeSTP<Cfg>>();
}

template <typename Cfg>
void Time<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class Spacetime<Cfg>;                                                                   \
  template class Time<Cfg>;
SEISSOL_FOR_EACH_CONFIG_STP(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::stp
