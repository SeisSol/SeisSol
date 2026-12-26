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
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/STP/Setup.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Dense>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Trace.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaceTraces.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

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

  // The inverses of the time systems depend on the timestep. The cell keeps those of its usual one;
  // for another one, e.g. when approaching a sync point, we have to recalculate them.
  const auto& localIntegration = data.template get<LTS::LocalIntegration>();
  const auto& specific = localIntegration.specific;
  const real* zinv = specific.Zinv;
  alignas(Alignment) real zinvOfTimestep[kernels::familySize<tensor::Zinv<Cfg>>()];
  // beware of float comparison errors with the timestep
  const auto defaultTimestep =
      std::abs((specific.typicalTimeStepWidth - timeStepWidth) / timeStepWidth) < 1e-7;
  if (!defaultTimestep) {
    const auto sourceMatrix = init::ET<Cfg>::view::create(specific.sourceMatrix);
    model::ZInvInitializer<Cfg,
                           seissol::model::MaterialOf<Cfg>,
                           0,
                           seissol::model::MaterialOf<Cfg>::NumQuantities,
                           decltype(sourceMatrix)>(zinvOfTimestep, sourceMatrix, timeStepWidth);
    zinv = zinvOfTimestep;
  }

  kernel::spaceTimePredictor<Cfg> krnl = krnlPrototype_;
  kernels::bindOperands<Cfg>(
      krnl,
      kernels::operand<tensor::Q>(data.template get<LTS::Dofs>()),
      kernels::operand<tensor::I>(timeIntegrated),
      kernels::operand<tensor::spaceTimePredictor>(stp),
      // where the predictor solves its time system exactly, it hands the corrector of the cell its
      // volume term, the field at the end of the step less the one at its start
      kernels::operand<tensor::volumeFused>(volumeFused),
      // the timestep scales the operator, and the kernel applies it: a cell that carries
      // coefficients rather than matrices has nothing to scale beforehand
      kernels::operand<tensor::timestep>(timeStepWidth),
      kernels::operand<tensor::G>([&](std::size_t row) { return specific.G[row] * timeStepWidth; }),
      kernels::operand<tensor::Zinv>(zinv),
      kernels::heldBy(localIntegration));
  krnl.execute();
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
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::spaceTimePredictor>(timeDerivativesOrSTP),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives));
  krnl.execute(face);
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  kernels::internal::runFaceBatches<Cfg>(
      deviceFaceDerivativesKrnlPrototype_,
      *KernelNames::FaceTrace,
      *ComputationKind::WithDerivatives,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        kernels::bindOperandsBatched<Cfg>(
            krnl,
            entry,
            kernels::operand<tensor::spaceTimePredictor>(inner_keys::Wp::Id::Derivatives),
            kernels::operand<tensor::faceDerivatives>(inner_keys::Wp::Id::FaceBuffer));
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

    // Runs a kernel of the predictor, which takes of all this what it asks for. The inverses of the
    // time systems lie one after the other, those of the usual timestep in the data of the cells.
    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.Zinv);
    const auto zinv =
        defaultTimestep
            ? kernels::placeIn<Cfg>(entry,
                                    inner_keys::Wp::Id::LocalIntegrationData,
                                    SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.Zinv))
            : kernels::placeIn<Cfg>(entry, inner_keys::Wp::Id::ZinvExtra);
    const auto run = [&](auto& krnl, const auto&... ownOperands) {
      kernels::bindOperandsBatched<Cfg>(
          krnl,
          entry,
          ownOperands...,
          kernels::operand<tensor::spaceTimePredictor>(inner_keys::Wp::Id::Derivatives),
          // the field at the start of the step, to which the last kernel adds the volume term of
          // the corrector once the time system is solved, except where the cells may be curved
          // (see CurvedSplit); the device has no volume kernel
          kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
          kernels::operand<tensor::I>(inner_keys::Wp::Id::Idofs),
          kernels::operand<tensor::Zinv>(zinv),
          kernels::operand<tensor::timestep>(timeStepWidth),
          kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData));
      kernels::runBatched<Cfg>(krnl, runtime);
    };

    auto predictor = devicePredictor_;
    if constexpr (requires { predictor.whole; }) {
      // TODO: integrate into the following kernel
      device::DeviceInstance::instance().algorithms().setToValue(
          entry.get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr(),
          static_cast<real>(0.0),
          tensor::spaceTimePredictor<Cfg>::size(),
          numElements,
          runtime.stream());

      run(predictor.whole);
    } else {
      using Chain = DevicePredictor<Cfg>;
      static_assert(Chain::LevelSize == tensor::predictorLevel<Cfg>::size());
      const auto atStart =
          init::wHat<Cfg>::view::create(const_cast<real*>(init::wHat<Cfg>::Values));

      run(predictor.start);
      for (std::size_t i = 0; i < Chain::Steps; ++i) {
        for (std::size_t level = 0; level < Chain::Levels; ++level) {
          run(predictor.levelOperator,
              kernels::operand<tensor::timeBasisAtStart>(atStart(level)),
              kernels::operand<tensor::predictorLevel>(kernels::placeIn<Cfg>(
                  entry, inner_keys::Wp::Id::Derivatives, level * Chain::LevelSize)));
        }
        run(predictor.system);
      }
      run(predictor.finish);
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
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::spaceTimePredictor>(timeDerivatives),
                             kernels::operand<tensor::QAtTimeSTP>(timeEvaluated),
                             kernels::operand<tensor::timeBasisFunctionsAtPoint>(coeffs.data()));
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                              const real* faceDerivatives,
                              real* faceTrace) {
  kernel::faceDerivativesAtTime<Cfg> krnl;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceNeighbor>(faceTrace),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives),
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTraceBatched(
    SEISSOL_GPU_PARAM const TimeCoefficients<Cfg>& coeffs,
    SEISSOL_GPU_PARAM const real** faceDerivatives,
    SEISSOL_GPU_PARAM real** faceTraces,
    SEISSOL_GPU_PARAM std::size_t numElements,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime<Cfg>::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime<Cfg> krnl;
  krnl.numElements = numElements;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceNeighbor>(faceTraces),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives),
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.streamPtr = runtime.stream();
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
