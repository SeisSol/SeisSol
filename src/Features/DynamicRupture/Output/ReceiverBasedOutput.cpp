// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReceiverBasedOutput.h"

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/Runtime/HostActor.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/Parallel/Trace.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Output/FaultOutputParameters.h"
#include "Features/DynamicRupture/Output/ImposedSlipRates.h"
#include "Features/DynamicRupture/Output/LinearSlipWeakening.h"
#include "Features/DynamicRupture/Output/LinearSlipWeakeningBimaterial.h"
#include "Features/DynamicRupture/Output/NoFault.h"
#include "Features/DynamicRupture/Output/RateAndState.h"
#include "Features/DynamicRupture/Output/RateAndStateThermalPressurization.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Solver/Setup.h"           // IWYU pragma: keep
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <utility>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Parallel/DeviceAux/HostCopyAux.h"
#endif

using namespace seissol::dr::misc::quantity_indices;

namespace seissol::dr::output {
void ReceiverOutput::setLtsData(LTS::Storage& userWpStorage,
                                LTS::Backmap& userWpBackmap,
                                DynamicRupture::Storage& userDrStorage) {
  wpStorage_ = &userWpStorage;
  wpBackmap_ = &userWpBackmap;
  drStorage_ = &userDrStorage;
}

std::vector<std::size_t> ReceiverOutput::getOutputVariables() const {
  return {drStorage_->info<DynamicRupture::StressSourceInFaultCS>().index,
          drStorage_->info<DynamicRupture::Mu>().index,
          drStorage_->info<DynamicRupture::RuptureTime>().index,
          drStorage_->info<DynamicRupture::AccumulatedSlipMagnitude>().index,
          drStorage_->info<DynamicRupture::PeakSlipRate>().index,
          drStorage_->info<DynamicRupture::DynStressTime>().index,
          drStorage_->info<DynamicRupture::Slip1>().index,
          drStorage_->info<DynamicRupture::Slip2>().index};
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::getFaceDerivatives(const Real<Cfg>*(&faceDerivatives),
                                                     std::size_t meshId,
                                                     std::size_t copy,
                                                     std::size_t side) {
  const auto position = wpBackmap_->get(meshId, copy);
  auto& layer = wpStorage_->layer(position.color);
  // the traces of the time derivatives the cell writes on the fault face
  assert(layer.var<LTS::CellInformation>()[position.cell].ltsSetup.faceBuffer(side) ==
         BufferType::Derivatives);
  // the cells next to a fault face compute in the configuration of the face
  assert(layer.getIdentifier().config == configIdOf<Cfg>());

  faceDerivatives = layer.var<LTS::FaceBuffers>(Cfg())[position.cell][side];
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::getNeighborFaceDerivatives(const Real<Cfg>*(&faceDerivatives),
                                                             std::size_t meshId,
                                                             std::size_t copy,
                                                             std::size_t side) {
  const auto position = wpBackmap_->get(meshId, copy);
  auto& layer = wpStorage_->layer(position.color);

  faceDerivatives =
      static_cast<const Real<Cfg>*>(layer.var<LTS::FaceNeighbors>()[position.cell][side]);
  assert(faceDerivatives != nullptr);
}

void ReceiverOutput::gatherFaultOutput(const std::shared_ptr<ReceiverOutputData>& outputData,
                                       parallel::runtime::StreamRuntime& runtime) {
  if constexpr (isDeviceOn()) {
    outputData->deviceDataCollector->gatherToHost(runtime.stream());
    gatherFaultState(outputData, runtime);
  }
}

parallel::runtime::HostActor::Staging
    ReceiverOutput::gatherForHost(const std::shared_ptr<ReceiverOutputData>& outputData,
                                  parallel::runtime::StreamRuntime& runtime,
                                  bool withDerivatives,
                                  [[maybe_unused]] const double* deviceClock) {
  const auto staging = outputData->hostQueue->take(runtime);
  auto* bytes = static_cast<std::uint8_t*>(staging.device);
#ifdef ACL_DEVICE
  if (deviceClock != nullptr) {
    // by a kernel, as the copy engines may be busy with a large copy of another stream
    kernels::device::aux::hostcopy::copyToHost(
        bytes, deviceClock, sizeof(double), runtime.stream());
  }
#endif
  if (withDerivatives) {
    outputData->deviceDataCollector->gatherTo(bytes + outputData->dataOffset, runtime.stream());
  }
  if (outputData->deviceVariables != nullptr) {
    outputData->deviceVariables->gatherTo(bytes + outputData->variablesOffset, runtime.stream());
  }
  return staging;
}

void ReceiverOutput::gatherFaultState(const std::shared_ptr<ReceiverOutputData>& outputData,
                                      parallel::runtime::StreamRuntime& runtime) {
  if constexpr (isDeviceOn()) {
    if (outputData->deviceVariables != nullptr) {
      outputData->deviceVariables->gatherToHost(runtime.stream());
    }
  }
}

void ReceiverOutput::keepStepStart(const std::shared_ptr<ReceiverOutputData>& outputData) const {
  const auto& faces = outputData->topology.faces;
  for (const auto variable : getOutputVariables()) {
    auto& kept = outputData->stepStart[variable];
    const auto gathered = outputData->deviceVariableSets.find(variable);
    for (std::size_t faceId = 0; faceId < faces.size(); ++faceId) {
      const auto& position = faces[faceId].position;
      auto& layer = drStorage_->layer(position.color);
      const auto bytes = drStorage_->info(variable).bytesLayer(layer.getIdentifier());
      if (kept.faceBytes == 0) {
        kept.faceBytes = bytes;
        kept.data.resize(bytes * faces.size());
      }
      // the faces of an output share the layout of their variables
      assert(bytes == kept.faceBytes);
      const auto* source = gathered != outputData->deviceVariableSets.end()
                               ? static_cast<const std::uint8_t*>(
                                     outputData->gatheredVariable(gathered->second, faceId))
                               : static_cast<const std::uint8_t*>(layer.varUntyped(variable)) +
                                     bytes * position.cell;
      std::memcpy(kept.data.data() + kept.faceBytes * faceId, source, bytes);
    }
  }
}

template <typename Derived>
void ReceiverOutputImpl<Derived>::calcFaultOutput(
    seissol::initializer::parameters::OutputType outputType,
    seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
    const std::shared_ptr<ReceiverOutputData>& outputData,
    parallel::runtime::StreamRuntime& runtime,
    double time,
    double dt,
    double indt) {

  const size_t level = (outputType == seissol::initializer::parameters::OutputType::AtPickpoint)
                           ? outputData->currentCacheLevel
                           : 0;

  auto& callRuntime =
      outputData->extraRuntime.has_value() ? outputData->extraRuntime.value() : runtime;

  if (isDeviceOn() && outputData->hostQueue != nullptr) {
    // the host actor takes the samples from a buffer of their own, once the device is done
    const auto staging = gatherForHost(outputData, runtime);
    std::vector<std::function<void(std::size_t)>> handlers;
    forEachConfig([&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (model::MaterialOf<Cfg>::SupportsDR) {
        handlers.push_back(this->template faultOutputHandler<Cfg>(
            outputType, slipRateOutputType, outputData, level, time, dt, indt));
      }
    });
    outputData->hostQueue->post(runtime, staging, [outputData, handlers](const void* data) {
      outputData->gathered = data;
      static const auto TraceName = monitoring::Trace::name("fault receivers");
      const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
      for (const auto& handler : handlers) {
        parallel::runtime::HostRuntime::forEach(outputData->topology.faceCount(), handler);
      }
      outputData->gathered = nullptr;
    });
    if (outputType == seissol::initializer::parameters::OutputType::AtPickpoint) {
      outputData->cachedTime[outputData->currentCacheLevel] = time;
      outputData->currentCacheLevel += 1;
    }
    return;
  }

  if constexpr (isDeviceOn()) {
    if (outputData->extraRuntime.has_value()) {
      runtime.eventSync(outputData->extraRuntime->eventRecord());
    }
    gatherFaultOutput(outputData, runtime);
    if (outputData->extraRuntime.has_value()) {
      outputData->extraRuntime->eventSync(runtime.eventRecord());
    }
  }

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    // the setup rejects a fault in a material without dynamic rupture, whose quantities hold
    // none of the stresses the output reads
    if constexpr (model::MaterialOf<Cfg>::SupportsDR) {
      static const auto TraceName = monitoring::Trace::name("fault receivers");
      const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
      callRuntime.enqueueLoop(
          outputData->topology.faceCount(),
          this->template faultOutputHandler<Cfg>(
              outputType, slipRateOutputType, outputData, level, time, dt, indt));
    }
  });

  if (outputType == seissol::initializer::parameters::OutputType::AtPickpoint) {
    outputData->cachedTime[outputData->currentCacheLevel] = time;
    outputData->currentCacheLevel += 1;
  }
}

template <typename Derived>
void ReceiverOutputImpl<Derived>::evaluateFaultOutput(
    seissol::initializer::parameters::OutputType outputType,
    seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
    const std::shared_ptr<ReceiverOutputData>& outputData,
    double time,
    double dt,
    double indt) {
  const size_t level = (outputType == seissol::initializer::parameters::OutputType::AtPickpoint)
                           ? outputData->currentCacheLevel
                           : 0;
  const auto faces = outputData->topology.faceCount();

  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (model::MaterialOf<Cfg>::SupportsDR) {
      const auto handler = this->template faultOutputHandler<Cfg>(
          outputType, slipRateOutputType, outputData, level, time, dt, indt);
      static const auto TraceName = monitoring::Trace::name("fault receivers");
      const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
      parallel::runtime::HostRuntime::forEach(faces, handler);
    }
  });

  if (outputType == seissol::initializer::parameters::OutputType::AtPickpoint) {
    outputData->cachedTime[outputData->currentCacheLevel] = time;
    outputData->currentCacheLevel += 1;
  }
}

template <typename Derived>
template <typename Cfg>
std::function<void(std::size_t)> ReceiverOutputImpl<Derived>::faultOutputHandler(
    seissol::initializer::parameters::OutputType outputType,
    seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
    const std::shared_ptr<ReceiverOutputData>& outputData,
    std::size_t level,
    double time,
    double dt,
    double indt) {
  using real = Real<Cfg>;

  const auto& faultInfos = meshReader_->getFault();

  // the friction solve advances in the sub intervals of the time quadrature; the stored friction
  // state belongs to the last of them
  const auto frictionTime = seissol::dr::friction_law::FrictionSolver::computeDeltaT<Cfg>(
      seissol::quadrature::shiftedGaussLegendre(Cfg::ConvergenceOrder, 0, dt).first);

  const auto timeCoeffs = kernels::timeBasis<Cfg>().point(indt, dt);
  const double positionInStep = dt > 0 ? std::clamp(indt / dt, 0.0, 1.0) : 1.0;

  return [this,
          outputData,
          &faultInfos,
          outputType,
          slipRateOutputType,
          level,
          timeCoeffs,
          time,
          positionInStep,
          frictionTime](std::size_t faceId) {
    constexpr auto Variant = configIdOf<Cfg>();

    const auto& topology = outputData->topology;
    const auto& outFace = topology.faces[faceId];
    auto& faceLayer = drStorage_->layer(outFace.position.color);
    if (faceLayer.getIdentifier().config != Variant) {
      // the face is output by the pass of its own configuration
      return;
    }

    alignas(Alignment) real dofsPlus[tensor::Q<Cfg>::size()]{};
    alignas(Alignment) real dofsMinus[tensor::Q<Cfg>::size()]{};
    // the traces of both sides on the face at the time of the output
    alignas(Alignment) real tracePlus[tensor::faceTraceNeighbor<Cfg>::size()]{};
    alignas(Alignment) real traceMinus[tensor::faceTraceNeighbor<Cfg>::size()]{};

    alignas(Alignment) real faceAlignedValuesPlus[tensor::QAtPoint<Cfg>::size()]{};
    alignas(Alignment) real faceAlignedValuesMinus[tensor::QAtPoint<Cfg>::size()]{};

    const auto faceIndex = outFace.faultFaceIndex;

    LocalInfo<Cfg> local{};

    local.layer = &faceLayer;
    local.ltsId = outFace.position.cell;
    local.faceId = faceId;
    local.state = outputData.get();
    local.time = time;
    local.positionInStep = positionInStep;
    local.deltaT = frictionTime.deltaT.back();
    local.printWarning = &this->printRSFWarning_;

    local.waveSpeedsPlus =
        &local.layer->template var<DynamicRupture::WaveSpeedsPlus>(Cfg())[local.ltsId];
    local.waveSpeedsMinus =
        &local.layer->template var<DynamicRupture::WaveSpeedsMinus>(Cfg())[local.ltsId];
    const auto& faultInfo = faultInfos[faceIndex];

    const bool elementwise = outputType == initializer::parameters::OutputType::Elementwise;
    if (elementwise) {
      std::memcpy(dofsPlus,
                  local.layer->template var<DynamicRupture::TimeDofsPlus>(Cfg())[local.ltsId],
                  sizeof(dofsPlus));
      std::memcpy(dofsMinus,
                  local.layer->template var<DynamicRupture::TimeDofsMinus>(Cfg())[local.ltsId],
                  sizeof(dofsMinus));
    } else {
      // only interpolate for the on-fault receivers, from the traces of the time derivatives both
      // sides write on the face
      const real* stePlus = nullptr;
      const real* steMinus = nullptr;

      if constexpr (isDeviceOn()) {
        stePlus = static_cast<const real*>(outputData->gatheredData(outFace.deviceDataPlus));
        steMinus = static_cast<const real*>(outputData->gatheredData(outFace.deviceDataMinus));
      } else {
        getFaceDerivatives<Cfg>(stePlus, faultInfo.element.value(), outFace.copy, faultInfo.side);
        if (faultInfo.neighborElement.hasValue()) {
          getFaceDerivatives<Cfg>(
              steMinus, faultInfo.neighborElement.value(), outFace.copy, faultInfo.neighborSide);
        } else {
          getNeighborFaceDerivatives<Cfg>(
              steMinus, faultInfo.element.value(), outFace.copy, faultInfo.side);
        }
      }

      kernels::Time<Cfg> timeKernel;
      timeKernel.evaluateTrace(timeCoeffs, stePlus, tracePlus);
      timeKernel.evaluateTrace(timeCoeffs, steMinus, traceMinus);
    }

    const auto sourceCount = stressSourceCount(*drParameters_);
    const auto* stressSources =
        local.layer->template var<DynamicRupture::StressSourceInFaultCS>(Cfg());
    const auto* stressSourceOnset =
        local.layer->template var<DynamicRupture::StressSourceOnset>(Cfg());
    const auto* stressSourceRiseTime =
        local.layer->template var<DynamicRupture::StressSourceRiseTime>(Cfg());

    runtime::dynamicRupture::kernel::evaluateFaceAlignedDOFSAtPoint kernel;
    // each trace is in its side's own parametrisation of the face, which the face basis of that
    // side reads
    dynamicRupture::kernel::evaluateFaceAlignedTraceAtPoint<Cfg> traceKernel;
    runtime::dynamicRupture::kernel::rotateInitStress alignAlongDipAndStrikeKernel;

    for (const auto pointId : topology.pointsOf(faceId)) {
      const auto& outPoint = topology.points[pointId];
      const auto& basisFunctions = std::get<PlusMinusBasisFunctions<Cfg>>(outPoint.basisFunctions);

      // the rotations and the interpolation frame are the ones of the face, unless the face may be
      // curved and the point has its own
      const auto& frame = topology.frameOf(pointId);
      const auto& transform = std::get<FaceTransform<Cfg>>(frame.transform);
      const auto& normal = frame.faultDirections.faceNormal;
      const auto& tangent1 = frame.faultDirections.tangent1;
      const auto& tangent2 = frame.faultDirections.tangent2;
      const auto& strike = frame.faultDirections.strike;
      const auto& dip = frame.faultDirections.dip;
      const auto& jacobiT2d = transform.jacobianT2d;

      kernel.Tinv = runtime::init::Tinv::view(Variant, transform.glbToFaceAlignedData.data());
      traceKernel.Tinv = transform.glbToFaceAlignedData.data();
      alignAlongDipAndStrikeKernel.stressRotationMatrix = runtime::init::stressRotationMatrix::view(
          Variant, transform.stressGlbToDipStrikeAligned.data());
      alignAlongDipAndStrikeKernel.reducedFaceAlignedMatrix =
          runtime::init::reducedFaceAlignedMatrix::view(Variant,
                                                        transform.stressFaceAlignedToGlb.data());

      if (elementwise) {
        kernel.Q = runtime::init::Q::view(Variant, dofsPlus);
        kernel.basisFunctionsAtPoint =
            runtime::init::basisFunctionsAtPoint::view(Variant, basisFunctions.plusSide.data());
        kernel.QAtPoint = runtime::init::QAtPoint::view(Variant, faceAlignedValuesPlus);
        kernel.execute(Variant);

        kernel.Q = runtime::init::Q::view(Variant, dofsMinus);
        kernel.basisFunctionsAtPoint =
            runtime::init::basisFunctionsAtPoint::view(Variant, basisFunctions.minusSide.data());
        kernel.QAtPoint = runtime::init::QAtPoint::view(Variant, faceAlignedValuesMinus);
        kernel.execute(Variant);
      } else {
        traceKernel.faceBasisAtPoint = basisFunctions.faceBasisPlus.data();
        traceKernel.faceTraceNeighbor = tracePlus;
        traceKernel.QAtPoint = faceAlignedValuesPlus;
        traceKernel.execute();

        traceKernel.faceBasisAtPoint = basisFunctions.faceBasisMinus.data();
        traceKernel.faceTraceNeighbor = traceMinus;
        traceKernel.QAtPoint = faceAlignedValuesMinus;
        traceKernel.execute();
      }

      local.nearestGpIndex = static_cast<int>(outPoint.nearestGpIndex);
      local.nearestInternalGpIndex = static_cast<int>(outPoint.nearestInternalGpIndex);

      for (const auto i : topology.receiversOf(pointId)) {
        local.index = i;
        // the simulation among the fused ones of the copy of the face
        local.fusedIndex = outputData->receivers[i].simIndex % Cfg::NumSimulations;

        assert(outputData->receivers[i].isInside == true &&
               "a receiver is not within any tetrahedron adjacent to a fault");

        local.gpIndex = outputData->receivers[i].gpIndex;
        local.internalGpIndexFused = outputData->receivers[i].internalGpIndexFused;

        local.frictionCoefficient = stateAt<DynamicRupture::Mu>(local, local.gpIndex);
        local.stateVariable = derived().computeStateVariable(local);

        // the whole tensor, since the total traction output rotates it; read off the quadrature
        // point, and turned out of the frame there where the point has a frame of its own
        auto initialStress = stressAtTime<Cfg>(&stressSources[local.ltsId * sourceCount],
                                               &stressSourceRiseTime[local.ltsId * sourceCount],
                                               &stressSourceOnset[local.ltsId * sourceCount],
                                               sourceCount,
                                               static_cast<std::uint32_t>(local.gpIndex),
                                               static_cast<real>(local.time));
        if (outPoint.quadraturePointFrame.has_value()) {
          initialStress = outPoint.quadraturePointFrame->turn(initialStress);
        }

        local.iniTraction1 = initialStress[QuantityIndices::XY];
        local.iniTraction2 = initialStress[QuantityIndices::XZ];
        local.iniNormalTraction = initialStress[QuantityIndices::XX];
        local.fluidPressure = derived().computeFluidPressure(local);

        for (size_t j = 0; j < tensor::QAtPoint<Cfg>::Shape[seissol::multisim::BasisDim<Cfg>];
             ++j) {
          local.faceAlignedValuesPlus[j] =
              faceAlignedValuesPlus[j * Cfg::NumSimulations + local.fusedIndex];
          local.faceAlignedValuesMinus[j] =
              faceAlignedValuesMinus[j * Cfg::NumSimulations + local.fusedIndex];
        }

        derived().handleNonConvergence(local);

        this->computeLocalStresses(local);
        const real strength = derived().computeLocalStrength(local);
        const real strengthSlope = derived().computeLocalStrengthSlope(local);
        derived().updateLocalTractions(local, strength, strengthSlope);

        std::array<real, 6> updatedStress{};
        updatedStress[QuantityIndices::XX] = local.transientNormalTraction;
        updatedStress[QuantityIndices::YY] = local.faceAlignedStress22;
        updatedStress[QuantityIndices::ZZ] = local.faceAlignedStress33;
        updatedStress[QuantityIndices::XY] = local.updatedTraction1;
        updatedStress[QuantityIndices::YZ] = local.faceAlignedStress23;
        updatedStress[QuantityIndices::XZ] = local.updatedTraction2;

        alignAlongDipAndStrikeKernel.initialStress =
            runtime::init::initialStress::view(Variant, updatedStress.data());
        std::array<real, 6> rotatedUpdatedStress{};
        alignAlongDipAndStrikeKernel.rotatedStress =
            runtime::init::rotatedStress::view(Variant, rotatedUpdatedStress.data());
        alignAlongDipAndStrikeKernel.execute(Variant);

        std::array<real, 6> stress{};
        stress[QuantityIndices::XX] = local.transientNormalTraction;
        stress[QuantityIndices::YY] = local.faceAlignedStress22;
        stress[QuantityIndices::ZZ] = local.faceAlignedStress33;
        stress[QuantityIndices::XY] = local.faceAlignedStress12;
        stress[QuantityIndices::YZ] = local.faceAlignedStress23;
        stress[QuantityIndices::XZ] = local.faceAlignedStress13;

        alignAlongDipAndStrikeKernel.initialStress =
            runtime::init::initialStress::view(Variant, stress.data());
        std::array<real, 6> rotatedStress{};
        alignAlongDipAndStrikeKernel.rotatedStress =
            runtime::init::rotatedStress::view(Variant, rotatedStress.data());
        alignAlongDipAndStrikeKernel.execute(Variant);

        switch (slipRateOutputType) {
        case seissol::initializer::parameters::SlipRateOutputType::TractionsAndFailure: {
          derived().computeSlipRate(
              local, rotatedUpdatedStress, rotatedStress, tangent1, tangent2, strike, dip);
          break;
        }
        case seissol::initializer::parameters::SlipRateOutputType::VelocityDifference: {
          computeSlipRate(local, tangent1, tangent2, strike, dip);
          break;
        }
        }

        derived().template adjustRotatedUpdatedStress<Cfg>(rotatedUpdatedStress, rotatedStress);

        auto& slipRate = std::get<VariableID::SlipRate>(outputData->vars);
        if (slipRate.isActive) {
          slipRate(DirectionID::Strike, level, i) = local.slipRateStrike;
          slipRate(DirectionID::Dip, level, i) = local.slipRateDip;
        }

        auto& transientTractions = std::get<VariableID::TransientTractions>(outputData->vars);
        if (transientTractions.isActive) {
          transientTractions(DirectionID::Strike, level, i) =
              rotatedUpdatedStress[QuantityIndices::XY];
          transientTractions(DirectionID::Dip, level, i) =
              rotatedUpdatedStress[QuantityIndices::XZ];
          transientTractions(DirectionID::Normal, level, i) =
              local.transientNormalTraction - local.fluidPressure;
        }

        auto& frictionAndState = std::get<VariableID::FrictionAndState>(outputData->vars);
        if (frictionAndState.isActive) {
          frictionAndState(ParamID::FrictionCoefficient, level, i) = local.frictionCoefficient;
          frictionAndState(ParamID::State, level, i) = local.stateVariable;
        }

        auto& ruptureTime = std::get<VariableID::RuptureTime>(outputData->vars);
        if (ruptureTime.isActive) {
          ruptureTime(level, i) = eventAt<DynamicRupture::RuptureTime>(local, local.gpIndex);
        }

        auto& normalVelocity = std::get<VariableID::NormalVelocity>(outputData->vars);
        if (normalVelocity.isActive) {
          normalVelocity(level, i) = local.faultNormalVelocity;
        }

        auto& accumulatedSlip = std::get<VariableID::AccumulatedSlip>(outputData->vars);
        if (accumulatedSlip.isActive) {
          accumulatedSlip(level, i) =
              stateAt<DynamicRupture::AccumulatedSlipMagnitude>(local, local.gpIndex);
        }

        auto& totalTractions = std::get<VariableID::TotalTractions>(outputData->vars);
        if (totalTractions.isActive) {
          std::array<real, tensor::initialStress<Cfg>::size()> unrotatedInitStress{};
          std::array<real, tensor::rotatedStress<Cfg>::size()> rotatedInitStress{};
          for (std::size_t stressVar = 0; stressVar < unrotatedInitStress.size(); ++stressVar) {
            unrotatedInitStress[stressVar] = initialStress[stressVar];
          }
          alignAlongDipAndStrikeKernel.initialStress =
              runtime::init::initialStress::view(Variant, unrotatedInitStress.data());
          alignAlongDipAndStrikeKernel.rotatedStress =
              runtime::init::rotatedStress::view(Variant, rotatedInitStress.data());
          alignAlongDipAndStrikeKernel.execute(Variant);

          totalTractions(DirectionID::Strike, level, i) =
              rotatedUpdatedStress[QuantityIndices::XY] + rotatedInitStress[QuantityIndices::XY];
          totalTractions(DirectionID::Dip, level, i) =
              rotatedUpdatedStress[QuantityIndices::XZ] + rotatedInitStress[QuantityIndices::XZ];
          totalTractions(DirectionID::Normal, level, i) = local.transientNormalTraction -
                                                          local.fluidPressure +
                                                          rotatedInitStress[QuantityIndices::XX];
        }

        auto& ruptureVelocity = std::get<VariableID::RuptureVelocity>(outputData->vars);
        if (ruptureVelocity.isActive) {
          ruptureVelocity(level, i) = this->computeRuptureVelocity(jacobiT2d, local);
        }

        auto& peakSlipsRate = std::get<VariableID::PeakSlipRate>(outputData->vars);
        if (peakSlipsRate.isActive) {
          peakSlipsRate(level, i) = stateAt<DynamicRupture::PeakSlipRate>(local, local.gpIndex);
        }

        auto& dynamicStressTime = std::get<VariableID::DynamicStressTime>(outputData->vars);
        if (dynamicStressTime.isActive) {
          dynamicStressTime(level, i) =
              eventAt<DynamicRupture::DynStressTime>(local, local.gpIndex);
        }

        auto& slipVectors = std::get<VariableID::Slip>(outputData->vars);
        if (slipVectors.isActive && outPoint.quadraturePointFrame.has_value()) {
          // the slip is along the tangents of the quadrature point it is read off
          const auto& there = outPoint.quadraturePointFrame.value();
          const auto slip1 = stateAt<DynamicRupture::Slip1>(local, local.gpIndex);
          const auto slip2 = stateAt<DynamicRupture::Slip2>(local, local.gpIndex);
          slipVectors(DirectionID::Strike, level, i) =
              MeshTools::dot(there.tangent1, strike) * slip1 +
              MeshTools::dot(there.tangent2, strike) * slip2;
          slipVectors(DirectionID::Dip, level, i) = MeshTools::dot(there.tangent1, dip) * slip1 +
                                                    MeshTools::dot(there.tangent2, dip) * slip2;
        } else if (slipVectors.isActive) {
          CoordinateT crossProduct = {0.0, 0.0, 0.0};
          MeshTools::cross(strike, tangent1, crossProduct);

          const double cos1t = MeshTools::dot(strike, tangent1);
          const double scalarProd = MeshTools::dot(crossProduct, normal);

          // Note: cos1t**2 can be greater than 1.0 because of rounding errors -> min
          double sin1t = std::sqrt(1.0 - std::min(1.0, cos1t * cos1t));
          sin1t = (scalarProd > 0) ? sin1t : -sin1t;

          const auto slip1 = stateAt<DynamicRupture::Slip1>(local, local.gpIndex);
          const auto slip2 = stateAt<DynamicRupture::Slip2>(local, local.gpIndex);

          slipVectors(DirectionID::Strike, level, i) = cos1t * slip1 - sin1t * slip2;

          slipVectors(DirectionID::Dip, level, i) = sin1t * slip1 + cos1t * slip2;
        }
        derived().outputSpecifics(outputData, local, level, i);
      }
    }
  };
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::computeLocalStresses(LocalInfo<Cfg>& local) {
  using real = Real<Cfg>;

  const auto diff = [&local](int i) {
    return local.faceAlignedValuesMinus[i] - local.faceAlignedValuesPlus[i];
  };

  // named positively: the matrices below are only filled for the materials that go through the
  // general branch of initializeDynamicRuptureMatrices, and reading them for anything else would
  // reconstruct the Godunov state from zeros
  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic ||
                model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic) {
    // Anisotropy couples the fault-normal and the two tangential directions, poroelasticity adds
    // the fluid pressure as a fourth interface variable. In both cases the Godunov state has to be
    // reconstructed with the full matrix -- exactly as
    // common::precomputeStressFromQInterpolated does it for the solver:
    //
    //   T*   = eta * (Y+ T+ + Y- T- + (v- - v+))
    //   v*_+ = v+ + Y+ (T* - T+)
    const auto& impedanceMatrices =
        local.layer->template var<DynamicRupture::ImpedanceMatrices>(Cfg())[local.ltsId];

    constexpr std::size_t Count =
        model::MaterialOf<Cfg>::Type == model::MaterialType::Poroelastic ? 4 : 3;
    constexpr auto StressIndices = [] {
      if constexpr (Count == 4) {
        return std::array<int, 4>{
            QuantityIndices::XX, QuantityIndices::XY, QuantityIndices::XZ, QuantityIndices::FP};
      } else {
        return std::array<int, 3>{QuantityIndices::XX, QuantityIndices::XY, QuantityIndices::XZ};
      }
    }();
    constexpr auto VelocityIndices = [] {
      if constexpr (Count == 4) {
        return std::array<int, 4>{
            QuantityIndices::U, QuantityIndices::V, QuantityIndices::W, QuantityIndices::FU};
      } else {
        return std::array<int, 3>{QuantityIndices::U, QuantityIndices::V, QuantityIndices::W};
      }
    }();

    // Y+ T+ and Y- T-; the matrices are dense and column major, so [col * Count + row]
    std::array<real, Count> admittedPlus{};
    std::array<real, Count> admittedMinus{};
    for (std::size_t k = 0; k < Count; ++k) {
      for (std::size_t j = 0; j < Count; ++j) {
        admittedPlus[j] += impedanceMatrices.impedance.at(local.gpIndex)[k * Count + j] *
                           local.faceAlignedValuesPlus[StressIndices[k]];
        admittedMinus[j] += impedanceMatrices.impedanceNeig.at(local.gpIndex)[k * Count + j] *
                            local.faceAlignedValuesMinus[StressIndices[k]];
      }
    }

    std::array<real, Count> traction{};
    for (std::size_t k = 0; k < Count; ++k) {
      const real rhs = diff(VelocityIndices[k]) + admittedPlus[k] + admittedMinus[k];
      for (std::size_t j = 0; j < Count; ++j) {
        traction[j] += impedanceMatrices.eta.at(local.gpIndex)[k * Count + j] * rhs;
      }
    }

    local.transientNormalTraction = traction[0];
    local.faceAlignedStress12 = traction[1];
    local.faceAlignedStress13 = traction[2];

    std::array<real, Count> tractionDiff{};
    for (std::size_t k = 0; k < Count; ++k) {
      tractionDiff[k] = traction[k] - local.faceAlignedValuesPlus[StressIndices[k]];
    }

    real normalVelocity = local.faceAlignedValuesPlus[QuantityIndices::U];
    std::array<real, 3> lateralStress{};
    for (std::size_t k = 0; k < Count; ++k) {
      normalVelocity +=
          impedanceMatrices.impedance.at(local.gpIndex)[k * Count + 0] * tractionDiff[k];
      for (std::size_t j = 0; j < 3; ++j) {
        lateralStress[j] +=
            impedanceMatrices.lateralStress.at(local.gpIndex)[k * 3 + j] * tractionDiff[k];
      }
    }
    local.faultNormalVelocity = normalVelocity;

    // the stress components which are not part of the fault-normal Riemann problem
    local.faceAlignedStress22 = local.faceAlignedValuesPlus[QuantityIndices::YY] + lateralStress[0];
    local.faceAlignedStress33 = local.faceAlignedValuesPlus[QuantityIndices::ZZ] + lateralStress[1];
    local.faceAlignedStress23 = local.faceAlignedValuesPlus[QuantityIndices::YZ] + lateralStress[2];
  } else {
    const auto& impAndEta =
        local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
    const real normalDivisor =
        1.0 / (impAndEta.zpNeig(local.gpIndex) + impAndEta.zp(local.gpIndex));
    const real shearDivisor = 1.0 / (impAndEta.zsNeig(local.gpIndex) + impAndEta.zs(local.gpIndex));

    local.faceAlignedStress12 =
        local.faceAlignedValuesPlus[QuantityIndices::XY] +
        ((diff(QuantityIndices::XY) + impAndEta.zsNeig(local.gpIndex) * diff(QuantityIndices::V)) *
         impAndEta.zs(local.gpIndex)) *
            shearDivisor;

    local.faceAlignedStress13 =
        local.faceAlignedValuesPlus[QuantityIndices::XZ] +
        ((diff(QuantityIndices::XZ) + impAndEta.zsNeig(local.gpIndex) * diff(QuantityIndices::W)) *
         impAndEta.zs(local.gpIndex)) *
            shearDivisor;

    local.transientNormalTraction =
        local.faceAlignedValuesPlus[QuantityIndices::XX] +
        ((diff(QuantityIndices::XX) + impAndEta.zpNeig(local.gpIndex) * diff(QuantityIndices::U)) *
         impAndEta.zp(local.gpIndex)) *
            normalDivisor;

    local.faultNormalVelocity =
        local.faceAlignedValuesPlus[QuantityIndices::U] +
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::XX]) *
            impAndEta.invZp(local.gpIndex);

    real missingSigmaValues =
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::XX]);
    missingSigmaValues *=
        (1.0 - 2.0 * std::pow(local.waveSpeedsPlus->sWaveVelocity(local.gpIndex) /
                                  local.waveSpeedsPlus->pWaveVelocity(local.gpIndex),
                              2));

    local.faceAlignedStress22 =
        local.faceAlignedValuesPlus[QuantityIndices::YY] + missingSigmaValues;
    local.faceAlignedStress33 =
        local.faceAlignedValuesPlus[QuantityIndices::ZZ] + missingSigmaValues;
    local.faceAlignedStress23 = local.faceAlignedValuesPlus[QuantityIndices::YZ];
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::updateLocalTractions(LocalInfo<Cfg>& local,
                                                       Real<Cfg> strength,
                                                       Real<Cfg> strengthSlope) {
  const auto component1 = local.iniTraction1 + local.faceAlignedStress12;
  const auto component2 = local.iniTraction2 + local.faceAlignedStress13;
  const auto tracEla = misc::magnitude(component1, component2);

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // the very solve the friction laws run, so the reconstruction cannot drift away from it: with
    // an anisotropic impedance the slip is not parallel to the trial traction, and the strength
    // follows the fault-normal traction, which follows the slip rate
    const auto& impAndEta =
        local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
    const auto& impedanceMatrices =
        local.layer->template var<DynamicRupture::ImpedanceMatrices>(Cfg())[local.ltsId];

    friction_law::common::SlipRateSolution<Cfg> solution{};
    friction_law::common::solveSlipRate<Cfg>(impAndEta,
                                             impedanceMatrices,
                                             local.gpIndex,
                                             component1,
                                             component2,
                                             tracEla,
                                             strength,
                                             strengthSlope,
                                             solution);

    applySlipRate(
        local, solution.slipRate * solution.direction1, solution.slipRate * solution.direction2);
  } else {
    if (tracEla > std::abs(strength)) {
      local.updatedTraction1 =
          ((local.iniTraction1 + local.faceAlignedStress12) / tracEla) * strength;
      local.updatedTraction2 =
          ((local.iniTraction2 + local.faceAlignedStress13) / tracEla) * strength;

      // update stress change
      local.updatedTraction1 -= local.iniTraction1;
      local.updatedTraction2 -= local.iniTraction2;
    } else {
      local.updatedTraction1 = local.faceAlignedStress12;
      local.updatedTraction2 = local.faceAlignedStress13;
    }
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::applySlipRate(LocalInfo<Cfg>& local,
                                                Real<Cfg> slipRate1,
                                                Real<Cfg> slipRate2) {
  const auto& impAndEta = local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
  const auto& impedanceMatrices =
      local.layer->template var<DynamicRupture::ImpedanceMatrices>(Cfg())[local.ltsId];

  local.slipRateTangent1 = slipRate1;
  local.slipRateTangent2 = slipRate2;

  const auto [tractionUpdate1, tractionUpdate2] = friction_law::common::matmulEta<Cfg>(
      impAndEta, impedanceMatrices, local.gpIndex, slipRate1, slipRate2);
  const auto normalUpdate = friction_law::common::matmulEtaNormal<Cfg>(
      impAndEta, impedanceMatrices, local.gpIndex, slipRate1, slipRate2);

  local.updatedTraction1 = local.faceAlignedStress12 - tractionUpdate1;
  local.updatedTraction2 = local.faceAlignedStress13 - tractionUpdate2;
  local.transientNormalTraction -= normalUpdate;

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // computeLocalStresses maps the traction of the Riemann problem to the velocity of the Godunov
    // state through the first row of Y+. The slip moves that traction, and with an anisotropic
    // admittance the two shear components move the fault-normal velocity as well.
    constexpr std::size_t Count = tensor::Zplus<Cfg>::Shape[0];
    local.faultNormalVelocity -=
        impedanceMatrices.impedance.at(local.gpIndex)[0 * Count + 0] * normalUpdate +
        impedanceMatrices.impedance.at(local.gpIndex)[1 * Count + 0] * tractionUpdate1 +
        impedanceMatrices.impedance.at(local.gpIndex)[2 * Count + 0] * tractionUpdate2;
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::projectOntoStrikeAndDip(LocalInfo<Cfg>& local,
                                                          Real<Cfg> alongTangent1,
                                                          Real<Cfg> alongTangent2,
                                                          const std::array<double, 3>& tangent1,
                                                          const std::array<double, 3>& tangent2,
                                                          const std::array<double, 3>& strike,
                                                          const std::array<double, 3>& dip) {
  local.slipRateStrike = static_cast<Real<Cfg>>(0.0);
  local.slipRateDip = static_cast<Real<Cfg>>(0.0);

  for (size_t i = 0; i < 3; ++i) {
    const Real<Cfg> component = alongTangent1 * tangent1[i] + alongTangent2 * tangent2[i];
    local.slipRateStrike += component * strike[i];
    local.slipRateDip += component * dip[i];
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::computeSlipRate(
    LocalInfo<Cfg>& local,
    [[maybe_unused]] const std::array<Real<Cfg>, 6>& rotatedUpdatedStress,
    [[maybe_unused]] const std::array<Real<Cfg>, 6>& rotatedStress,
    [[maybe_unused]] const std::array<double, 3>& tangent1,
    [[maybe_unused]] const std::array<double, 3>& tangent2,
    [[maybe_unused]] const std::array<double, 3>& strike,
    [[maybe_unused]] const std::array<double, 3>& dip) {

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // updateLocalTractions resolves the slip direction along with the magnitude, so all that is
    // left is the rotation onto strike and dip. Recovering the slip rate from the traction
    // difference instead would have to invert the full eta, fault-normal row included, since the
    // shear slip also changes the normal traction.
    projectOntoStrikeAndDip(
        local, local.slipRateTangent1, local.slipRateTangent2, tangent1, tangent2, strike, dip);
  } else {
    // the shear block of eta is a multiple of the identity for every material with an isotropic
    // frame -- poroelasticity included, where the fluid column does not reach the shear rows -- so
    // a scalar is exact and the order of scaling and rotation does not matter
    const auto& impAndEta =
        local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
    local.slipRateStrike =
        -impAndEta.invEtaS(local.gpIndex) *
        (rotatedUpdatedStress[QuantityIndices::XY] - rotatedStress[QuantityIndices::XY]);
    local.slipRateDip =
        -impAndEta.invEtaS(local.gpIndex) *
        (rotatedUpdatedStress[QuantityIndices::XZ] - rotatedStress[QuantityIndices::XZ]);
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::computeSlipRate(LocalInfo<Cfg>& local,
                                                  const std::array<double, 3>& tangent1,
                                                  const std::array<double, 3>& tangent2,
                                                  const std::array<double, 3>& strike,
                                                  const std::array<double, 3>& dip) {
  local.slipRateStrike = static_cast<Real<Cfg>>(0.0);
  local.slipRateDip = static_cast<Real<Cfg>>(0.0);

  for (size_t i = 0; i < 3; ++i) {
    const Real<Cfg> factorMinus = (local.faceAlignedValuesMinus[QuantityIndices::V] * tangent1[i] +
                                   local.faceAlignedValuesMinus[QuantityIndices::W] * tangent2[i]);

    const Real<Cfg> factorPlus = (local.faceAlignedValuesPlus[QuantityIndices::V] * tangent1[i] +
                                  local.faceAlignedValuesPlus[QuantityIndices::W] * tangent2[i]);

    local.slipRateStrike += (factorMinus - factorPlus) * strike[i];
    local.slipRateDip += (factorMinus - factorPlus) * dip[i];
  }
}

template <typename Derived>
template <typename Cfg>
Real<Cfg> ReceiverOutputImpl<Derived>::computeRuptureVelocity(
    const Eigen::Matrix<Real<Cfg>, 2, 2>& jacobiT2d, const LocalInfo<Cfg>& local) {
  using real = Real<Cfg>;
  // the rupture times of the points of the face, where the rupture reached them by the time of the
  // output
  const auto ruptureTime = [&](std::size_t point) {
    return eventAt<DynamicRupture::RuptureTime>(local,
                                                point * Cfg::NumSimulations + local.fusedIndex);
  };
  real ruptureVelocity = 0.0;

  bool needsUpdate{true};
  for (size_t point = 0; point < misc::NumBoundaryGaussPoints<Cfg>; ++point) {
    if (ruptureTime(point) == 0.0) {
      needsUpdate = false;
    }
  }

  if (needsUpdate) {
    constexpr int NumPoly = Cfg::ConvergenceOrder - 1;
    constexpr int NumDegFr2d = (NumPoly + 1) * (NumPoly + 2) / 2;
    std::array<double, NumDegFr2d> projectedRT{};
    projectedRT.fill(0.0);

    std::array<double, static_cast<std::size_t>(2 * NumDegFr2d)> phiAtPoint{};
    phiAtPoint.fill(0.0);

    const auto chiTau2dPoints = init::quadpoints<Cfg>::view::create(init::quadpoints<Cfg>::Values);
    const auto weights = init::quadweights<Cfg>::view::create(init::quadweights<Cfg>::Values);

    for (size_t jBndGP = 0; jBndGP < misc::NumBoundaryGaussPoints<Cfg>; ++jBndGP) {
      const real chi = seissol::multisim::multisimTranspose<Cfg>(chiTau2dPoints, jBndGP, 0);
      const real tau = seissol::multisim::multisimTranspose<Cfg>(chiTau2dPoints, jBndGP, 1);

      basis_function::face::evaluatePolynomials(phiAtPoint.data(), chi, tau, NumPoly);

      for (size_t d = 0; std::cmp_less(d, NumDegFr2d); ++d) {
        projectedRT[d] += weights(jBndGP) * ruptureTime(jBndGP) * phiAtPoint[d];
      }
    }
    // the integrals against the face basis, times the inverse of its mass matrix, which is not
    // diagonal in every basis
    const auto m2inv = seissol::init::M2inv<Cfg>::view::create(seissol::init::M2inv<Cfg>::Values);
    const auto integrals = projectedRT;
    for (size_t d = 0; std::cmp_less(d, NumDegFr2d); ++d) {
      double projected = 0.0;
      for (size_t e = 0; std::cmp_less(e, NumDegFr2d); ++e) {
        if (m2inv.isInRange(d, e)) {
          projected += m2inv(d, e) * integrals[e];
        }
      }
      projectedRT[d] = projected;
    }

    const real chi =
        seissol::multisim::multisimTranspose<Cfg>(chiTau2dPoints, local.nearestInternalGpIndex, 0);
    const real tau =
        seissol::multisim::multisimTranspose<Cfg>(chiTau2dPoints, local.nearestInternalGpIndex, 1);
    basis_function::face::evaluateGradPolynomials(phiAtPoint.data(), chi, tau, NumPoly);

    real dTdChi{0.0};
    real dTdTau{0.0};
    for (size_t d = 0; std::cmp_less(d, NumDegFr2d); ++d) {
      dTdChi += projectedRT[d] * phiAtPoint[2 * d];
      dTdTau += projectedRT[d] * phiAtPoint[2 * d + 1];
    }
    const real dTdX = jacobiT2d(0, 0) * dTdChi + jacobiT2d(0, 1) * dTdTau;
    const real dTdY = jacobiT2d(1, 0) * dTdChi + jacobiT2d(1, 1) * dTdTau;

    const real slowness = misc::magnitude(dTdX, dTdY);
    ruptureVelocity = (slowness == 0.0) ? 0.0 : 1.0 / slowness;
  }

  return ruptureVelocity;
}

template class ReceiverOutputImpl<ImposedSlipRates>;
template class ReceiverOutputImpl<LinearSlipWeakening>;
template class ReceiverOutputImpl<LinearSlipWeakeningBimaterial>;
template class ReceiverOutputImpl<NoFault>;
template class ReceiverOutputImpl<RateAndState>;
template class ReceiverOutputImpl<RateAndStateThermalPressurization>;

} // namespace seissol::dr::output
