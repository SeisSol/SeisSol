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
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "Features/DynamicRupture/Output/RateAndState.h"
#include "Features/DynamicRupture/Physics/FaultOpening.h"
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Physics/FaultStrength.h"
#include "Features/DynamicRupture/Physics/NonlinearDamping.h"
#include "Features/DynamicRupture/Physics/RoughnessDrag.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FaultOpening.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/general/kernel.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Solver/Setup.h"           // IWYU pragma: keep
#include "WavePropagation/Solver/Solver.h"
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
#include <numeric>
#include <type_traits>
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
  std::vector<std::size_t> variables{
      drStorage_->info<DynamicRupture::StressSourceInFaultCS>().index,
      drStorage_->info<DynamicRupture::Mu>().index,
      drStorage_->info<DynamicRupture::RuptureTime>().index,
      drStorage_->info<DynamicRupture::AccumulatedSlipMagnitude>().index,
      drStorage_->info<DynamicRupture::PeakSlipRate>().index,
      drStorage_->info<DynamicRupture::DynStressTime>().index,
      drStorage_->info<DynamicRupture::Slip1>().index,
      drStorage_->info<DynamicRupture::Slip2>().index};
  if (drParameters_->isThermalPressureOn) {
    variables.push_back(drStorage_->info<LTSThermalPressurization::Temperature>().index);
    variables.push_back(drStorage_->info<LTSThermalPressurization::Pressure>().index);
  } else if (drParameters_->isDilatancyOn) {
    variables.push_back(drStorage_->info<LTSDrainage::Pressure>().index);
  }
  if (drParameters_->isOpeningOn) {
    variables.push_back(drStorage_->info<DynamicRupture::Gap>().index);
    variables.push_back(drStorage_->info<DynamicRupture::Opening>().index);
  }
  return variables;
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::getDofs(const Real<Cfg>*(&derivatives),
                                          std::size_t meshId,
                                          std::size_t copy) {
  const auto position = wpBackmap_->get(meshId, copy);
  auto& layer = wpStorage_->layer(position.color);
  // get DOFs from 0th derivatives
  assert(
      layer.var<LTS::CellInformation>()[position.cell].ltsSetup.hasBuffer(BufferType::Derivatives));
  // the cells next to a fault face compute in the configuration of the face
  assert(layer.getIdentifier().config == configIdOf<Cfg>());

  derivatives = layer.var<LTS::Derivatives>(Cfg())[position.cell];
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::getNeighborDofs(const Real<Cfg>*(&derivatives),
                                                  std::size_t meshId,
                                                  std::size_t copy,
                                                  std::size_t side) {
  const auto position = wpBackmap_->get(meshId, copy);
  auto& layer = wpStorage_->layer(position.color);

  derivatives = static_cast<const Real<Cfg>*>(layer.var<LTS::FaceNeighbors>()[position.cell][side]);
  assert(derivatives != nullptr);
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
          positionInStep](std::size_t faceId) {
    constexpr auto Variant = configIdOf<Cfg>();

    const auto& topology = outputData->topology;
    const auto& outFace = topology.faces[faceId];
    auto& faceLayer = drStorage_->layer(outFace.position.color);
    if (faceLayer.getIdentifier().config != Variant) {
      // the face is output by the pass of its own configuration
      return;
    }
    const auto& transform = std::get<FaceTransform<Cfg>>(outFace.transform);

    alignas(Alignment) real dofsPlus[tensor::Q<Cfg>::size()]{};
    alignas(Alignment) real dofsMinus[tensor::Q<Cfg>::size()]{};

    alignas(Alignment) double faceAlignedValuesPlus[tensor::QAtPoint<Cfg>::size()]{};
    alignas(Alignment) double faceAlignedValuesMinus[tensor::QAtPoint<Cfg>::size()]{};

    const auto faceIndex = outFace.faultFaceIndex;

    LocalInfo<Cfg> local{};

    local.layer = &faceLayer;
    local.ltsId = outFace.position.cell;
    local.faceId = faceId;
    local.state = outputData.get();
    local.time = time;
    local.positionInStep = positionInStep;

    local.waveSpeedsPlus =
        &local.layer->template var<DynamicRupture::WaveSpeedsPlus>()[local.ltsId];
    local.waveSpeedsMinus =
        &local.layer->template var<DynamicRupture::WaveSpeedsMinus>()[local.ltsId];
    const auto& faultInfo = faultInfos[faceIndex];

    if (outputType == initializer::parameters::OutputType::Elementwise) {
      std::memcpy(dofsPlus,
                  local.layer->template var<DynamicRupture::TimeDofsPlus>(Cfg())[local.ltsId],
                  sizeof(dofsPlus));
      std::memcpy(dofsMinus,
                  local.layer->template var<DynamicRupture::TimeDofsMinus>(Cfg())[local.ltsId],
                  sizeof(dofsMinus));
    } else {
      // only interpolate for the on-fault receivers
      const real* stePlus = nullptr;
      const real* steMinus = nullptr;

      if constexpr (isDeviceOn()) {
        stePlus = static_cast<const real*>(outputData->gatheredData(outFace.deviceDataPlus));
        steMinus = static_cast<const real*>(outputData->gatheredData(outFace.deviceDataMinus));
      } else {
        getDofs<Cfg>(stePlus, faultInfo.element.value(), outFace.copy);
        if (faultInfo.neighborElement.hasValue()) {
          getDofs<Cfg>(steMinus, faultInfo.neighborElement.value(), outFace.copy);
        } else {
          getNeighborDofs<Cfg>(steMinus, faultInfo.element.value(), outFace.copy, faultInfo.side);
        }
      }

      kernels::Time<Cfg> timeKernel;
      timeKernel.evaluate(timeCoeffs.data(), stePlus, dofsPlus);
      timeKernel.evaluate(timeCoeffs.data(), steMinus, dofsMinus);
    }

    // the rotations and the interpolation frame are properties of the face, so both kernels are
    // configured once here and only fed with per-point basis functions below
    const auto& normal = outFace.faultDirections.faceNormal;
    const auto& tangent1 = outFace.faultDirections.tangent1;
    const auto& tangent2 = outFace.faultDirections.tangent2;
    const auto& strike = outFace.faultDirections.strike;
    const auto& dip = outFace.faultDirections.dip;
    const auto& jacobiT2d = transform.jacobianT2d;

    const auto sourceCount = stressSourceCount(*drParameters_);
    const auto* stressSources =
        local.layer->template var<DynamicRupture::StressSourceInFaultCS>(Cfg());
    const auto* stressSourcePressure =
        local.layer->template var<DynamicRupture::StressSourcePressure>(Cfg());
    const auto* stressSourceOnset =
        local.layer->template var<DynamicRupture::StressSourceOnset>(Cfg());
    const auto* stressSourceRiseTime =
        local.layer->template var<DynamicRupture::StressSourceRiseTime>(Cfg());

    runtime::dynamicRupture::kernel::evaluateFaceAlignedDOFSAtPoint kernel;
    kernel.rotateToFace =
        runtime::init::rotateToFace::view(Variant, transform.glbToFaceAlignedData.data());

    seissol::general::dynamicRupture::kernel::rotateInitStress alignAlongDipAndStrikeKernel;
    alignAlongDipAndStrikeKernel.stressRotationMatrix =
        transform.stressGlbToDipStrikeAligned.data();
    alignAlongDipAndStrikeKernel.reducedFaceAlignedMatrix = transform.stressFaceAlignedToGlb.data();

    // the values of both sides of the fault with these basis functions, for all fused simulations
    const auto evaluateSides = [&](const PlusMinusBasisFunctions& basisFunctions) {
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
    };
    // the values of the simulation `local` stands for
    const auto takeSimulation = [&] {
      for (size_t j = 0; j < tensor::QAtPoint<Cfg>::Shape[seissol::multisim::BasisDim<Cfg>]; ++j) {
        local.faceAlignedValuesPlus[j] =
            faceAlignedValuesPlus[j * Cfg::NumSimulations + local.fusedIndex];
        local.faceAlignedValuesMinus[j] =
            faceAlignedValuesMinus[j * Cfg::NumSimulations + local.fusedIndex];
      }
    };

    // The fit that the strength takes, if it takes one, by its values at the corners of the face.
    // The stresses are linear in the values of both sides, and so is their fit.
    std::array<std::array<double, Face::NumVertices>, Cfg::NumSimulations> fitAtCorners{};
    assert(outFace.strengthFit.empty() || outFace.strengthFit.size() == Face::NumVertices);
    for (std::size_t corner = 0; corner < outFace.strengthFit.size(); ++corner) {
      evaluateSides(outFace.strengthFit[corner]);
      for (std::size_t i = 0; i < Cfg::NumSimulations; ++i) {
        local.fusedIndex = i;
        takeSimulation();
        this->computeLocalStresses(local);
        fitAtCorners[i][corner] = local.transientNormalTraction + local.transientPorePressure;
      }
    }

    for (const auto pointId : topology.pointsOf(faceId)) {
      const auto& outPoint = topology.points[pointId];
      evaluateSides(outPoint.basisFunctions);

      local.nearestGpIndex = static_cast<int>(outPoint.nearestGpIndex);
      local.nearestInternalGpIndex = static_cast<int>(outPoint.nearestInternalGpIndex);

      for (const auto i : topology.receiversOf(pointId)) {
        local.index = i;
        // the simulation among the fused ones of the copy of the face
        local.fusedIndex = outputData->receivers[i].simIndex % Cfg::NumSimulations;
        if (!outFace.strengthFit.empty()) {
          const auto& atCorners = fitAtCorners[local.fusedIndex];
          local.fitOfWaves = std::inner_product(
              atCorners.begin(), atCorners.end(), outPoint.cornerWeights.begin(), 0.0);
        }

        assert(outputData->receivers[i].isInside == true &&
               "a receiver is not within any tetrahedron adjacent to a fault");

        local.gpIndex = outputData->receivers[i].gpIndex;

        local.frictionCoefficient = stateAt<DynamicRupture::Mu>(local, local.gpIndex);
        local.stateVariable = derived().computeStateVariable(local);

        // the whole tensor, since the total traction output rotates it; as the friction law sums
        // it up
        const auto initialStress =
            toDouble(stressAtTime<Cfg>(&stressSources[local.ltsId * sourceCount],
                                       &stressSourceRiseTime[local.ltsId * sourceCount],
                                       &stressSourceOnset[local.ltsId * sourceCount],
                                       sourceCount,
                                       static_cast<std::uint32_t>(local.gpIndex),
                                       static_cast<real>(local.time)));

        local.iniTraction1 = initialStress[QuantityIndices::XY];
        local.iniTraction2 = initialStress[QuantityIndices::XZ];
        local.iniNormalTraction = initialStress[QuantityIndices::XX];
        local.iniPorePressure =
            pressureAtTime<Cfg>(&stressSourcePressure[local.ltsId * sourceCount],
                                &stressSourceRiseTime[local.ltsId * sourceCount],
                                &stressSourceOnset[local.ltsId * sourceCount],
                                sourceCount,
                                static_cast<std::uint32_t>(local.gpIndex),
                                static_cast<real>(local.time));
        local.fluidPressure = derived().computeFluidPressure(local);

        takeSimulation();

        this->computeLocalStresses(local);
        if (drParameters_->isOpeningOn) {
          this->openLocalFault(local);
        }
        // the strength of a point at a gap is its cohesion, as it is under no compression
        const double strength = derived().computeLocalStrength(local) * local.cohesionShare;
        const double strengthSlope = derived().computeLocalStrengthSlope(local);
        derived().updateLocalTractions(local, strength, strengthSlope);

        std::array<double, 6> updatedStress{};
        updatedStress[QuantityIndices::XX] = local.transientNormalTraction;
        updatedStress[QuantityIndices::YY] = local.faceAlignedStress22;
        updatedStress[QuantityIndices::ZZ] = local.faceAlignedStress33;
        updatedStress[QuantityIndices::XY] = local.updatedTraction1;
        updatedStress[QuantityIndices::YZ] = local.faceAlignedStress23;
        updatedStress[QuantityIndices::XZ] = local.updatedTraction2;

        std::array<double, 6> rotatedUpdatedStress{};
        alignAlongDipAndStrikeKernel.initialStress = updatedStress.data();
        alignAlongDipAndStrikeKernel.rotatedStress = rotatedUpdatedStress.data();
        alignAlongDipAndStrikeKernel.execute();

        std::array<double, 6> stress{};
        stress[QuantityIndices::XX] = local.transientNormalTraction;
        stress[QuantityIndices::YY] = local.faceAlignedStress22;
        stress[QuantityIndices::ZZ] = local.faceAlignedStress33;
        stress[QuantityIndices::XY] = local.faceAlignedStress12;
        stress[QuantityIndices::YZ] = local.faceAlignedStress23;
        stress[QuantityIndices::XZ] = local.faceAlignedStress13;

        std::array<double, 6> rotatedStress{};
        alignAlongDipAndStrikeKernel.initialStress = stress.data();
        alignAlongDipAndStrikeKernel.rotatedStress = rotatedStress.data();
        alignAlongDipAndStrikeKernel.execute();

        switch (slipRateOutputType) {
        case seissol::initializer::parameters::SlipRateOutputType::TractionsAndFailure: {
          projectOntoStrikeAndDip(local, tangent1, tangent2, strike, dip);
          break;
        }
        case seissol::initializer::parameters::SlipRateOutputType::VelocityDifference: {
          computeSlipRate(local, tangent1, tangent2, strike, dip);
          break;
        }
        }

        derived().adjustRotatedUpdatedStress(local, rotatedUpdatedStress, rotatedStress);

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
              local.transientNormalTraction - local.pressureInFault();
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
          std::array<double, 6> rotatedInitStress{};
          alignAlongDipAndStrikeKernel.initialStress = initialStress.data();
          alignAlongDipAndStrikeKernel.rotatedStress = rotatedInitStress.data();
          alignAlongDipAndStrikeKernel.execute();

          totalTractions(DirectionID::Strike, level, i) =
              rotatedUpdatedStress[QuantityIndices::XY] + rotatedInitStress[QuantityIndices::XY];
          totalTractions(DirectionID::Dip, level, i) =
              rotatedUpdatedStress[QuantityIndices::XZ] + rotatedInitStress[QuantityIndices::XZ];
          totalTractions(DirectionID::Normal, level, i) = local.transientNormalTraction -
                                                          local.pressureInFault() +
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
        if (slipVectors.isActive) {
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

        auto& tpVariables = std::get<VariableID::ThermalPressurizationVariables>(outputData->vars);
        if (tpVariables.isActive) {
          if (drParameters_->isThermalPressureOn) {
            tpVariables(TPID::Temperature, level, i) =
                stateAt<LTSThermalPressurization::Temperature>(local, local.gpIndex);
          }
          tpVariables(TPID::Pressure, level, i) = local.fluidPressure;
        }

        auto& opening = std::get<VariableID::Opening>(outputData->vars);
        if (opening.isActive) {
          opening(OpeningID::Gap, level, i) = local.gap;
          opening(OpeningID::Rate, level, i) = local.openingRate;
          opening(OpeningID::Accumulated, level, i) = local.opening;
        }
      }
    }
  };
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::computeLocalStresses(LocalInfo<Cfg>& local) {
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
    std::array<double, Count> admittedPlus{};
    std::array<double, Count> admittedMinus{};
    for (std::size_t k = 0; k < Count; ++k) {
      for (std::size_t j = 0; j < Count; ++j) {
        admittedPlus[j] += impedanceMatrices.impedance[k * Count + j] *
                           local.faceAlignedValuesPlus[StressIndices[k]];
        admittedMinus[j] += impedanceMatrices.impedanceNeig[k * Count + j] *
                            local.faceAlignedValuesMinus[StressIndices[k]];
      }
    }

    std::array<double, Count> traction{};
    for (std::size_t k = 0; k < Count; ++k) {
      const double rhs = diff(VelocityIndices[k]) + admittedPlus[k] + admittedMinus[k];
      for (std::size_t j = 0; j < Count; ++j) {
        traction[j] += impedanceMatrices.eta[k * Count + j] * rhs;
      }
    }

    if constexpr (dr::HasPoreFluid<Cfg>) {
      // what common::holdBackPoreFluid makes of it if the fault has a skin
      local.transientPorePressure = traction[3];
      const auto& skin = local.layer->template var<DynamicRupture::Skin>(Cfg())[local.ltsId];
      if (skin.exists) {
        const auto side = [&](const auto& values) {
          return dr::PoreFluidSide<double>{.normalStress = values[QuantityIndices::XX],
                                           .porePressure = values[QuantityIndices::FP],
                                           .normalVelocity = values[QuantityIndices::U],
                                           .filtration = values[QuantityIndices::FU]};
        };
        const auto jump = skin.template pressureJump<double>(
            local.gpIndex, side(local.faceAlignedValuesPlus), side(local.faceAlignedValuesMinus));
        const double pressureMinus = traction[3] - skin.pressureShare * jump;
        const double pressurePlus = pressureMinus + jump;
        local.transientPorePressure = dr::strengthPressure<double>(
            drParameters_->strengthPorePressure, pressurePlus, pressureMinus);
        // the rest is that of the plus side
        traction[0] -= skin.stressShare * jump;
        traction[3] = pressurePlus;
      }
    }
    local.transientNormalTraction = traction[0];
    local.faceAlignedStress12 = traction[1];
    local.faceAlignedStress13 = traction[2];

    std::array<double, Count> tractionDiff{};
    for (std::size_t k = 0; k < Count; ++k) {
      tractionDiff[k] = traction[k] - local.faceAlignedValuesPlus[StressIndices[k]];
    }

    double normalVelocity = local.faceAlignedValuesPlus[QuantityIndices::U];
    std::array<double, 3> lateralStress{};
    for (std::size_t k = 0; k < Count; ++k) {
      normalVelocity += impedanceMatrices.impedance[k * Count + 0] * tractionDiff[k];
      for (std::size_t j = 0; j < 3; ++j) {
        lateralStress[j] += impedanceMatrices.lateralStress[k * 3 + j] * tractionDiff[k];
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
    const double normalDivisor = 1.0 / (static_cast<double>(impAndEta.zpNeig) + impAndEta.zp);
    const double shearDivisor = 1.0 / (static_cast<double>(impAndEta.zsNeig) + impAndEta.zs);

    local.faceAlignedStress12 =
        local.faceAlignedValuesPlus[QuantityIndices::XY] +
        ((diff(QuantityIndices::XY) + impAndEta.zsNeig * diff(QuantityIndices::V)) * impAndEta.zs) *
            shearDivisor;

    local.faceAlignedStress13 =
        local.faceAlignedValuesPlus[QuantityIndices::XZ] +
        ((diff(QuantityIndices::XZ) + impAndEta.zsNeig * diff(QuantityIndices::W)) * impAndEta.zs) *
            shearDivisor;

    local.transientNormalTraction =
        local.faceAlignedValuesPlus[QuantityIndices::XX] +
        ((diff(QuantityIndices::XX) + impAndEta.zpNeig * diff(QuantityIndices::U)) * impAndEta.zp) *
            normalDivisor;

    local.faultNormalVelocity =
        local.faceAlignedValuesPlus[QuantityIndices::U] +
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::XX]) *
            impAndEta.invZp;

    double missingSigmaValues =
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::XX]);
    missingSigmaValues *= (1.0 - 2.0 * std::pow(local.waveSpeedsPlus->sWaveVelocity /
                                                    local.waveSpeedsPlus->pWaveVelocity,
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
void ReceiverOutputImpl<Derived>::openLocalFault(LocalInfo<Cfg>& local) {
  constexpr bool IsCoupled = model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic;
  // in the precision of the friction laws where the very solve of theirs runs
  using RealT = std::conditional_t<IsCoupled, Real<Cfg>, double>;

  auto& layer = *local.layer;
  // the parameters stay as they are during the run, so that the host has them
  const auto parameter = [&local](const auto* values) {
    return static_cast<RealT>(values[local.ltsId][local.gpIndex]);
  };
  const auto& impAndEta = layer.template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
  const auto& impedanceMatrices =
      layer.template var<DynamicRupture::ImpedanceMatrices>(Cfg())[local.ltsId];

  // two sides that touch, unless it turns out otherwise
  local.openingRate = 0;
  local.atGap.reset();
  local.cohesionShare = 1;

  local.gap = stateAt<DynamicRupture::Gap>(local, local.gpIndex);
  local.opening = stateAt<DynamicRupture::Opening>(local, local.gpIndex);
  const auto slip =
      static_cast<RealT>(stateAt<DynamicRupture::AccumulatedSlipMagnitude>(local, local.gpIndex));

  auto bondShare = friction_law::opening::bondShare(
      slip,
      static_cast<RealT>(local.opening),
      parameter(layer.template var<DynamicRupture::BondDistance>(Cfg())));
  if (layer.template has<LTSLinearSlipWeakening::ForcedRuptureTime>()) {
    const auto broken = friction_law::common::forcedRupture(
        static_cast<RealT>(local.time),
        parameter(layer.template var<LTSLinearSlipWeakening::ForcedRuptureTime>(Cfg())),
        static_cast<RealT>(drParameters_->t0[0]));
    bondShare = std::min(bondShare, static_cast<RealT>(1.0) - broken);
  }

  // the gap at an instant: no time passes that would change it
  const friction_law::opening::Gap<RealT> gap{
      .width = static_cast<RealT>(local.gap),
      .duration = 0,
      .bond = parameter(layer.template var<DynamicRupture::TensileStrength>(Cfg())) * bondShare,
      .pressureLoss = parameter(layer.template var<DynamicRupture::GapPressureLoss>(Cfg())),
      .pressureLossWidth =
          parameter(layer.template var<DynamicRupture::GapPressureLossWidth>(Cfg()))};
  const double pressure = drParameters_->isThermalPressureOn ? drParameters_->initialPressure : 0.0;
  const auto stick = static_cast<RealT>(local.normalStressUnder(pressure));

  // whether the point is open, and what it then takes off the stresses
  const auto open = [&](const auto& point, double etaNormal, double etaShear1, double etaShear2) {
    if (gap.width <= 0 && point.normalStressAt(0) <= gap.bond) {
      return;
    }
    local.openingRate = point.openingRate(gap);
    local.atGap = {.tension = gap.tensionAt(gap.width), .pressure = pressure};
    local.cohesionShare = bondShare;
    const double normalUpdate = etaNormal * local.openingRate;
    const double tractionUpdate1 = etaShear1 * local.openingRate;
    const double tractionUpdate2 = etaShear2 * local.openingRate;
    local.transientNormalTraction -= normalUpdate;
    local.faceAlignedStress12 -= tractionUpdate1;
    local.faceAlignedStress13 -= tractionUpdate2;
    // (that of the plus side, as in applySlipRate())
    if constexpr (IsCoupled) {
      constexpr std::size_t Count = tensor::Zplus<Cfg>::Shape[0];
      local.faultNormalVelocity -= impedanceMatrices.impedance[0 * Count + 0] * normalUpdate +
                                   impedanceMatrices.impedance[1 * Count + 0] * tractionUpdate1 +
                                   impedanceMatrices.impedance[2 * Count + 0] * tractionUpdate2;
    } else {
      local.faultNormalVelocity -= impAndEta.invZp * normalUpdate;
    }
  };

  if constexpr (IsCoupled) {
    const auto* eta = impedanceMatrices.eta;
    const RealT cohesion =
        layer.template has<LTSLinearSlipWeakening::Cohesion>()
            ? -parameter(layer.template var<LTSLinearSlipWeakening::Cohesion>(Cfg())) * bondShare
            : 0;
    open(
        friction_law::CoupledPoint<Cfg>{
            .impAndEta = impAndEta,
            .impedanceMatrices = impedanceMatrices,
            .stick = stick,
            .traction1 = static_cast<RealT>(local.iniTraction1 + local.faceAlignedStress12),
            .traction2 = static_cast<RealT>(local.iniTraction2 + local.faceAlignedStress13),
            .cohesion = cohesion},
        eta[0],
        eta[1],
        eta[2]);
  } else {
    open(friction_law::UncoupledPoint<double>{.stick = stick, .eta = impAndEta.etaP},
         impAndEta.etaP,
         0,
         0);
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::updateLocalTractions(LocalInfo<Cfg>& local,
                                                       double strength,
                                                       double strengthSlope) {
  // the shear stress of the sources that is left for the friction to hold or to slip against: the
  // drag of the roughness takes a part of it (see friction_law::common::dragSlip)
  auto initial1 = local.iniTraction1;
  auto initial2 = local.iniTraction2;
  if (drParameters_->isRoughnessDragOn) {
    const auto* const stiffness =
        local.layer->template var<DynamicRupture::DragStiffness>(Cfg())[local.ltsId];
    const auto* const limit =
        local.layer->template var<DynamicRupture::DragLimit>(Cfg())[local.ltsId];
    const friction_law::drag::RoughnessDrag<double> roughness{.stiffness = stiffness[local.gpIndex],
                                                              .limit = limit[local.gpIndex]};
    const auto slip1 = stateAt<DynamicRupture::Slip1>(local, local.gpIndex);
    const auto slip2 = stateAt<DynamicRupture::Slip2>(local, local.gpIndex);
    const auto dragPerSlip = roughness.perSlip(misc::magnitude(slip1, slip2));
    initial1 -= dragPerSlip * slip1;
    initial2 -= dragPerSlip * slip2;
  }
  const auto component1 = initial1 + local.faceAlignedStress12;
  const auto component2 = initial2 + local.faceAlignedStress13;
  const auto tracEla = misc::magnitude(component1, component2);

  // the very solve the friction laws run, in their precision, so the reconstruction cannot drift
  // away from it
  const auto solveAndApply = [&](const auto& damping) {
    const auto& impAndEta =
        local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
    const auto& impedanceMatrices =
        local.layer->template var<DynamicRupture::ImpedanceMatrices>(Cfg())[local.ltsId];

    friction_law::common::SlipRateSolution<Cfg> solution{};
    friction_law::common::solveSlipRate<Cfg>(
        impAndEta,
        impedanceMatrices,
        static_cast<Real<Cfg>>(component1),
        static_cast<Real<Cfg>>(component2),
        static_cast<Real<Cfg>>(tracEla),
        friction_law::FaultStrength<Real<Cfg>>{.atRest = static_cast<Real<Cfg>>(strength),
                                               .slope = static_cast<Real<Cfg>>(strengthSlope)},
        damping,
        solution);

    applySlipRate(
        local, solution.slipRate * solution.direction1, solution.slipRate * solution.direction2);
  };

  if (drParameters_->isNonlinearDampingOn) {
    const auto* const stress =
        local.layer->template var<LTSNonlinearDamping::DampingStress>(Cfg())[local.ltsId];
    const auto* const slipRate =
        local.layer->template var<LTSNonlinearDamping::DampingSlipRate>(Cfg())[local.ltsId];
    solveAndApply(friction_law::nrd::Damping<Real<Cfg>>{
        stress[local.gpIndex],
        slipRate[local.gpIndex],
        static_cast<Real<Cfg>>(drParameters_->dampingExponent)});
  } else if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // with an anisotropic impedance, the slip is not parallel to the trial traction, and the
    // strength follows the fault-normal traction, which follows the slip rate
    solveAndApply(friction_law::nrd::NoDamping{});
  } else {
    if (tracEla > std::abs(strength)) {
      local.updatedTraction1 = (component1 / tracEla) * strength;
      local.updatedTraction2 = (component2 / tracEla) * strength;

      // update stress change
      local.updatedTraction1 -= initial1;
      local.updatedTraction2 -= initial2;

      // the shear block of eta is a multiple of the identity for every material with an isotropic
      // frame -- poroelasticity included, where the fluid column does not reach the shear rows
      const auto& impAndEta =
          local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
      local.slipRateTangent1 =
          -impAndEta.invEtaS * (local.updatedTraction1 - local.faceAlignedStress12);
      local.slipRateTangent2 =
          -impAndEta.invEtaS * (local.updatedTraction2 - local.faceAlignedStress13);
    } else {
      local.updatedTraction1 = local.faceAlignedStress12;
      local.updatedTraction2 = local.faceAlignedStress13;

      // Not the difference of the two tractions, which need not be zero: the compiler may compute
      // the same value twice, once with fused operations and once without.
      local.slipRateTangent1 = 0.0;
      local.slipRateTangent2 = 0.0;
    }
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::applySlipRate(LocalInfo<Cfg>& local,
                                                double slipRate1,
                                                double slipRate2) {
  const auto& impAndEta = local.layer->template var<DynamicRupture::ImpAndEta>(Cfg())[local.ltsId];
  const auto& impedanceMatrices =
      local.layer->template var<DynamicRupture::ImpedanceMatrices>(Cfg())[local.ltsId];

  local.slipRateTangent1 = slipRate1;
  local.slipRateTangent2 = slipRate2;

  const auto rate1 = static_cast<Real<Cfg>>(slipRate1);
  const auto rate2 = static_cast<Real<Cfg>>(slipRate2);
  const auto [tractionUpdate1, tractionUpdate2] =
      friction_law::common::matmulEta<Cfg>(impAndEta, impedanceMatrices, rate1, rate2);
  const auto normalUpdate =
      friction_law::common::matmulEtaNormal<Cfg>(impAndEta, impedanceMatrices, rate1, rate2);

  local.updatedTraction1 = local.faceAlignedStress12 - tractionUpdate1;
  local.updatedTraction2 = local.faceAlignedStress13 - tractionUpdate2;
  local.transientNormalTraction -= normalUpdate;

  if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
    // computeLocalStresses maps the traction of the Riemann problem to the velocity of the Godunov
    // state through the first row of Y+. The slip moves that traction, and with an anisotropic
    // admittance the two shear components move the fault-normal velocity as well.
    constexpr std::size_t Count = tensor::Zplus<Cfg>::Shape[0];
    local.faultNormalVelocity -= impedanceMatrices.impedance[0 * Count + 0] * normalUpdate +
                                 impedanceMatrices.impedance[1 * Count + 0] * tractionUpdate1 +
                                 impedanceMatrices.impedance[2 * Count + 0] * tractionUpdate2;
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::projectOntoStrikeAndDip(LocalInfo<Cfg>& local,
                                                          const std::array<double, 3>& tangent1,
                                                          const std::array<double, 3>& tangent2,
                                                          const std::array<double, 3>& strike,
                                                          const std::array<double, 3>& dip) {
  local.slipRateStrike = 0.0;
  local.slipRateDip = 0.0;

  for (size_t i = 0; i < 3; ++i) {
    const double component =
        local.slipRateTangent1 * tangent1[i] + local.slipRateTangent2 * tangent2[i];
    local.slipRateStrike += component * strike[i];
    local.slipRateDip += component * dip[i];
  }
}

template <typename Derived>
template <typename Cfg>
void ReceiverOutputImpl<Derived>::computeSlipRate(LocalInfo<Cfg>& local,
                                                  const std::array<double, 3>& tangent1,
                                                  const std::array<double, 3>& tangent2,
                                                  const std::array<double, 3>& strike,
                                                  const std::array<double, 3>& dip) {
  local.slipRateStrike = 0.0;
  local.slipRateDip = 0.0;

  for (size_t i = 0; i < 3; ++i) {
    const double factorMinus = (local.faceAlignedValuesMinus[QuantityIndices::V] * tangent1[i] +
                                local.faceAlignedValuesMinus[QuantityIndices::W] * tangent2[i]);

    const double factorPlus = (local.faceAlignedValuesPlus[QuantityIndices::V] * tangent1[i] +
                               local.faceAlignedValuesPlus[QuantityIndices::W] * tangent2[i]);

    local.slipRateStrike += (factorMinus - factorPlus) * strike[i];
    local.slipRateDip += (factorMinus - factorPlus) * dip[i];
  }
}

template <typename Derived>
template <typename Cfg>
double ReceiverOutputImpl<Derived>::computeRuptureVelocity(const Eigen::Matrix2d& jacobiT2d,
                                                           const LocalInfo<Cfg>& local) {
  // the rupture times of the points of the face, where the rupture reached them by the time of the
  // output
  const auto ruptureTime = [&](std::size_t point) {
    return eventAt<DynamicRupture::RuptureTime>(local,
                                                point * Cfg::NumSimulations + local.fusedIndex);
  };
  double ruptureVelocity = 0.0;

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

    // the rule in double precision, also where the configuration computes in single precision
    const auto chiTau2dPoints =
        init::quadpointsF64<Cfg>::view::create(init::quadpointsF64<Cfg>::Values);
    const auto weights = init::quadweightsF64<Cfg>::view::create(init::quadweightsF64<Cfg>::Values);

    for (size_t jBndGP = 0; jBndGP < misc::NumBoundaryGaussPoints<Cfg>; ++jBndGP) {
      const double chi = chiTau2dPoints(jBndGP, 0);
      const double tau = chiTau2dPoints(jBndGP, 1);

      basis_function::tri_dubiner::evaluatePolynomials(phiAtPoint.data(), chi, tau, NumPoly);

      for (size_t d = 0; std::cmp_less(d, NumDegFr2d); ++d) {
        projectedRT[d] += weights(jBndGP) * ruptureTime(jBndGP) * phiAtPoint[d];
      }
    }
    const auto m2inv = seissol::init::M2inv<Cfg>::view::create(seissol::init::M2inv<Cfg>::Values);
    for (size_t d = 0; std::cmp_less(d, NumDegFr2d); ++d) {
      projectedRT[d] *= m2inv(d, d);
    }

    const double chi = chiTau2dPoints(local.nearestInternalGpIndex, 0);
    const double tau = chiTau2dPoints(local.nearestInternalGpIndex, 1);
    basis_function::tri_dubiner::evaluateGradPolynomials(phiAtPoint.data(), chi, tau, NumPoly);

    double dTdChi{0.0};
    double dTdTau{0.0};
    for (size_t d = 0; std::cmp_less(d, NumDegFr2d); ++d) {
      dTdChi += projectedRT[d] * phiAtPoint[2 * d];
      dTdTau += projectedRT[d] * phiAtPoint[2 * d + 1];
    }
    const double dTdX = jacobiT2d(0, 0) * dTdChi + jacobiT2d(0, 1) * dTdTau;
    const double dTdY = jacobiT2d(1, 0) * dTdChi + jacobiT2d(1, 1) * dTdTau;

    const double slowness = misc::magnitude(dTdX, dTdY);
    ruptureVelocity = (slowness == 0.0) ? 0.0 : 1.0 / slowness;
  }

  return ruptureVelocity;
}

template class ReceiverOutputImpl<ImposedSlipRates>;
template class ReceiverOutputImpl<LinearSlipWeakening>;
template class ReceiverOutputImpl<LinearSlipWeakeningBimaterial>;
template class ReceiverOutputImpl<NoFault>;
template class ReceiverOutputImpl<RateAndState>;

} // namespace seissol::dr::output
