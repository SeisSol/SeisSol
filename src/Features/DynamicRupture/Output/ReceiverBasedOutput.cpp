// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReceiverBasedOutput.h"

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Setup/ReadParameters.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h" // IWYU pragma: keep
#include "WavePropagation/Solver/Setup.h"           // IWYU pragma: keep
#include "WavePropagation/Solver/Solver.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

using namespace seissol::dr::misc::quantity_indices;

namespace seissol::dr::output {
void ReceiverOutput::setLtsData(LTS::Storage& userWpStorage,
                                LTS::Backmap& userWpBackmap,
                                DynamicRupture::Storage& userDrStorage) {
  wpStorage_ = &userWpStorage;
  wpBackmap_ = &userWpBackmap;
  drStorage_ = &userDrStorage;
}

void ReceiverOutput::getFaceDerivatives(const real*(&faceDerivatives),
                                        std::size_t meshId,
                                        std::size_t side) {
  const auto position = wpBackmap_->get(meshId);
  auto& layer = wpStorage_->layer(position.color);
  // the traces of the time derivatives the cell writes on the fault face
  assert(layer.var<LTS::CellInformation>()[position.cell].ltsSetup.faceBuffer(side) ==
         BufferType::Derivatives);

  faceDerivatives = layer.var<LTS::FaceBuffers>()[position.cell][side];
}

void ReceiverOutput::getNeighborFaceDerivatives(const real*(&faceDerivatives),
                                                std::size_t meshId,
                                                std::size_t side) {
  const auto position = wpBackmap_->get(meshId);
  auto& layer = wpStorage_->layer(position.color);

  faceDerivatives = layer.var<LTS::FaceNeighbors>()[position.cell][side];
  assert(faceDerivatives != nullptr);
}

void ReceiverOutput::calcFaultOutput(
    seissol::initializer::parameters::OutputType outputType,
    seissol::initializer::parameters::SlipRateOutputType slipRateOutputType,
    const std::shared_ptr<ReceiverOutputData>& outputData,
    parallel::runtime::StreamRuntime& runtime,
    double stateTime,
    double time,
    double dt,
    double indt) {

  const size_t level = (outputType == seissol::initializer::parameters::OutputType::AtPickpoint)
                           ? outputData->currentCacheLevel
                           : 0;
  const auto& faultInfos = meshReader_->getFault();

  // the friction solve advances in the sub intervals of the time quadrature; the stored friction
  // state belongs to the last of them
  const auto frictionTime = seissol::dr::friction_law::FrictionSolver::computeDeltaT(
      seissol::quadrature::ShiftedGaussLegendre(ConvergenceOrder, 0, dt).first);

  const auto timeCoeffs = kernels::timeBasis().point(indt, dt);
  auto integrateCoeffs = kernels::timeBasis().integrate(0, indt, dt);
  for (auto& coeff : integrateCoeffs) {
    coeff = -coeff;
  }

  auto& callRuntime =
      outputData->extraRuntime.has_value() ? outputData->extraRuntime.value() : runtime;

  if constexpr (isDeviceOn()) {
    if (outputData->extraRuntime.has_value()) {
      runtime.eventSync(outputData->extraRuntime->eventRecord());
    }
    outputData->deviceDataCollector->gatherToHost(runtime.stream());
    for (auto& [_, dataCollector] : outputData->deviceVariables) {
      dataCollector->gatherToHost(runtime.stream());
    }
    if (outputData->extraRuntime.has_value()) {
      outputData->extraRuntime->eventSync(runtime.eventRecord());
    }
  }

  const auto handler = [this,
                        outputData,
                        &faultInfos,
                        outputType,
                        slipRateOutputType,
                        level,
                        timeCoeffs,
                        integrateCoeffs,
                        stateTime,
                        frictionTime](std::size_t faceId) {
    alignas(Alignment) real dofsPlus[tensor::Q::size()]{};
    alignas(Alignment) real dofsMinus[tensor::Q::size()]{};
    // the traces of both sides on the face at the time of the output
    alignas(Alignment) real tracePlus[tensor::faceTraceNeighbor::size()]{};
    alignas(Alignment) real traceMinus[tensor::faceTraceNeighbor::size()]{};

    alignas(Alignment) real faceAlignedValuesPlus[tensor::QAtPoint::size()]{};
    alignas(Alignment) real faceAlignedValuesMinus[tensor::QAtPoint::size()]{};

    const auto& topology = outputData->topology;
    const auto& outFace = topology.faces[faceId];
    const auto faceIndex = outFace.faultFaceIndex;

    LocalInfo local{};

    local.layer = &drStorage_->layer(outFace.position.color);
    local.ltsId = outFace.position.cell;
    local.faceId = faceId;
    local.state = outputData.get();
    local.time = stateTime;
    local.deltaT = frictionTime.deltaT.back();
    local.printWarning = &this->printRSFWarning_;

    local.waveSpeedsPlus = &((local.layer->var<DynamicRupture::WaveSpeedsPlus>())[local.ltsId]);
    local.waveSpeedsMinus = &((local.layer->var<DynamicRupture::WaveSpeedsMinus>())[local.ltsId]);
    const auto& faultInfo = faultInfos[faceIndex];

    const bool elementwise = outputType == initializer::parameters::OutputType::Elementwise;
    if (elementwise) {
      std::memcpy(dofsPlus,
                  local.layer->var<DynamicRupture::TimeDofsPlus>()[local.ltsId],
                  sizeof(dofsPlus));
      std::memcpy(dofsMinus,
                  local.layer->var<DynamicRupture::TimeDofsMinus>()[local.ltsId],
                  sizeof(dofsMinus));
    } else {
      // only interpolate for the on-fault receivers, from the traces of the time derivatives both
      // sides write on the face
      const real* stePlus = nullptr;
      const real* steMinus = nullptr;

      if constexpr (isDeviceOn()) {
        stePlus = outputData->deviceDataCollector->get(outFace.deviceDataPlus);
        steMinus = outputData->deviceDataCollector->get(outFace.deviceDataMinus);
      } else {
        getFaceDerivatives(stePlus, faultInfo.element.value(), faultInfo.side);
        if (faultInfo.neighborElement.hasValue()) {
          getFaceDerivatives(steMinus, faultInfo.neighborElement.value(), faultInfo.neighborSide);
        } else {
          getNeighborFaceDerivatives(steMinus, faultInfo.element.value(), faultInfo.side);
        }
      }

      timeKernel_.evaluateTrace(timeCoeffs.data(), stePlus, tracePlus);
      timeKernel_.evaluateTrace(timeCoeffs.data(), steMinus, traceMinus);
    }

    const auto sourceCount = stressSourceCount(*drParameters_);
    const auto* stressSources = local.layer->var<DynamicRupture::StressSourceInFaultCS>();
    const auto* stressSourceOnset = local.layer->var<DynamicRupture::StressSourceOnset>();
    const auto* stressSourceRiseTime = local.layer->var<DynamicRupture::StressSourceRiseTime>();

    seissol::dynamicRupture::kernel::evaluateFaceAlignedDOFSAtPoint kernel;
    seissol::dynamicRupture::kernel::evaluateFaceAlignedTraceAtPoint traceKernel;
    seissol::dynamicRupture::kernel::rotateInitStress alignAlongDipAndStrikeKernel;

    for (const auto pointId : topology.pointsOf(faceId)) {
      const auto& outPoint = topology.points[pointId];

      // the rotations and the interpolation frame are the ones of the face, unless the face may
      // be curved and the point has its own
      const auto& frame = topology.frameOf(pointId);
      const auto& normal = frame.faultDirections.faceNormal;
      const auto& tangent1 = frame.faultDirections.tangent1;
      const auto& tangent2 = frame.faultDirections.tangent2;
      const auto& strike = frame.faultDirections.strike;
      const auto& dip = frame.faultDirections.dip;
      const auto& jacobiT2d = frame.jacobianT2d;

      alignAlongDipAndStrikeKernel.stressRotationMatrix = frame.stressGlbToDipStrikeAligned.data();
      alignAlongDipAndStrikeKernel.reducedFaceAlignedMatrix = frame.stressFaceAlignedToGlb.data();

      if (elementwise) {
        kernel.Tinv = frame.glbToFaceAlignedData.data();

        kernel.Q = dofsPlus;
        kernel.basisFunctionsAtPoint = outPoint.basisFunctions.plusSide.data();
        kernel.QAtPoint = faceAlignedValuesPlus;
        kernel.execute();

        kernel.Q = dofsMinus;
        kernel.basisFunctionsAtPoint = outPoint.basisFunctions.minusSide.data();
        kernel.QAtPoint = faceAlignedValuesMinus;
        kernel.execute();
      } else {
        // both traces are in the parametrisation of the plus side, so one face basis reads both
        traceKernel.Tinv = frame.glbToFaceAlignedData.data();
        traceKernel.faceBasisAtPoint = outPoint.faceBasisFunctions.data();

        traceKernel.faceTraceNeighbor = tracePlus;
        traceKernel.QAtPoint = faceAlignedValuesPlus;
        traceKernel.execute();

        traceKernel.faceTraceNeighbor = traceMinus;
        traceKernel.QAtPoint = faceAlignedValuesMinus;
        traceKernel.execute();
      }

      local.nearestGpIndex = static_cast<int>(outPoint.nearestGpIndex);
      local.nearestInternalGpIndex = static_cast<int>(outPoint.nearestInternalGpIndex);

      for (const auto i : topology.receiversOf(pointId)) {
        local.index = i;
        local.fusedIndex = outputData->receivers[i].simIndex;

        assert(outputData->receivers[i].isInside == true &&
               "a receiver is not within any tetrahedron adjacent to a fault");

        local.gpIndex = outputData->receivers[i].gpIndex;
        local.internalGpIndexFused = outputData->receivers[i].internalGpIndexFused;

        local.frictionCoefficient = getCellData<DynamicRupture::Mu>(local)[local.gpIndex];
        local.stateVariable = this->computeStateVariable(local);

        // the whole tensor, since the total traction output rotates it; read off the quadrature
        // point, and turned out of the frame there where the point has a frame of its own
        auto initialStress = stressAtTime(&stressSources[local.ltsId * sourceCount],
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
        local.fluidPressure = this->computeFluidPressure(local);

        for (size_t j = 0; j < tensor::QAtPoint::Shape[seissol::multisim::BasisFunctionDimension];
             ++j) {
          local.faceAlignedValuesPlus[j] =
              faceAlignedValuesPlus[j * seissol::multisim::NumSimulations + local.fusedIndex];
          local.faceAlignedValuesMinus[j] =
              faceAlignedValuesMinus[j * seissol::multisim::NumSimulations + local.fusedIndex];
        }

        this->handleNonConvergence(local);

        this->computeLocalStresses(local);
        const real strength = this->computeLocalStrength(local);
        const real strengthSlope = this->computeLocalStrengthSlope(local);
        seissol::dr::output::ReceiverOutput::updateLocalTractions(local, strength, strengthSlope);

        std::array<real, 6> updatedStress{};
        updatedStress[QuantityIndices::XX] = local.transientNormalTraction;
        updatedStress[QuantityIndices::YY] = local.faceAlignedStress22;
        updatedStress[QuantityIndices::ZZ] = local.faceAlignedStress33;
        updatedStress[QuantityIndices::XY] = local.updatedTraction1;
        updatedStress[QuantityIndices::YZ] = local.faceAlignedStress23;
        updatedStress[QuantityIndices::XZ] = local.updatedTraction2;

        alignAlongDipAndStrikeKernel.initialStress = updatedStress.data();
        std::array<real, 6> rotatedUpdatedStress{};
        alignAlongDipAndStrikeKernel.rotatedStress = rotatedUpdatedStress.data();
        alignAlongDipAndStrikeKernel.execute();

        std::array<real, 6> stress{};
        stress[QuantityIndices::XX] = local.transientNormalTraction;
        stress[QuantityIndices::YY] = local.faceAlignedStress22;
        stress[QuantityIndices::ZZ] = local.faceAlignedStress33;
        stress[QuantityIndices::XY] = local.faceAlignedStress12;
        stress[QuantityIndices::YZ] = local.faceAlignedStress23;
        stress[QuantityIndices::XZ] = local.faceAlignedStress13;

        alignAlongDipAndStrikeKernel.initialStress = stress.data();
        std::array<real, 6> rotatedStress{};
        alignAlongDipAndStrikeKernel.rotatedStress = rotatedStress.data();
        alignAlongDipAndStrikeKernel.execute();

        switch (slipRateOutputType) {
        case seissol::initializer::parameters::SlipRateOutputType::TractionsAndFailure: {
          this->computeSlipRate(
              local, rotatedUpdatedStress, rotatedStress, tangent1, tangent2, strike, dip);
          break;
        }
        case seissol::initializer::parameters::SlipRateOutputType::VelocityDifference: {
          seissol::dr::output::ReceiverOutput::computeSlipRate(
              local, tangent1, tangent2, strike, dip);
          break;
        }
        }

        adjustRotatedUpdatedStress(rotatedUpdatedStress, rotatedStress);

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
          const auto* rt = getCellData<DynamicRupture::RuptureTime>(local);
          ruptureTime(level, i) = rt[local.gpIndex];
        }

        auto& normalVelocity = std::get<VariableID::NormalVelocity>(outputData->vars);
        if (normalVelocity.isActive) {
          normalVelocity(level, i) = local.faultNormalVelocity;
        }

        auto& accumulatedSlip = std::get<VariableID::AccumulatedSlip>(outputData->vars);
        if (accumulatedSlip.isActive) {
          const auto* slip = getCellData<DynamicRupture::AccumulatedSlipMagnitude>(local);
          accumulatedSlip(level, i) = slip[local.gpIndex];
        }

        auto& totalTractions = std::get<VariableID::TotalTractions>(outputData->vars);
        if (totalTractions.isActive) {
          std::array<real, tensor::initialStress::size()> unrotatedInitStress{};
          std::array<real, tensor::rotatedStress::size()> rotatedInitStress{};
          for (std::size_t stressVar = 0; stressVar < unrotatedInitStress.size(); ++stressVar) {
            unrotatedInitStress[stressVar] = initialStress[stressVar];
          }
          alignAlongDipAndStrikeKernel.initialStress = unrotatedInitStress.data();
          alignAlongDipAndStrikeKernel.rotatedStress = rotatedInitStress.data();
          alignAlongDipAndStrikeKernel.execute();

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
          const auto* peakSR = getCellData<DynamicRupture::PeakSlipRate>(local);
          peakSlipsRate(level, i) = peakSR[local.gpIndex];
        }

        auto& dynamicStressTime = std::get<VariableID::DynamicStressTime>(outputData->vars);
        if (dynamicStressTime.isActive) {
          const auto* dynStressTime = getCellData<DynamicRupture::DynStressTime>(local);
          dynamicStressTime(level, i) = dynStressTime[local.gpIndex];
        }

        auto& slipVectors = std::get<VariableID::Slip>(outputData->vars);
        if (slipVectors.isActive && outPoint.quadraturePointFrame.has_value()) {
          // the slip is along the tangents of the quadrature point it is read off
          const auto& there = outPoint.quadraturePointFrame.value();
          const auto* slip1 = getCellData<DynamicRupture::Slip1>(local);
          const auto* slip2 = getCellData<DynamicRupture::Slip2>(local);
          slipVectors(DirectionID::Strike, level, i) =
              MeshTools::dot(there.tangent1, strike) * slip1[local.gpIndex] +
              MeshTools::dot(there.tangent2, strike) * slip2[local.gpIndex];
          slipVectors(DirectionID::Dip, level, i) =
              MeshTools::dot(there.tangent1, dip) * slip1[local.gpIndex] +
              MeshTools::dot(there.tangent2, dip) * slip2[local.gpIndex];
        } else if (slipVectors.isActive) {
          CoordinateT crossProduct = {0.0, 0.0, 0.0};
          MeshTools::cross(strike, tangent1, crossProduct);

          const double cos1t = MeshTools::dot(strike, tangent1);
          const double scalarProd = MeshTools::dot(crossProduct, normal);

          // Note: cos1t**2 can be greater than 1.0 because of rounding errors -> min
          double sin1t = std::sqrt(1.0 - std::min(1.0, cos1t * cos1t));
          sin1t = (scalarProd > 0) ? sin1t : -sin1t;

          const auto* slip1 = getCellData<DynamicRupture::Slip1>(local);
          const auto* slip2 = getCellData<DynamicRupture::Slip2>(local);

          slipVectors(DirectionID::Strike, level, i) =
              cos1t * slip1[local.gpIndex] - sin1t * slip2[local.gpIndex];

          slipVectors(DirectionID::Dip, level, i) =
              sin1t * slip1[local.gpIndex] + cos1t * slip2[local.gpIndex];
        }
        this->outputSpecifics(outputData, local, level, i);
      }
    }
  };

  callRuntime.enqueueLoop(outputData->topology.faceCount(), handler);

  if (outputType == seissol::initializer::parameters::OutputType::AtPickpoint) {
    outputData->cachedTime[outputData->currentCacheLevel] = time;
    outputData->currentCacheLevel += 1;
  }
}

void ReceiverOutput::computeLocalStresses(LocalInfo& local) {
  auto diff = [&local](int i) {
    return local.faceAlignedValuesMinus[i] - local.faceAlignedValuesPlus[i];
  };

  // named positively: the matrices below are only filled for the materials that go through the
  // general branch of initializeDynamicRuptureMatrices, and reading them for anything else would
  // reconstruct the Godunov state from zeros
  if constexpr (model::MaterialT::Type == model::MaterialType::Anisotropic ||
                model::MaterialT::Type == model::MaterialType::Poroelastic) {
    // Anisotropy couples the fault-normal and the two tangential directions, poroelasticity adds
    // the fluid pressure as a fourth interface variable. In both cases the Godunov state has to be
    // reconstructed with the full matrix -- exactly as
    // common::precomputeStressFromQInterpolated does it for the solver:
    //
    //   T*   = eta * (Y+ T+ + Y- T- + (v- - v+))
    //   v*_+ = v+ + Y+ (T* - T+)
    const auto& impedanceMatrices =
        ((local.layer->var<DynamicRupture::ImpedanceMatrices>())[local.ltsId]);

    const auto* __restrict impedance = impedanceMatrices.impedance.at(local.gpIndex);
    const auto* __restrict impedanceNeig = impedanceMatrices.impedanceNeig.at(local.gpIndex);
    const auto* __restrict eta = impedanceMatrices.eta.at(local.gpIndex);
    const auto* __restrict lateral = impedanceMatrices.lateralStress.at(local.gpIndex);

    constexpr std::size_t Count =
        model::MaterialT::Type == model::MaterialType::Poroelastic ? 4 : 3;
    constexpr auto StressIndices = []() {
      if constexpr (Count == 4) {
        return std::array<int, 4>{
            QuantityIndices::XX, QuantityIndices::XY, QuantityIndices::XZ, QuantityIndices::FP};
      } else {
        return std::array<int, 3>{QuantityIndices::XX, QuantityIndices::XY, QuantityIndices::XZ};
      }
    }();
    constexpr auto VelocityIndices = []() {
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
        admittedPlus[j] += impedance[k * Count + j] * local.faceAlignedValuesPlus[StressIndices[k]];
        admittedMinus[j] +=
            impedanceNeig[k * Count + j] * local.faceAlignedValuesMinus[StressIndices[k]];
      }
    }

    std::array<real, Count> traction{};
    for (std::size_t k = 0; k < Count; ++k) {
      const real rhs = diff(VelocityIndices[k]) + admittedPlus[k] + admittedMinus[k];
      for (std::size_t j = 0; j < Count; ++j) {
        traction[j] += eta[k * Count + j] * rhs;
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
      normalVelocity += impedance[k * Count + 0] * tractionDiff[k];
      for (std::size_t j = 0; j < 3; ++j) {
        lateralStress[j] += lateral[k * 3 + j] * tractionDiff[k];
      }
    }
    local.faultNormalVelocity = normalVelocity;

    // the stress components which are not part of the fault-normal Riemann problem
    local.faceAlignedStress22 = local.faceAlignedValuesPlus[QuantityIndices::YY] + lateralStress[0];
    local.faceAlignedStress33 = local.faceAlignedValuesPlus[QuantityIndices::ZZ] + lateralStress[1];
    local.faceAlignedStress23 = local.faceAlignedValuesPlus[QuantityIndices::YZ] + lateralStress[2];
  } else {
    const auto& impAndEta = ((local.layer->var<DynamicRupture::ImpAndEta>())[local.ltsId]);
    const auto zp = impAndEta.zp(local.gpIndex);
    const auto zs = impAndEta.zs(local.gpIndex);
    const auto zpNeig = impAndEta.zpNeig(local.gpIndex);
    const auto zsNeig = impAndEta.zsNeig(local.gpIndex);
    const real normalDivisor = 1.0 / (zpNeig + zp);
    const real shearDivisor = 1.0 / (zsNeig + zs);

    local.faceAlignedStress12 =
        local.faceAlignedValuesPlus[QuantityIndices::XY] +
        ((diff(QuantityIndices::XY) + zsNeig * diff(QuantityIndices::V)) * zs) * shearDivisor;

    local.faceAlignedStress13 =
        local.faceAlignedValuesPlus[QuantityIndices::XZ] +
        ((diff(QuantityIndices::XZ) + zsNeig * diff(QuantityIndices::W)) * zs) * shearDivisor;

    local.transientNormalTraction =
        local.faceAlignedValuesPlus[QuantityIndices::XX] +
        ((diff(QuantityIndices::XX) + zpNeig * diff(QuantityIndices::U)) * zp) * normalDivisor;

    local.faultNormalVelocity =
        local.faceAlignedValuesPlus[QuantityIndices::U] +
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::XX]) *
            impAndEta.invZp(local.gpIndex);

    // lambda / (lambda + 2 mu) of the plus side, at this point of the face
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

void ReceiverOutput::updateLocalTractions(LocalInfo& local, real strength, real strengthSlope) {
  const auto component1 = local.iniTraction1 + local.faceAlignedStress12;
  const auto component2 = local.iniTraction2 + local.faceAlignedStress13;
  const auto tracEla = misc::magnitude(component1, component2);

  if constexpr (model::MaterialT::Type == model::MaterialType::Anisotropic) {
    // the very solve the friction laws run, so the reconstruction cannot drift away from it: with
    // an anisotropic impedance the slip is not parallel to the trial traction, and the strength
    // follows the fault-normal traction, which follows the slip rate
    const auto& impAndEta = ((local.layer->var<DynamicRupture::ImpAndEta>())[local.ltsId]);
    const auto& impedanceMatrices =
        ((local.layer->var<DynamicRupture::ImpedanceMatrices>())[local.ltsId]);

    const auto solution = friction_law::common::solveSlipRate(impAndEta,
                                                              impedanceMatrices,
                                                              local.gpIndex,
                                                              component1,
                                                              component2,
                                                              tracEla,
                                                              strength,
                                                              strengthSlope);

    local.slipRateTangent1 = solution.slipRate * solution.direction1;
    local.slipRateTangent2 = solution.slipRate * solution.direction2;

    const auto [tractionUpdate1, tractionUpdate2] =
        friction_law::common::matmulEta(impAndEta,
                                        impedanceMatrices,
                                        local.gpIndex,
                                        local.slipRateTangent1,
                                        local.slipRateTangent2);
    const auto normalUpdate = friction_law::common::matmulEtaNormal(impAndEta,
                                                                    impedanceMatrices,
                                                                    local.gpIndex,
                                                                    local.slipRateTangent1,
                                                                    local.slipRateTangent2);

    local.updatedTraction1 = local.faceAlignedStress12 - tractionUpdate1;
    local.updatedTraction2 = local.faceAlignedStress13 - tractionUpdate2;
    local.transientNormalTraction -= normalUpdate;

    // computeLocalStresses maps the traction of the Riemann problem to the velocity of the Godunov
    // state through the first row of Y+. The friction solve moves that traction, and with an
    // anisotropic admittance the two shear components move the fault-normal velocity as well.
    constexpr std::size_t Count = tensor::Zplus::Shape[0];
    const auto* __restrict impedance = impedanceMatrices.impedance.at(local.gpIndex);
    local.faultNormalVelocity -= impedance[0 * Count + 0] * normalUpdate +
                                 impedance[1 * Count + 0] * tractionUpdate1 +
                                 impedance[2 * Count + 0] * tractionUpdate2;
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

void ReceiverOutput::projectOntoStrikeAndDip(LocalInfo& local,
                                             real alongTangent1,
                                             real alongTangent2,
                                             const std::array<double, 3>& tangent1,
                                             const std::array<double, 3>& tangent2,
                                             const std::array<double, 3>& strike,
                                             const std::array<double, 3>& dip) {
  local.slipRateStrike = static_cast<real>(0.0);
  local.slipRateDip = static_cast<real>(0.0);

  for (size_t i = 0; i < 3; ++i) {
    const real component = alongTangent1 * tangent1[i] + alongTangent2 * tangent2[i];
    local.slipRateStrike += component * strike[i];
    local.slipRateDip += component * dip[i];
  }
}

void ReceiverOutput::computeSlipRate(
    LocalInfo& local,
    [[maybe_unused]] const std::array<real, 6>& rotatedUpdatedStress,
    [[maybe_unused]] const std::array<real, 6>& rotatedStress,
    [[maybe_unused]] const std::array<double, 3>& tangent1,
    [[maybe_unused]] const std::array<double, 3>& tangent2,
    [[maybe_unused]] const std::array<double, 3>& strike,
    [[maybe_unused]] const std::array<double, 3>& dip) {

  if constexpr (model::MaterialT::Type == model::MaterialType::Anisotropic) {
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
    const auto& impAndEta = ((local.layer->var<DynamicRupture::ImpAndEta>())[local.ltsId]);
    local.slipRateStrike =
        -impAndEta.invEtaS(local.gpIndex) *
        (rotatedUpdatedStress[QuantityIndices::XY] - rotatedStress[QuantityIndices::XY]);
    local.slipRateDip =
        -impAndEta.invEtaS(local.gpIndex) *
        (rotatedUpdatedStress[QuantityIndices::XZ] - rotatedStress[QuantityIndices::XZ]);
  }
}

void ReceiverOutput::computeSlipRate(LocalInfo& local,
                                     const std::array<double, 3>& tangent1,
                                     const std::array<double, 3>& tangent2,
                                     const std::array<double, 3>& strike,
                                     const std::array<double, 3>& dip) {
  local.slipRateStrike = static_cast<real>(0.0);
  local.slipRateDip = static_cast<real>(0.0);

  for (size_t i = 0; i < 3; ++i) {
    const real factorMinus = (local.faceAlignedValuesMinus[QuantityIndices::V] * tangent1[i] +
                              local.faceAlignedValuesMinus[QuantityIndices::W] * tangent2[i]);

    const real factorPlus = (local.faceAlignedValuesPlus[QuantityIndices::V] * tangent1[i] +
                             local.faceAlignedValuesPlus[QuantityIndices::W] * tangent2[i]);

    local.slipRateStrike += (factorMinus - factorPlus) * strike[i];
    local.slipRateDip += (factorMinus - factorPlus) * dip[i];
  }
}

real ReceiverOutput::computeRuptureVelocity(const Eigen::Matrix<real, 2, 2>& jacobiT2d,
                                            const LocalInfo& local) {
  const auto* ruptureTime = getCellData<DynamicRupture::RuptureTime>(local);
  real ruptureVelocity = 0.0;

  bool needsUpdate{true};
  for (size_t point = 0; point < misc::NumBoundaryGaussPoints; ++point) {
    if (ruptureTime[point * multisim::NumSimulations + local.fusedIndex] == 0.0) {
      needsUpdate = false;
    }
  }

  if (needsUpdate) {
    constexpr int NumPoly = ConvergenceOrder - 1;
    constexpr int NumDegFr2d = (NumPoly + 1) * (NumPoly + 2) / 2;
    std::array<double, NumDegFr2d> projectedRT{};
    projectedRT.fill(0.0);

    std::array<double, static_cast<std::size_t>(2 * NumDegFr2d)> phiAtPoint{};
    phiAtPoint.fill(0.0);

    const auto chiTau2dPoints = init::quadpoints::view::create(init::quadpoints::Values);
    const auto weights = init::quadweights::view::create(init::quadweights::Values);

    const auto* rt = getCellData<DynamicRupture::RuptureTime>(local);
    for (size_t jBndGP = 0; jBndGP < misc::NumBoundaryGaussPoints; ++jBndGP) {
      const real chi = seissol::multisim::multisimTranspose(chiTau2dPoints, jBndGP, 0);
      const real tau = seissol::multisim::multisimTranspose(chiTau2dPoints, jBndGP, 1);

      basisFunction::face::evaluatePolynomials(phiAtPoint.data(), chi, tau, NumPoly);

      for (size_t d = 0; d < NumDegFr2d; ++d) {
        projectedRT[d] += weights(jBndGP) *
                          rt[jBndGP * multisim::NumSimulations + local.fusedIndex] * phiAtPoint[d];
      }
    }
    // the integrals against the face basis, times the inverse of its mass matrix
    const auto m2inv = seissol::init::M2inv::view::create(seissol::init::M2inv::Values);
    const auto integrals = projectedRT;
    for (size_t d = 0; d < NumDegFr2d; ++d) {
      double projected = 0.0;
      for (size_t e = 0; e < NumDegFr2d; ++e) {
        if (m2inv.isInRange(d, e)) {
          projected += m2inv(d, e) * integrals[e];
        }
      }
      projectedRT[d] = projected;
    }

    const real chi =
        seissol::multisim::multisimTranspose(chiTau2dPoints, local.nearestInternalGpIndex, 0);
    const real tau =
        seissol::multisim::multisimTranspose(chiTau2dPoints, local.nearestInternalGpIndex, 1);
    basisFunction::face::evaluateGradPolynomials(phiAtPoint.data(), chi, tau, NumPoly);

    real dTdChi{0.0};
    real dTdTau{0.0};
    for (size_t d = 0; d < NumDegFr2d; ++d) {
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

} // namespace seissol::dr::output
