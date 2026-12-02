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
#include <memory>
#include <vector>

using namespace seissol::dr::misc::quantity_indices;

namespace {
/// The stresses of one node as the friction solve reads them. Where the impedance belongs to the
/// node, they carry it, and the solve takes it from there. A template, so that the base it fills
/// is looked up once the stresses are put in, and not before: they have that base only where the
/// impedance belongs to the node.
template <typename StressesT>
StressesT stressesOfNode([[maybe_unused]] const seissol::dr::NodalImpedanceT& impedance) {
  StressesT stresses{};
  if constexpr (seissol::dr::NodalImpedance) {
    static_cast<seissol::dr::NodalImpedanceT&>(stresses) = impedance;
  }
  return stresses;
}
} // namespace

namespace seissol::dr::output {
void ReceiverOutput::setLtsData(LTS::Storage& userWpStorage,
                                LTS::Backmap& userWpBackmap,
                                DynamicRupture::Storage& userDrStorage) {
  wpStorage_ = &userWpStorage;
  wpBackmap_ = &userWpBackmap;
  drStorage_ = &userDrStorage;
}

void ReceiverOutput::getDofs(const real*(&derivatives), std::size_t meshId) {
  const auto position = wpBackmap_->get(meshId);
  auto& layer = wpStorage_->layer(position.color);
  // get DOFs from 0th derivatives
  assert(
      layer.var<LTS::CellInformation>()[position.cell].ltsSetup.hasBuffer(BufferType::Derivatives));

  derivatives = layer.var<LTS::Derivatives>()[position.cell];
}

const typename model::MaterialT::Solver::LocalData&
    ReceiverOutput::solverLocalData(std::size_t meshId) {
  const auto position = wpBackmap_->get(meshId);
  return wpStorage_->layer(position.color).var<LTS::SolverLocalData>()[position.cell];
}

void ReceiverOutput::getNeighborDofs(const real*(&derivatives),
                                     std::size_t meshId,
                                     std::size_t side) {
  const auto position = wpBackmap_->get(meshId);
  auto& layer = wpStorage_->layer(position.color);

  derivatives = layer.var<LTS::FaceNeighbors>()[position.cell][side];
  assert(derivatives != nullptr);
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

  const auto timeCoeffs = kernels::timePoint(indt, dt);
  auto integrateCoeffs = kernels::timeIntegrate(0, indt, dt);
  // the friction solve advances in the sub intervals of the time quadrature; the stored friction
  // state belongs to the last of them
  const auto frictionTime = seissol::dr::friction_law::FrictionSolver::computeDeltaT(
      seissol::quadrature::ShiftedGaussLegendre(ConvergenceOrder, 0, dt).first);

  for (auto& coeff : integrateCoeffs.state) {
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
    // What a fault reads of a cell is what the cell transports, and the time
    // kernel writes that much. Sized by what is written, not by the state.
    alignas(Alignment) real dofsPlus[tensor::I::size()]{};
    alignas(Alignment) real dofsMinus[tensor::I::size()]{};

    alignas(Alignment) real faceAlignedValuesPlus[tensor::QAtFacePoint::size()]{};
    alignas(Alignment) real faceAlignedValuesMinus[tensor::QAtFacePoint::size()]{};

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

    if (outputType == initializer::parameters::OutputType::Elementwise) {
      // The corrected degrees of freedom of the two cells, in the layout a
      // face reads. A copy wherever the two coincide, and where they do not
      // this is what supplies the quantities that are functions of the state
      // -- the stress above all -- without running a timestep for them.
      // Each side with its own material, which is kept for every cell and
      // not only for the ones this rank integrates -- so a fault across a
      // rank boundary reads the far side's constitutive law rather than a
      // stand-in.
      timeKernel_.stateToTransport(
          local.layer->var<DynamicRupture::TimeDofsPlus>()[local.ltsId],
          *local.layer->var<DynamicRupture::SolverLocalDataPlus>()[local.ltsId],
          dofsPlus);
      timeKernel_.stateToTransport(
          local.layer->var<DynamicRupture::TimeDofsMinus>()[local.ltsId],
          *local.layer->var<DynamicRupture::SolverLocalDataMinus>()[local.ltsId],
          dofsMinus);
    } else {
      // only interpolate for the on-fault receivers
      const real* stePlus = nullptr;
      const real* steMinus = nullptr;

      if constexpr (isDeviceOn()) {
        stePlus = outputData->deviceDataCollector->get(outFace.deviceDataPlus);
        steMinus = outputData->deviceDataCollector->get(outFace.deviceDataMinus);
      } else {
        getDofs(stePlus, faultInfo.element.value());
        if (faultInfo.neighborElement.hasValue()) {
          getDofs(steMinus, faultInfo.neighborElement.value());
        } else {
          getNeighborDofs(steMinus, faultInfo.element.value(), faultInfo.side);
        }
      }

      timeKernel_.evaluate(timeCoeffs, stePlus, dofsPlus);
      timeKernel_.evaluate(timeCoeffs, steMinus, dofsMinus);
    }

    // the rotations and the interpolation frame are properties of the face, so both kernels are
    // configured once here and only fed with per-point basis functions below
    const auto& normal = outFace.faultDirections.faceNormal;
    const auto& tangent1 = outFace.faultDirections.tangent1;
    const auto& tangent2 = outFace.faultDirections.tangent2;
    const auto& strike = outFace.faultDirections.strike;
    const auto& dip = outFace.faultDirections.dip;
    const auto& jacobiT2d = outFace.jacobianT2d;

    const auto sourceCount = stressSourceCount(*drParameters_);
    const auto* stressSources = local.layer->var<DynamicRupture::StressSourceInFaultCS>();
    const auto* stressSourceOnset = local.layer->var<DynamicRupture::StressSourceOnset>();
    const auto* stressSourceRiseTime = local.layer->var<DynamicRupture::StressSourceRiseTime>();

    seissol::dynamicRupture::kernel::evaluateFaceAlignedDOFSAtPoint kernel;
    kernel.TinvT = outFace.glbToFaceAlignedData.data();

    seissol::dynamicRupture::kernel::rotateInitStress alignAlongDipAndStrikeKernel;
    alignAlongDipAndStrikeKernel.stressRotationMatrix = outFace.stressGlbToDipStrikeAligned.data();
    alignAlongDipAndStrikeKernel.reducedFaceAlignedMatrix = outFace.stressFaceAlignedToGlb.data();

    for (const auto pointId : topology.pointsOf(faceId)) {
      const auto& outPoint = topology.points[pointId];

      kernel.I = dofsPlus;
      kernel.basisFunctionsAtPoint = outPoint.basisFunctions.plusSide.data();
      kernel.QAtFacePoint = faceAlignedValuesPlus;
      kernel.execute();

      kernel.I = dofsMinus;
      kernel.basisFunctionsAtPoint = outPoint.basisFunctions.minusSide.data();
      kernel.QAtFacePoint = faceAlignedValuesMinus;
      kernel.execute();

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

        // the whole tensor, since the total traction output rotates it
        const auto initialStress = stressAtTime(&stressSources[local.ltsId * sourceCount],
                                                &stressSourceRiseTime[local.ltsId * sourceCount],
                                                &stressSourceOnset[local.ltsId * sourceCount],
                                                sourceCount,
                                                static_cast<std::uint32_t>(local.gpIndex),
                                                static_cast<real>(local.time));

        local.iniTraction1 = initialStress[misc::voigt::XY];
        local.iniTraction2 = initialStress[misc::voigt::XZ];
        local.iniNormalTraction = initialStress[misc::voigt::XX];
        local.fluidPressure = this->computeFluidPressure(local);

        for (size_t j = 0;
             j < tensor::QAtFacePoint::Shape[seissol::multisim::BasisFunctionDimension];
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
        updatedStress[misc::voigt::XX] = local.transientNormalTraction;
        updatedStress[misc::voigt::YY] = local.faceAlignedStress22;
        updatedStress[misc::voigt::ZZ] = local.faceAlignedStress33;
        updatedStress[misc::voigt::XY] = local.updatedTraction1;
        updatedStress[misc::voigt::YZ] = local.faceAlignedStress23;
        updatedStress[misc::voigt::XZ] = local.updatedTraction2;

        alignAlongDipAndStrikeKernel.initialStress = updatedStress.data();
        std::array<real, 6> rotatedUpdatedStress{};
        alignAlongDipAndStrikeKernel.rotatedStress = rotatedUpdatedStress.data();
        alignAlongDipAndStrikeKernel.execute();

        std::array<real, 6> stress{};
        stress[misc::voigt::XX] = local.transientNormalTraction;
        stress[misc::voigt::YY] = local.faceAlignedStress22;
        stress[misc::voigt::ZZ] = local.faceAlignedStress33;
        stress[misc::voigt::XY] = local.faceAlignedStress12;
        stress[misc::voigt::YZ] = local.faceAlignedStress23;
        stress[misc::voigt::XZ] = local.faceAlignedStress13;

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
          transientTractions(DirectionID::Strike, level, i) = rotatedUpdatedStress[misc::voigt::XY];
          transientTractions(DirectionID::Dip, level, i) = rotatedUpdatedStress[misc::voigt::XZ];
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
              rotatedUpdatedStress[misc::voigt::XY] + rotatedInitStress[misc::voigt::XY];
          totalTractions(DirectionID::Dip, level, i) =
              rotatedUpdatedStress[misc::voigt::XZ] + rotatedInitStress[misc::voigt::XZ];
          totalTractions(DirectionID::Normal, level, i) = local.transientNormalTraction -
                                                          local.fluidPressure +
                                                          rotatedInitStress[misc::voigt::XX];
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
        if (slipVectors.isActive) {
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

NodalImpedanceT ReceiverOutput::nodalImpedanceAt(const LocalInfo& local) {
  NodalImpedanceT impedance{};
  if constexpr (!NodalImpedance) {
    // Only a material whose moduli follow the state has an impedance per
    // node; for every other one it belongs to the face, and the callers ask
    // the face instead of coming here.
    return impedance;
  } else {
    const auto& params = (local.layer->var<DynamicRupture::NodalImpedanceParams>())[local.ltsId];
    const auto gather = [](const auto& values, real* into) {
      into[0] = values[QuantityIndices::EXX];
      into[1] = values[QuantityIndices::EYY];
      into[2] = values[QuantityIndices::EZZ];
      into[3] = values[QuantityIndices::EXY];
      into[4] = values[QuantityIndices::EYZ];
      into[5] = values[QuantityIndices::EXZ];
    };
    real strainPlus[6];
    real strainMinus[6];
    gather(local.faceAlignedValuesPlus, strainPlus);
    gather(local.faceAlignedValuesMinus, strainMinus);
    nodalAdmittance(params,
                    local.faceAlignedValuesPlus[QuantityIndices::ALPHA],
                    local.faceAlignedValuesPlus[QuantityIndices::BREAKAGE],
                    strainPlus,
                    local.faceAlignedValuesMinus[QuantityIndices::ALPHA],
                    local.faceAlignedValuesMinus[QuantityIndices::BREAKAGE],
                    strainMinus,
                    impedance.admittance,
                    impedance.admittanceNeig,
                    impedance.eta,
                    impedance.lateralStress);
    return impedance;
  }
}

void ReceiverOutput::computeLocalStresses(LocalInfo& local) {
  auto diff = [&local](int i) {
    return local.faceAlignedValuesMinus[i] - local.faceAlignedValuesPlus[i];
  };

  // named positively: the face matrices below are only filled for the materials that go through the
  // general branch of initializeDynamicRuptureMatrices, and reading them for anything else would
  // reconstruct the Godunov state from zeros. Where the impedance belongs to the node, the matrices
  // are formed below instead.
  if constexpr (model::MaterialT::Type == model::MaterialType::Anisotropic ||
                model::MaterialT::Type == model::MaterialType::Poroelastic || NodalImpedance) {
    // Anisotropy and the tangent of a damaged stress couple the fault-normal and the two tangential
    // directions, poroelasticity adds the fluid pressure as a fourth interface variable. In each
    // case the Godunov state has to be reconstructed with the full matrix -- exactly as
    // common::precomputeStressFromQInterpolated does it for the solver:
    //
    //   T*   = eta * (Y+ T+ + Y- T- + (v- - v+))
    //   v*_+ = v+ + Y+ (T* - T+)
    const auto& impedanceMatrices =
        ((local.layer->var<DynamicRupture::ImpedanceMatrices>())[local.ltsId]);

    constexpr std::size_t Count =
        model::MaterialT::Type == model::MaterialType::Poroelastic ? 4 : 3;
    constexpr auto StressIndices = []() {
      if constexpr (Count == 4) {
        return std::array<int, 4>{
            QuantityIndices::N, QuantityIndices::T1, QuantityIndices::T2, QuantityIndices::FP};
      } else {
        return std::array<int, 3>{QuantityIndices::N, QuantityIndices::T1, QuantityIndices::T2};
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

    // Where the moduli follow the state the matrices belong to this point, and
    // they are formed here the way the friction solve forms them at a node.
    // Where they belong to the face they were assembled once, and are wider
    // than three by three wherever the interface carries a fluid column.
    [[maybe_unused]] NodalImpedanceT nodal{};
    if constexpr (NodalImpedance) {
      nodal = nodalImpedanceAt(local);
    }
    const auto* __restrict admittance =
        NodalImpedance ? nodal.admittance : impedanceMatrices.impedance;
    const auto* __restrict admittanceNeig =
        NodalImpedance ? nodal.admittanceNeig : impedanceMatrices.impedanceNeig;
    const auto* __restrict etaMatrix = NodalImpedance ? nodal.eta : impedanceMatrices.eta;
    const auto* __restrict lateralMap =
        NodalImpedance ? nodal.lateralStress : impedanceMatrices.lateralStress;

    // Y+ T+ and Y- T-; the matrices are dense and column major, so [col * Count + row]
    std::array<real, Count> admittedPlus{};
    std::array<real, Count> admittedMinus{};
    for (std::size_t k = 0; k < Count; ++k) {
      for (std::size_t j = 0; j < Count; ++j) {
        admittedPlus[j] +=
            admittance[k * Count + j] * local.faceAlignedValuesPlus[StressIndices[k]];
        admittedMinus[j] +=
            admittanceNeig[k * Count + j] * local.faceAlignedValuesMinus[StressIndices[k]];
      }
    }

    std::array<real, Count> traction{};
    for (std::size_t k = 0; k < Count; ++k) {
      const real rhs = diff(VelocityIndices[k]) + admittedPlus[k] + admittedMinus[k];
      for (std::size_t j = 0; j < Count; ++j) {
        traction[j] += etaMatrix[k * Count + j] * rhs;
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
      normalVelocity += admittance[k * Count + 0] * tractionDiff[k];
      for (std::size_t j = 0; j < 3; ++j) {
        lateralStress[j] += lateralMap[k * 3 + j] * tractionDiff[k];
      }
    }
    local.faultNormalVelocity = normalVelocity;

    // the stress components which are not part of the fault-normal Riemann problem
    local.faceAlignedStress22 =
        local.faceAlignedValuesPlus[QuantityIndices::SYY] + lateralStress[0];
    local.faceAlignedStress33 =
        local.faceAlignedValuesPlus[QuantityIndices::SZZ] + lateralStress[1];
    local.faceAlignedStress23 =
        local.faceAlignedValuesPlus[QuantityIndices::SYZ] + lateralStress[2];
  } else {
    // An isotropic material whose moduli do not follow the state: the
    // impedance belongs to the face, and these are its four numbers.
    const auto& impedance = (local.layer->var<DynamicRupture::ImpAndEta>())[local.ltsId];
    const real normalDivisor = impedance.invZp + impedance.invZpNeig;
    const real shearDivisor = impedance.invZs + impedance.invZsNeig;

    // The Riemann problem of the face, written with the inverse impedances so
    // that it is the same expression the precomputation solves.
    const real etaS = 1.0 / shearDivisor;
    const real etaP = 1.0 / normalDivisor;

    local.faceAlignedStress12 =
        local.faceAlignedValuesPlus[QuantityIndices::T1] +
        etaS * (impedance.invZs * diff(QuantityIndices::T1) + diff(QuantityIndices::V)) -
        etaS * impedance.invZs * diff(QuantityIndices::T1) +
        etaS * (diff(QuantityIndices::T1) * impedance.invZs);

    local.faceAlignedStress13 =
        local.faceAlignedValuesPlus[QuantityIndices::T2] +
        etaS * (impedance.invZs * diff(QuantityIndices::T2) + diff(QuantityIndices::W));

    local.transientNormalTraction =
        local.faceAlignedValuesPlus[QuantityIndices::N] +
        etaP * (impedance.invZp * diff(QuantityIndices::N) + diff(QuantityIndices::U));

    local.faultNormalVelocity =
        local.faceAlignedValuesPlus[QuantityIndices::U] +
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::N]) *
            impedance.invZp;

    real missingSigmaValues =
        (local.transientNormalTraction - local.faceAlignedValuesPlus[QuantityIndices::N]);
    missingSigmaValues *= (1.0 - 2.0 * std::pow(local.waveSpeedsPlus->sWaveVelocity /
                                                    local.waveSpeedsPlus->pWaveVelocity,
                                                2));

    local.faceAlignedStress22 =
        local.faceAlignedValuesPlus[QuantityIndices::SYY] + missingSigmaValues;
    local.faceAlignedStress33 =
        local.faceAlignedValuesPlus[QuantityIndices::SZZ] + missingSigmaValues;
    local.faceAlignedStress23 = local.faceAlignedValuesPlus[QuantityIndices::SYZ];
  }
}

void ReceiverOutput::updateLocalTractions(LocalInfo& local, real strength, real strengthSlope) {
  const auto component1 = local.iniTraction1 + local.faceAlignedStress12;
  const auto component2 = local.iniTraction2 + local.faceAlignedStress13;
  const auto tracEla = misc::magnitude(component1, component2);

  if constexpr (CoupledImpedance) {
    // the very solve the friction laws run, so the reconstruction cannot drift away from it: where
    // the impedance couples the modes of a face the slip is not parallel to the trial traction, and
    // the strength follows the fault-normal traction, which follows the slip rate
    const auto& impAndEta = ((local.layer->var<DynamicRupture::ImpAndEta>())[local.ltsId]);
    const auto& impedanceMatrices =
        ((local.layer->var<DynamicRupture::ImpedanceMatrices>())[local.ltsId]);

    // Where the impedance belongs to the node it is formed here, as computeLocalStresses formed it,
    // and the solve reads it from the stresses of the node, as on the device.
    [[maybe_unused]] NodalImpedanceT nodal{};
    if constexpr (NodalImpedance) {
      nodal = nodalImpedanceAt(local);
    }
    const auto faultStresses = stressesOfNode<FaultStresses<Executor::Device>>(nodal);

    const auto solution = friction_law::common::solveSlipRate(impAndEta,
                                                              impedanceMatrices,
                                                              faultStresses,
                                                              0,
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
                                        faultStresses,
                                        0,
                                        local.slipRateTangent1,
                                        local.slipRateTangent2);
    const auto normalUpdate = friction_law::common::matmulEtaNormal(impAndEta,
                                                                    impedanceMatrices,
                                                                    faultStresses,
                                                                    0,
                                                                    local.slipRateTangent1,
                                                                    local.slipRateTangent2);

    local.updatedTraction1 = local.faceAlignedStress12 - tractionUpdate1;
    local.updatedTraction2 = local.faceAlignedStress13 - tractionUpdate2;
    local.transientNormalTraction -= normalUpdate;

    // computeLocalStresses maps the traction of the Riemann problem to the velocity of the Godunov
    // state through the first row of Y+. The friction solve moves that traction, and with a coupled
    // admittance the two shear components move the fault-normal velocity as well.
    constexpr std::size_t Count = tensor::Zplus::Shape[0];
    const auto* __restrict admittance =
        NodalImpedance ? nodal.admittance : impedanceMatrices.impedance;
    local.faultNormalVelocity -= admittance[0 * Count + 0] * normalUpdate +
                                 admittance[1 * Count + 0] * tractionUpdate1 +
                                 admittance[2 * Count + 0] * tractionUpdate2;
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

  if constexpr (CoupledImpedance) {
    // updateLocalTractions resolves the slip direction along with the magnitude, so all that is
    // left is the rotation onto strike and dip. Recovering the slip rate from the traction
    // difference instead would have to invert the full eta, fault-normal row included, since the
    // shear slip also changes the normal traction -- and in the frame of the face, which the
    // rotated stresses have left.
    projectOntoStrikeAndDip(
        local, local.slipRateTangent1, local.slipRateTangent2, tangent1, tangent2, strike, dip);
  } else {
    // the shear block of eta is a multiple of the identity for every material with an isotropic
    // frame -- poroelasticity included, where the fluid column does not reach the shear rows --
    // so a scalar is exact and the order of scaling and rotation does not matter
    const auto invEtaS = (local.layer->var<DynamicRupture::ImpAndEta>())[local.ltsId].invEtaS;
    local.slipRateStrike =
        -invEtaS * (rotatedUpdatedStress[misc::voigt::XY] - rotatedStress[misc::voigt::XY]);
    local.slipRateDip =
        -invEtaS * (rotatedUpdatedStress[misc::voigt::XZ] - rotatedStress[misc::voigt::XZ]);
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

      basisFunction::tri_dubiner::evaluatePolynomials(phiAtPoint.data(), chi, tau, NumPoly);

      for (size_t d = 0; d < NumDegFr2d; ++d) {
        projectedRT[d] += weights(jBndGP) *
                          rt[jBndGP * multisim::NumSimulations + local.fusedIndex] * phiAtPoint[d];
      }
    }
    const auto m2inv = seissol::init::M2inv::view::create(seissol::init::M2inv::Values);
    for (size_t d = 0; d < NumDegFr2d; ++d) {
      projectedRT[d] *= m2inv(d, d);
    }

    const real chi =
        seissol::multisim::multisimTranspose(chiTau2dPoints, local.nearestInternalGpIndex, 0);
    const real tau =
        seissol::multisim::multisimTranspose(chiTau2dPoints, local.nearestInternalGpIndex, 1);
    basisFunction::tri_dubiner::evaluateGradPolynomials(phiAtPoint.data(), chi, tau, NumPoly);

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
