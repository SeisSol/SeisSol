// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "Storage.h"

#include "Alignment.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/Layer.h"

namespace seissol {

void DynamicRupture::addTo(Storage& storage) {
  using namespace seissol::initializer;
  const auto mask = LayerMask(Ghost);
  // a face of a fault is the face of its plus side (see Faces)
  Faces::addTo(storage);
  storage.add<TimeDofsPlus>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<TimeDofsMinus>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<TimeDerivativePlus>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<TimeDerivativeMinus>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<TimeDerivativePlusDevice>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<TimeDerivativeMinusDevice>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<ImposedStatePlus>(mask, PagesizeHeap, allocationModeDR());
  storage.add<ImposedStateMinus>(mask, PagesizeHeap, allocationModeDR());
  storage.add<GodunovData>(mask, Alignment, allocationModeDR());
  storage.add<FluxSolverPlus>(mask, Alignment, allocationModeDR());
  storage.add<FluxSolverMinus>(mask, Alignment, allocationModeDR());
  storage.add<FaceInformation>(mask, Alignment, AllocationMode::HostOnly, true);
  storage.add<WaveSpeedsPlus>(mask, Alignment, allocationModeDR(), true);
  storage.add<WaveSpeedsMinus>(mask, Alignment, allocationModeDR(), true);
  storage.add<DREnergyOutputVar>(mask, Alignment, allocationModeDR());
  storage.add<ImpAndEta>(mask, Alignment, allocationModeDR(), true);
  storage.add<ImpedanceMatrices>(mask, Alignment, allocationModeDR(), true);
  storage.add<Skin>(mask, Alignment, allocationModeDR(), true);
  if (hasRoughnessDrag) {
    storage.add<DragStiffness>(mask, Alignment, allocationModeDR(), true);
    storage.add<DragLimit>(mask, Alignment, allocationModeDR(), true);
  }
  if (hasOpening) {
    storage.add<TensileStrength>(mask, Alignment, allocationModeDR(), true);
    storage.add<BondDistance>(mask, Alignment, allocationModeDR(), true);
    storage.add<GapPressureLoss>(mask, Alignment, allocationModeDR(), true);
    storage.add<GapPressureLossWidth>(mask, Alignment, allocationModeDR(), true);
    storage.add<Gap>(mask, Alignment, allocationModeDR());
    storage.add<Opening>(mask, Alignment, allocationModeDR());
    storage.add<OpeningRate>(mask, Alignment, allocationModeDR());
    storage.add<OpeningEnergy>(mask, Alignment, allocationModeDR());
  }
  storage.add<RuptureTime>(mask, Alignment, allocationModeDR());

  // NOTE: the number of stress sources per face is passed here.
  storage.add<StressSourceInFaultCS>(mask, Alignment, allocationModeDR(), true, stressSourceCount);
  storage.add<StressSourcePressure>(mask, Alignment, allocationModeDR(), true, stressSourceCount);
  storage.add<StressSourceOnset>(mask, Alignment, allocationModeDR(), true, stressSourceCount);
  storage.add<StressSourceRiseTime>(mask, Alignment, allocationModeDR(), true, stressSourceCount);

  storage.add<RuptureTimePending>(mask, Alignment, allocationModeDR());
  storage.add<DynStressTime>(mask, Alignment, allocationModeDR());
  storage.add<DynStressTimePending>(mask, Alignment, allocationModeDR());
  storage.add<Mu>(mask, Alignment, allocationModeDR());
  storage.add<AccumulatedSlipMagnitude>(mask, Alignment, allocationModeDR());
  storage.add<Slip1>(mask, Alignment, allocationModeDR());
  storage.add<Slip2>(mask, Alignment, allocationModeDR());
  storage.add<SlipRateMagnitude>(mask, Alignment, allocationModeDR());
  storage.add<SlipRate1>(mask, Alignment, allocationModeDR());
  storage.add<SlipRate2>(mask, Alignment, allocationModeDR());
  storage.add<PeakSlipRate>(mask, Alignment, allocationModeDR());
  storage.add<Traction1>(mask, Alignment, allocationModeDR());
  storage.add<Traction2>(mask, Alignment, allocationModeDR());
  storage.add<QInterpolatedPlus>(mask, Alignment, allocationModeDR());
  storage.add<QInterpolatedMinus>(mask, Alignment, allocationModeDR());

  if constexpr (isDeviceOn()) {
    storage.add<IdofsPlusOnDevice>(LayerMask(), Alignment, AllocationMode::DeviceOnly);
    storage.add<IdofsMinusOnDevice>(LayerMask(), Alignment, AllocationMode::DeviceOnly);
  }
}

void DynamicRupture::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager, Storage& storage) const {
  manager.registerData<Mu>("mu", storage);
  manager.registerData<SlipRate1>("slipRate1", storage);
  manager.registerData<SlipRate2>("slipRate2", storage);
  // the slip rate the rupture time of the first sub-step after a restart is interpolated from
  manager.registerData<SlipRateMagnitude>("slipRateMagnitude", storage);
  manager.registerData<AccumulatedSlipMagnitude>("accumulatedSlipMagnitude", storage);
  manager.registerData<Slip1>("slip1", storage);
  manager.registerData<Slip2>("slip2", storage);
  manager.registerData<PeakSlipRate>("peakSlipRate", storage);
  manager.registerData<RuptureTime>("ruptureTime", storage);
  manager.registerData<RuptureTimePending>("ruptureTimePending", storage);
  manager.registerData<DynStressTime>("dynStressTime", storage);
  manager.registerData<DynStressTimePending>("dynStressTimePending", storage);
  manager.registerData<DREnergyOutputVar>("drEnergyOutput", storage);
  if (hasOpening) {
    manager.registerData<Gap>("gap", storage);
    manager.registerData<Opening>("opening", storage);
    manager.registerData<OpeningRate>("openingRate", storage);
    manager.registerData<OpeningEnergy>("openingEnergy", storage);
  }
}

void LTSLinearSlipWeakening::addTo(Storage& storage) {
  DynamicRupture::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<DC>(mask, Alignment, allocationModeDR(), true);
  storage.add<MuS>(mask, Alignment, allocationModeDR(), true);
  storage.add<MuD>(mask, Alignment, allocationModeDR(), true);
  storage.add<Cohesion>(mask, Alignment, allocationModeDR(), true);
  storage.add<ForcedRuptureTime>(mask, Alignment, allocationModeDR(), true);
}

void LTSLinearSlipWeakeningBimaterial::addTo(Storage& storage) {
  LTSLinearSlipWeakening::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<RegularizedStrength>(mask, Alignment, allocationModeDR());
}

void LTSLinearSlipWeakeningBimaterial::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager, Storage& storage) const {
  LTSLinearSlipWeakening::registerCheckpointVariables(manager, storage);
  manager.registerData<RegularizedStrength>("regularizedStrength", storage);
}

void LTSRateAndState::addTo(Storage& storage) {
  DynamicRupture::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<RsA>(mask, Alignment, allocationModeDR(), true);
  storage.add<RsSl0>(mask, Alignment, allocationModeDR(), true);
  storage.add<StateVariable>(mask, Alignment, allocationModeDR());
  storage.add<RsF0>(mask, Alignment, allocationModeDR(), true);
  storage.add<RsMuW>(mask, Alignment, allocationModeDR(), true);
  storage.add<RsB>(mask, Alignment, allocationModeDR(), true);
  storage.add<UnconvergedSlipRates>(mask, Alignment, allocationModeDR());
  storage.add<UnconvergedStates>(mask, Alignment, allocationModeDR());
}

void LTSRateAndState::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager, Storage& storage) const {
  DynamicRupture::registerCheckpointVariables(manager, storage);
  manager.registerData<StateVariable>("stateVariable", storage);
  manager.registerData<UnconvergedSlipRates>("unconvergedSlipRates", storage);
  manager.registerData<UnconvergedStates>("unconvergedStates", storage);
}

void LTSRateAndStateFastVelocityWeakening::addTo(Storage& storage) {
  LTSRateAndState::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<RsSrW>(mask, Alignment, allocationModeDR(), true);
}

void LTSThermalPressurization::addTo(DynamicRupture::Storage& storage) const {
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<Temperature>(mask, Alignment, allocationModeDR());
  storage.add<Pressure>(mask, Alignment, allocationModeDR());
  storage.add<Theta>(mask, Alignment, allocationModeDR(), false, tpGridPointCount);
  storage.add<PressureSpectrum>(mask, Alignment, allocationModeDR(), false, tpGridPointCount);
  storage.add<HalfWidthShearZone>(mask, Alignment, allocationModeDR(), true);
  storage.add<HydraulicDiffusivity>(mask, Alignment, allocationModeDR(), true);
}

void LTSThermalPressurization::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager, DynamicRupture::Storage& storage) const {
  manager.registerData<Temperature>("temperature", storage);
  manager.registerData<Pressure>("pressure", storage);
  manager.registerData<Theta>("theta", storage);
  manager.registerData<PressureSpectrum>("pressureSpectrum", storage);
}

void LTSNonlinearDamping::addTo(DynamicRupture::Storage& storage) {
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<DampingStress>(mask, Alignment, allocationModeDR(), true);
  storage.add<DampingSlipRate>(mask, Alignment, allocationModeDR(), true);
}

void LTSRegularizedNormalStress::addTo(DynamicRupture::Storage& storage) {
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<NormalStress>(mask, Alignment, allocationModeDR());
}

void LTSRegularizedNormalStress::registerCheckpointVariables(
    io::instance::checkpoint::CheckpointManager& manager, DynamicRupture::Storage& storage) {
  manager.registerData<NormalStress>("regularizedNormalStress", storage);
}

void LTSViscousFlow::addTo(DynamicRupture::Storage& storage) {
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<Stress>(mask, Alignment, allocationModeDR(), true);
  storage.add<InverseExponent>(mask, Alignment, allocationModeDR(), true);
}

void LTSDilatancy::addTo(DynamicRupture::Storage& storage) {
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<Porosity>(mask, Alignment, allocationModeDR());
  storage.add<Coefficient>(mask, Alignment, allocationModeDR(), true);
  storage.add<SlipScale>(mask, Alignment, allocationModeDR(), true);
}

void LTSDilatancy::registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                               DynamicRupture::Storage& storage) {
  manager.registerData<Porosity>("porosity", storage);
}

void LTSDrainage::addTo(DynamicRupture::Storage& storage) {
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<Pressure>(mask, Alignment, allocationModeDR());
  storage.add<DrainageTime>(mask, Alignment, allocationModeDR(), true);
}

void LTSDrainage::registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                              DynamicRupture::Storage& storage) {
  manager.registerData<Pressure>("drainedPressure", storage);
}

void LTSImposedSlipRates::addTo(Storage& storage) {
  DynamicRupture::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<ImposedSlipDirection1>(mask, Alignment, allocationModeDR(), true);
  storage.add<ImposedSlipDirection2>(mask, Alignment, allocationModeDR(), true);
  storage.add<OnsetTime>(mask, Alignment, allocationModeDR(), true);
}

void LTSImposedSlipRatesYoffe::addTo(Storage& storage) {
  LTSImposedSlipRates::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<TauS>(mask, Alignment, allocationModeDR(), true);
  storage.add<TauR>(mask, Alignment, allocationModeDR(), true);
}

void LTSImposedSlipRatesGaussian::addTo(Storage& storage) {
  LTSImposedSlipRates::addTo(storage);
  const auto mask = initializer::LayerMask(Ghost);
  storage.add<RiseTime>(mask, Alignment, allocationModeDR(), true);
}

} // namespace seissol
