// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_

#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Helper.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/ReadParameters.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"

namespace seissol {

inline auto allocationModeDR() {
  using namespace seissol::initializer;
  if constexpr (!isDeviceOn()) {
    return AllocationMode::HostOnly;
  } else {
    const auto modeMaybeCompress = useDeviceL2Compress() ? AllocationMode::HostDeviceCompress
                                                         : AllocationMode::HostDeviceSplit;
    return useUSM() ? AllocationMode::HostDeviceUnified : modeMaybeCompress;
  }
}

// NOTE: for the sake of GPU performance, make sure that NumPaddedPoints is always last.

struct DynamicRupture {
  public:
  DynamicRupture() = default;
  /// the stress sources of a face: every configured nucleation, then the initial state
  std::size_t stressSourceCount{1};
  explicit DynamicRupture(const initializer::parameters::DRParameters* parameters)
      : stressSourceCount(dr::stressSourceCount(*parameters)) {}

  virtual ~DynamicRupture() = default;
  struct TimeDofsPlus : public initializer::Variable<real*> {};
  /// What the solver needs of the material of either side, for whoever turns
  /// a state into what a face reads. Resolved where the degrees of freedom
  /// are, because that is where both sides of a face are known.
  struct SolverLocalDataPlus
      : public initializer::Variable<const typename model::MaterialT::Solver::LocalData*> {};
  struct SolverLocalDataMinus
      : public initializer::Variable<const typename model::MaterialT::Solver::LocalData*> {};
  struct TimeDofsMinus : public initializer::Variable<real*> {};
  struct TimeDerivativePlus : public initializer::Variable<real*> {};
  struct TimeDerivativeMinus : public initializer::Variable<real*> {};
  struct TimeDerivativePlusDevice : public initializer::Variable<real*> {};
  struct TimeDerivativeMinusDevice : public initializer::Variable<real*> {};
  struct ImposedStatePlus : public initializer::Variable<real[tensor::QInterpolated::size()]> {};
  struct ImposedStateMinus : public initializer::Variable<real[tensor::QInterpolated::size()]> {};
  struct GodunovData : public initializer::Variable<DRGodunovData> {};
  struct FluxSolverPlus : public initializer::Variable<real[tensor::fluxSolver::size()]> {};
  struct FluxSolverMinus : public initializer::Variable<real[tensor::fluxSolver::size()]> {};
  struct FaceInformation : public initializer::Variable<DRFaceInformation> {};
  struct WaveSpeedsPlus : public initializer::Variable<model::IsotropicWaveSpeeds> {};
  struct WaveSpeedsMinus : public initializer::Variable<model::IsotropicWaveSpeeds> {};
  struct DREnergyOutputVar : public initializer::Variable<DREnergyOutput> {};

  struct ImpAndEta : public initializer::Variable<seissol::dr::ImpedancesAndEta> {};
  struct ImpedanceMatrices : public initializer::Variable<seissol::dr::ImpedanceMatrices> {};
  struct NodalImpedanceParams
      : public initializer::Variable<seissol::dr::NodalImpedanceParameters> {};
  // size padded for vectorization
  // CS = coordinate system
  /// the stress of every source of this face, the initial state first; see dr::stressSourceCount
  struct StressSourceInFaultCS : public initializer::Variable<real[6][dr::misc::NumPaddedPoints]> {
  };
  // will be always zero, if not using poroelasticity
  struct StressSourcePressure : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  /// the onset of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceOnset : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  /// the rise time of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceRiseTime : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct Mu : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct AccumulatedSlipMagnitude : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {
  };
  // slip at given fault node along local direction 1
  struct Slip1 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  // slip at given fault node along local direction 2
  struct Slip2 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct SlipRateMagnitude : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  // slip rate at given fault node along local direction 1
  struct SlipRate1 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  // slip rate at given fault node along local direction 2
  struct SlipRate2 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct RuptureTime : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct DynStressTime : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct RuptureTimePending : public initializer::Variable<bool[dr::misc::NumPaddedPoints]> {};
  struct DynStressTimePending : public initializer::Variable<bool[dr::misc::NumPaddedPoints]> {};
  struct PeakSlipRate : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct Traction1 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct Traction2 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct QInterpolatedPlus
      : public initializer::Variable<real[ConvergenceOrder][tensor::QInterpolated::size()]> {};
  struct QInterpolatedMinus
      : public initializer::Variable<real[ConvergenceOrder][tensor::QInterpolated::size()]> {};

  struct IdofsPlusOnDevice : public initializer::Scratchpad<real> {};
  struct IdofsMinusOnDevice : public initializer::Scratchpad<real> {};

  struct DynrupVarmap : public initializer::GenericVarmap {};

  using Storage = initializer::Storage<DynrupVarmap>;
  using Layer = initializer::Layer<DynrupVarmap>;
  using Ref = initializer::Layer<DynrupVarmap>::CellRef;
  using Backmap = initializer::StorageBackmap<1>;

  virtual void addTo(Storage& storage) {
    using namespace seissol::initializer;
    const auto mask = LayerMask(Ghost);
    storage.add<TimeDofsPlus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<SolverLocalDataPlus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<SolverLocalDataMinus>(mask, Alignment, AllocationMode::HostOnly, true);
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
    if constexpr (seissol::dr::NodalImpedance) {
      storage.add<NodalImpedanceParams>(mask, Alignment, allocationModeDR(), true);
    }
    storage.add<ImpedanceMatrices>(mask, Alignment, allocationModeDR(), true);
    storage.add<RuptureTime>(mask, Alignment, allocationModeDR());

    // NOTE: the number of stress sources per face is passed here.
    storage.add<StressSourceInFaultCS>(
        mask, Alignment, allocationModeDR(), true, stressSourceCount);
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

  virtual void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                           Storage& storage) const {
    manager.registerData<Mu>("mu", storage);
    manager.registerData<SlipRate1>("slipRate1", storage);
    manager.registerData<SlipRate2>("slipRate2", storage);
    manager.registerData<AccumulatedSlipMagnitude>("accumulatedSlipMagnitude", storage);
    manager.registerData<Slip1>("slip1", storage);
    manager.registerData<Slip2>("slip2", storage);
    manager.registerData<PeakSlipRate>("peakSlipRate", storage);
    manager.registerData<RuptureTime>("ruptureTime", storage);
    manager.registerData<RuptureTimePending>("ruptureTimePending", storage);
    manager.registerData<DynStressTime>("dynStressTime", storage);
    manager.registerData<DynStressTimePending>("dynStressTimePending", storage);
    manager.registerData<DREnergyOutputVar>("drEnergyOutput", storage);
  }
};

struct LTSLinearSlipWeakening : public DynamicRupture {
  struct DC : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct MuS : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct MuD : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct Cohesion : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct ForcedRuptureTime : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  explicit LTSLinearSlipWeakening(const initializer::parameters::DRParameters* parameters)
      : DynamicRupture(parameters) {}

  void addTo(Storage& storage) override {
    DynamicRupture::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<DC>(mask, Alignment, allocationModeDR(), true);
    storage.add<MuS>(mask, Alignment, allocationModeDR(), true);
    storage.add<MuD>(mask, Alignment, allocationModeDR(), true);
    storage.add<Cohesion>(mask, Alignment, allocationModeDR(), true);
    storage.add<ForcedRuptureTime>(mask, Alignment, allocationModeDR(), true);
  }
};

struct LTSLinearSlipWeakeningBimaterial : public LTSLinearSlipWeakening {
  struct RegularizedStrength : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  explicit LTSLinearSlipWeakeningBimaterial(const initializer::parameters::DRParameters* parameters)
      : LTSLinearSlipWeakening(parameters) {}

  void addTo(Storage& storage) override {
    LTSLinearSlipWeakening::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<RegularizedStrength>(mask, Alignment, allocationModeDR());
  }

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override {
    LTSLinearSlipWeakening::registerCheckpointVariables(manager, storage);
    manager.registerData<RegularizedStrength>("regularizedStrength", storage);
  }
};

struct LTSRateAndState : public DynamicRupture {
  struct RsA : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct RsSl0 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct StateVariable : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct RsF0 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct RsMuW : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct RsB : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct ConvergenceInner : public initializer::Variable<bool[dr::misc::NumPaddedPoints]> {};
  struct ConvergenceOuter : public initializer::Variable<bool[dr::misc::NumPaddedPoints]> {};

  explicit LTSRateAndState(const initializer::parameters::DRParameters* parameters)
      : DynamicRupture(parameters) {}

  void addTo(Storage& storage) override {
    DynamicRupture::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<RsA>(mask, Alignment, allocationModeDR(), true);
    storage.add<RsSl0>(mask, Alignment, allocationModeDR(), true);
    storage.add<StateVariable>(mask, Alignment, allocationModeDR());
    storage.add<RsF0>(mask, Alignment, allocationModeDR(), true);
    storage.add<RsMuW>(mask, Alignment, allocationModeDR(), true);
    storage.add<RsB>(mask, Alignment, allocationModeDR(), true);
    storage.add<ConvergenceInner>(mask, Alignment, allocationModeDR());
    storage.add<ConvergenceOuter>(mask, Alignment, allocationModeDR());
  }

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override {
    DynamicRupture::registerCheckpointVariables(manager, storage);
    manager.registerData<StateVariable>("stateVariable", storage);
    manager.registerData<ConvergenceInner>("convergenceInner", storage);
    manager.registerData<ConvergenceOuter>("convergenceOuter", storage);
  }
};

struct LTSRateAndStateFastVelocityWeakening : public LTSRateAndState {
  struct RsSrW : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  explicit LTSRateAndStateFastVelocityWeakening(
      const initializer::parameters::DRParameters* parameters)
      : LTSRateAndState(parameters) {}

  void addTo(Storage& storage) override {
    LTSRateAndState::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<RsSrW>(mask, Alignment, allocationModeDR(), true);
  }
};

struct LTSThermalPressurization {
  struct Temperature : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct Pressure : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct Theta : public initializer::Variable<
                     real[seissol::dr::misc::NumTpGridPoints][dr::misc::NumPaddedPoints]> {};
  struct Sigma : public initializer::Variable<
                     real[seissol::dr::misc::NumTpGridPoints][dr::misc::NumPaddedPoints]> {};
  struct HalfWidthShearZone : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct HydraulicDiffusivity : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  void addTo(DynamicRupture::Storage& storage) {
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<Temperature>(mask, Alignment, allocationModeDR());
    storage.add<Pressure>(mask, Alignment, allocationModeDR());
    storage.add<Theta>(mask, Alignment, allocationModeDR());
    storage.add<Sigma>(mask, Alignment, allocationModeDR());
    storage.add<HalfWidthShearZone>(mask, Alignment, allocationModeDR(), true);
    storage.add<HydraulicDiffusivity>(mask, Alignment, allocationModeDR(), true);
  }

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   DynamicRupture::Storage& storage) const {
    manager.registerData<Temperature>("temperature", storage);
    manager.registerData<Pressure>("pressure", storage);
    manager.registerData<Theta>("theta", storage);
    manager.registerData<Sigma>("sigma", storage);
  }
};

struct LTSRateAndStateThermalPressurization : public LTSRateAndState,
                                              public LTSThermalPressurization {
  explicit LTSRateAndStateThermalPressurization(
      const initializer::parameters::DRParameters* parameters)
      : LTSRateAndState(parameters) {}

  void addTo(Storage& storage) override {
    LTSRateAndState::addTo(storage);
    LTSThermalPressurization::addTo(storage);
  }

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override {
    LTSRateAndState::registerCheckpointVariables(manager, storage);
    LTSThermalPressurization::registerCheckpointVariables(manager, storage);
  }
};

struct LTSRateAndStateThermalPressurizationFastVelocityWeakening
    : public LTSRateAndStateFastVelocityWeakening,
      public LTSThermalPressurization {
  explicit LTSRateAndStateThermalPressurizationFastVelocityWeakening(
      const initializer::parameters::DRParameters* parameters)
      : LTSRateAndStateFastVelocityWeakening(parameters) {}

  void addTo(Storage& storage) override {
    LTSRateAndStateFastVelocityWeakening::addTo(storage);
    LTSThermalPressurization::addTo(storage);
  }

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override {
    LTSRateAndStateFastVelocityWeakening::registerCheckpointVariables(manager, storage);
    LTSThermalPressurization::registerCheckpointVariables(manager, storage);
  }
};

struct LTSImposedSlipRates : public DynamicRupture {
  struct ImposedSlipDirection1 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct ImposedSlipDirection2 : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct OnsetTime : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  explicit LTSImposedSlipRates(const initializer::parameters::DRParameters* parameters)
      : DynamicRupture(parameters) {}

  void addTo(Storage& storage) override {
    DynamicRupture::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<ImposedSlipDirection1>(mask, Alignment, allocationModeDR(), true);
    storage.add<ImposedSlipDirection2>(mask, Alignment, allocationModeDR(), true);
    storage.add<OnsetTime>(mask, Alignment, allocationModeDR(), true);
  }
};

struct LTSImposedSlipRatesYoffe : public LTSImposedSlipRates {
  struct TauS : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};
  struct TauR : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  explicit LTSImposedSlipRatesYoffe(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}

  void addTo(Storage& storage) override {
    LTSImposedSlipRates::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<TauS>(mask, Alignment, allocationModeDR(), true);
    storage.add<TauR>(mask, Alignment, allocationModeDR(), true);
  }
};

struct LTSImposedSlipRatesGaussian : public LTSImposedSlipRates {
  struct RiseTime : public initializer::Variable<real[dr::misc::NumPaddedPoints]> {};

  explicit LTSImposedSlipRatesGaussian(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}

  void addTo(Storage& storage) override {
    LTSImposedSlipRates::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<RiseTime>(mask, Alignment, allocationModeDR(), true);
  }
};

struct LTSImposedSlipRatesDelta : public LTSImposedSlipRates {
  explicit LTSImposedSlipRatesDelta(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_
