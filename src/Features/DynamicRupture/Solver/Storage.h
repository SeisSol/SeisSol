// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Parallel/Helper.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"
#include "WavePropagation/Solver/Solver.h"

#include <array>
#include <type_traits>

namespace seissol {

inline auto allocationModeDR() {
  using namespace seissol::initializer;
  if constexpr (!isDeviceOn()) {
    return AllocationMode::HostOnly;
  } else {
    // pinned on the host, so that the copies of the data for the outputs do not block (see
    // HostSnapshot)
    const auto modeMaybeCompress = useDeviceL2Compress() ? AllocationMode::HostDeviceCompressPinned
                                                         : AllocationMode::HostDeviceSplitPinned;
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

  // The data of a fault face are held in the reals and the layout of the configuration of its
  // layer.
  template <typename Cfg>
  using PointReals = Real<Cfg>[dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using PointFlags = bool[dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using PointStresses = Real<Cfg>[6][dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using QInterpolatedArray = Real<Cfg>[tensor::QInterpolated<Cfg>::size()];
  template <typename Cfg>
  using QInterpolatedTimeArray =
      Real<Cfg>[Cfg::ConvergenceOrder][tensor::QInterpolated<Cfg>::size()];
  /// the lift of a side (see kernels::FaultFluxLayout)
  template <typename Cfg>
  using FluxSolverArray = Real<Cfg>[kernels::FaultFluxLayout<Cfg>::Size];
  /// what the solver of a side keeps of the material of its cell (SolverOf<Cfg>::LocalData), where
  /// a cell transports more than its state (kernels::TransportsMoreThanState); nothing elsewhere
  struct NoSideLocalData {};
  template <typename Cfg>
  using SideLocalData = std::conditional_t<kernels::TransportsMoreThanState<Cfg>,
                                           typename kernels::SolverOf<Cfg>::LocalData,
                                           NoSideLocalData>;

  // What the cells of the two sides hold is in the reals and the layout of their own configurations
  // (DRFaceInformation::sideConfigs), so the pointers to it carry no type.
  struct TimeDofsPlus : public initializer::Variable<void*> {};
  struct TimeDofsMinus : public initializer::Variable<void*> {};
  /// what the solver of either side keeps of the material of its cell, where the elementwise output
  /// forms what the cell transports from its state with it (see SideLocalData); kept for both
  /// sides, so that a fault across a rank boundary reads the material of the far side as well. Of a
  /// side in another configuration, FaultSides holds it.
  struct SideLocalDataPlus : public initializer::VariantVariable<SideLocalData> {};
  struct SideLocalDataMinus : public initializer::VariantVariable<SideLocalData> {};
  /// the traces of the time derivatives of a side on the face, in the parametrisation of the side
  /// (LTS::FaceBuffers)
  struct TimeDerivativePlus : public initializer::Variable<void*> {};
  struct TimeDerivativeMinus : public initializer::Variable<void*> {};
  struct TimeDerivativePlusDevice : public initializer::Variable<void*> {};
  struct TimeDerivativeMinusDevice : public initializer::Variable<void*> {};
  /// where the plus and the minus side are in the storage of FaultSides: the null position for a
  /// side in the configuration of the face, and for a ghost cell of which FaultSides holds nothing
  struct OtherSides : public initializer::Variable<std::array<initializer::StoragePosition, 2>> {};
  struct ImposedStatePlus : public initializer::VariantVariable<QInterpolatedArray> {};
  struct ImposedStateMinus : public initializer::VariantVariable<QInterpolatedArray> {};
  struct GodunovData : public initializer::VariantVariable<DRGodunovData> {};
  struct FluxSolverPlus : public initializer::VariantVariable<FluxSolverArray> {};
  struct FluxSolverMinus : public initializer::VariantVariable<FluxSolverArray> {};
  struct FaceInformation : public initializer::Variable<DRFaceInformation> {};
  struct WaveSpeedsPlus : public initializer::VariantVariable<seissol::dr::WaveSpeeds> {};
  struct WaveSpeedsMinus : public initializer::VariantVariable<seissol::dr::WaveSpeeds> {};
  struct DREnergyOutputVar : public initializer::VariantVariable<DREnergyOutput> {};

  struct ImpAndEta : public initializer::VariantVariable<seissol::dr::ImpedancesAndEta> {};
  struct ImpedanceMatrices : public initializer::VariantVariable<seissol::dr::ImpedanceMatrices> {};
  /// what the impedance of a point needs from the material of the two sides, where it belongs to
  /// the point and the timestep (dr::NodalImpedance)
  struct NodalImpedanceParams
      : public initializer::VariantVariable<seissol::dr::NodalImpedanceParameters> {};
  /// the background stress of a damaged side of a face that is not damaged itself, which the
  /// initial stress of the face takes in
  struct SideBackground : public initializer::VariantVariable<seissol::dr::SideBackground> {};
  // size padded for vectorization
  // CS = coordinate system
  /// the stress of every source of this face, the initial state first; see dr::stressSourceCount
  struct StressSourceInFaultCS : public initializer::VariantVariable<PointStresses> {};
  // will be always zero, if not using poroelasticity
  struct StressSourcePressure : public initializer::VariantVariable<PointReals> {};
  /// the onset of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceOnset : public initializer::VariantVariable<PointReals> {};
  /// the rise time of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceRiseTime : public initializer::VariantVariable<PointReals> {};
  struct Mu : public initializer::VariantVariable<PointReals> {};
  struct AccumulatedSlipMagnitude : public initializer::VariantVariable<PointReals> {};
  // slip at given fault node along local direction 1
  struct Slip1 : public initializer::VariantVariable<PointReals> {};
  // slip at given fault node along local direction 2
  struct Slip2 : public initializer::VariantVariable<PointReals> {};
  struct SlipRateMagnitude : public initializer::VariantVariable<PointReals> {};
  // slip rate at given fault node along local direction 1
  struct SlipRate1 : public initializer::VariantVariable<PointReals> {};
  // slip rate at given fault node along local direction 2
  struct SlipRate2 : public initializer::VariantVariable<PointReals> {};
  struct RuptureTime : public initializer::VariantVariable<PointReals> {};
  struct DynStressTime : public initializer::VariantVariable<PointReals> {};
  struct RuptureTimePending : public initializer::VariantVariable<PointFlags> {};
  struct DynStressTimePending : public initializer::VariantVariable<PointFlags> {};
  struct PeakSlipRate : public initializer::VariantVariable<PointReals> {};
  struct Traction1 : public initializer::VariantVariable<PointReals> {};
  struct Traction2 : public initializer::VariantVariable<PointReals> {};
  struct QInterpolatedPlus : public initializer::VariantVariable<QInterpolatedTimeArray> {};
  struct QInterpolatedMinus : public initializer::VariantVariable<QInterpolatedTimeArray> {};

  /// where the trace of each side at one point in time is formed on the device, by a kernel that
  /// needs it apart: two per face
  struct TracesOnDevice : public initializer::VariantScratchpad<Real> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;
  template <typename Cfg>
  using Ref = initializer::CellRef<Cfg>;
  using Backmap = initializer::StorageBackmap<1>;

  virtual void addTo(Storage& storage) {
    using namespace seissol::initializer;
    const auto mask = LayerMask(Ghost);
    // a face of a fault is the face of its plus side (see Faces)
    Faces::addTo(storage);
    storage.add<TimeDofsPlus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<TimeDofsMinus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<SideLocalDataPlus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<SideLocalDataMinus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<TimeDerivativePlus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<TimeDerivativeMinus>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<TimeDerivativePlusDevice>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<TimeDerivativeMinusDevice>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<OtherSides>(mask, Alignment, AllocationMode::HostOnly, true);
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
    storage.add<NodalImpedanceParams>(mask, Alignment, allocationModeDR(), true);
    storage.add<SideBackground>(mask, Alignment, AllocationMode::HostOnly, true);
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
      storage.add<TracesOnDevice>(LayerMask(), Alignment, AllocationMode::DeviceOnly);
    }
  }

  virtual void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                           Storage& storage) const {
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
  }
};

/**
 * The sides of the faces of the faults whose cell computes in another configuration than the face
 * (see dr::faultConfig), in a storage of their own: as faces of these cells (see Faces), each in
 * the layer and the configuration of its cell, a cell of this rank. A side holds what the cell
 * applies of the face (LTS::DRMapping) in its own reals and layout: the state the face imposes on
 * it, which the face converts after every step (see kernels::FaultConfigBoundary), and the lift.
 *
 * Of a cell that transports more than its state, i.e. a damaged solid, the face also needs what
 * follows from the material of the cell. So a side whose cell is a ghost cell is here as well then,
 * in the copy layer of its time cluster, for LocalData and RestTrace alone.
 */
struct FaultSides {
  template <typename Cfg>
  using TraceArray = Real<Cfg>[kernels::SolverOf<Cfg>::FaceTraceSize];
  struct NoTrace {};
  template <typename Cfg>
  using RestTraceArray =
      std::conditional_t<kernels::TransportsMoreThanState<Cfg>, TraceArray<Cfg>, NoTrace>;

  struct SideInformation : public initializer::Variable<FaultSideInformation> {};
  /// the trace that the cell wrote on the face, integrated over the step as the friction law
  /// integrates: with its points in time and their weights
  struct IntegratedTrace : public initializer::VariantVariable<TraceArray> {};
  struct ImposedState : public initializer::VariantVariable<DynamicRupture::QInterpolatedArray> {};
  struct FluxSolver : public initializer::VariantVariable<DynamicRupture::FluxSolverArray> {};
  /// the rotation into the coordinates of the fault, at the points of the configuration of the cell
  struct GodunovData : public initializer::VariantVariable<DRGodunovData> {};
  struct Absorption : public initializer::VariantVariable<seissol::dr::FaultAbsorption> {};
  /// what the solver of the cell keeps of its material, as DynamicRupture::SideLocalDataPlus
  struct LocalData : public initializer::VariantVariable<DynamicRupture::SideLocalData> {};
  /// what the cell writes on the face per unit of time as long as nothing moves (see
  /// initializer::backgroundTrace()): the trace of the background stress of a damaged solid
  struct RestTrace : public initializer::VariantVariable<RestTraceArray> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;

  /// Registers the variables of the sides in `storage`, on the host: the faults between two
  /// configurations have no kernels for a device.
  static void addTo(Storage& storage) {
    using namespace seissol::initializer;
    const auto mask = LayerMask(Ghost);
    Faces::addTo(storage);
    storage.add<SideInformation>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<IntegratedTrace>(mask, Alignment, AllocationMode::HostOnly);
    storage.add<ImposedState>(mask, PagesizeHeap, AllocationMode::HostOnly);
    storage.add<FluxSolver>(mask, Alignment, AllocationMode::HostOnly);
    storage.add<GodunovData>(mask, Alignment, AllocationMode::HostOnly);
    storage.add<Absorption>(mask, Alignment, AllocationMode::HostOnly);
    storage.add<LocalData>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<RestTrace>(mask, Alignment, AllocationMode::HostOnly, true);
  }
};

struct LTSLinearSlipWeakening : public DynamicRupture {
  struct DC : public initializer::VariantVariable<PointReals> {};
  struct MuS : public initializer::VariantVariable<PointReals> {};
  struct MuD : public initializer::VariantVariable<PointReals> {};
  struct Cohesion : public initializer::VariantVariable<PointReals> {};
  struct ForcedRuptureTime : public initializer::VariantVariable<PointReals> {};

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
  struct RegularizedStrength : public initializer::VariantVariable<PointReals> {};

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
  struct RsA : public initializer::VariantVariable<PointReals> {};
  struct RsSl0 : public initializer::VariantVariable<PointReals> {};
  struct StateVariable : public initializer::VariantVariable<PointReals> {};
  struct RsF0 : public initializer::VariantVariable<PointReals> {};
  struct RsMuW : public initializer::VariantVariable<PointReals> {};
  struct RsB : public initializer::VariantVariable<PointReals> {};
  struct ConvergenceInner : public initializer::VariantVariable<PointFlags> {};
  struct ConvergenceOuter : public initializer::VariantVariable<PointFlags> {};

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
  struct RsSrW : public initializer::VariantVariable<PointReals> {};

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
  public:
  LTSThermalPressurization() = default;
  explicit LTSThermalPressurization(const initializer::parameters::DRParameters* parameters)
      : tpGridPointCount(parameters->tpGridPoints) {}

  /// the wavenumber grid the pressurization is integrated on; see dr::misc::DefaultTpGridPoints
  std::size_t tpGridPointCount{dr::misc::DefaultTpGridPoints};

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  struct Temperature : public initializer::VariantVariable<PointReals> {};
  struct Pressure : public initializer::VariantVariable<PointReals> {};
  /// one spectral coefficient of a face, per point; the grid points share one array, indexed by
  /// ltsFace * tpGridPointCount + tpGridPoint
  struct Theta : public initializer::VariantVariable<PointReals> {};
  struct Sigma : public initializer::VariantVariable<PointReals> {};
  struct HalfWidthShearZone : public initializer::VariantVariable<PointReals> {};
  struct HydraulicDiffusivity : public initializer::VariantVariable<PointReals> {};

  void addTo(DynamicRupture::Storage& storage) const {
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<Temperature>(mask, Alignment, allocationModeDR());
    storage.add<Pressure>(mask, Alignment, allocationModeDR());
    storage.add<Theta>(mask, Alignment, allocationModeDR(), false, tpGridPointCount);
    storage.add<Sigma>(mask, Alignment, allocationModeDR(), false, tpGridPointCount);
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
      : LTSRateAndState(parameters), LTSThermalPressurization(parameters) {}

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
      : LTSRateAndStateFastVelocityWeakening(parameters), LTSThermalPressurization(parameters) {}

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
  struct ImposedSlipDirection1 : public initializer::VariantVariable<PointReals> {};
  struct ImposedSlipDirection2 : public initializer::VariantVariable<PointReals> {};
  struct OnsetTime : public initializer::VariantVariable<PointReals> {};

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
  struct TauS : public initializer::VariantVariable<PointReals> {};
  struct TauR : public initializer::VariantVariable<PointReals> {};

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
  struct RiseTime : public initializer::VariantVariable<PointReals> {};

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
