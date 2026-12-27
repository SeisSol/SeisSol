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
#include <cstdint>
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

/// The variables that every friction law keeps for the faces of the faults, in a storage with the
/// layers of that of the cells (see Faces); a law with more variables derives from it. addTo()
/// registers them, registerCheckpointVariables() those that a checkpoint holds. "Per point" means:
/// for each quadrature point of a face and each simulation fused into it, padded (see
/// dr::misc::NumPaddedPoints). The tangents of a face are those of Fault, not strike and dip.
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

  /// pointer to the degrees of freedom of the cell on the plus side, on the host
  struct TimeDofsPlus : public initializer::Variable<void*> {};
  /// pointer to the degrees of freedom of the cell on the minus side, on the host
  struct TimeDofsMinus : public initializer::Variable<void*> {};
  /// what the solver of either side keeps of the material of its cell, where the elementwise output
  /// forms what the cell transports from its state with it (see SideLocalData); kept for both
  /// sides, so that a fault across a rank boundary reads the material of the far side as well. Of a
  /// side in another configuration, FaultSides holds it.
  struct SideLocalDataPlus : public initializer::VariantVariable<SideLocalData> {};
  /// as SideLocalDataPlus, of the minus side
  struct SideLocalDataMinus : public initializer::VariantVariable<SideLocalData> {};
  /// pointer to the traces of the time derivatives of the cell on the plus side on the face, in the
  /// parametrisation of that side (LTS::FaceBuffers), on the host
  struct TimeDerivativePlus : public initializer::Variable<void*> {};
  /// as TimeDerivativePlus, for the minus side
  struct TimeDerivativeMinus : public initializer::Variable<void*> {};
  /// as TimeDerivativePlus, to those on the device
  struct TimeDerivativePlusDevice : public initializer::Variable<void*> {};
  /// as TimeDerivativeMinus, to those on the device
  struct TimeDerivativeMinusDevice : public initializer::Variable<void*> {};
  /// where the plus and the minus side are in the storage of FaultSides: the null position for a
  /// side in the configuration of the face, and for a ghost cell of which FaultSides holds nothing
  struct OtherSides : public initializer::Variable<std::array<initializer::StoragePosition, 2>> {};
  /// the state that the friction law imposes on the plus side, per quantity and point, integrated
  /// over the time step, in the coordinates of the face; the cell there takes its flux from it
  struct ImposedStatePlus : public initializer::VariantVariable<QInterpolatedArray> {};
  /// as ImposedStatePlus, on the minus side
  struct ImposedStateMinus : public initializer::VariantVariable<QInterpolatedArray> {};
  /// matrices for the interpolation to the points and for the energies; see DRGodunovData
  struct GodunovData : public initializer::VariantVariable<DRGodunovData> {};
  /// what turns ImposedStatePlus into the flux into the cell on the plus side: the lift of the side
  /// (see kernels::FaultFluxLayout)
  struct FluxSolverPlus : public initializer::VariantVariable<FluxSolverArray> {};
  /// as FluxSolverPlus, for ImposedStateMinus and the minus side
  struct FluxSolverMinus : public initializer::VariantVariable<FluxSolverArray> {};
  /// which face of the mesh this is; see DRFaceInformation
  struct FaceInformation : public initializer::Variable<DRFaceInformation> {};
  /// the density (kg/m^3) and the wave speeds (m/s) of the material on the plus side
  struct WaveSpeedsPlus : public initializer::VariantVariable<seissol::dr::WaveSpeeds> {};
  /// the density (kg/m^3) and the wave speeds (m/s) of the material on the minus side
  struct WaveSpeedsMinus : public initializer::VariantVariable<seissol::dr::WaveSpeeds> {};
  /// what the friction solver sums up for the energies, per point; see DREnergyOutput
  struct DREnergyOutputVar : public initializer::VariantVariable<DREnergyOutput> {};

  /// the scalar impedances of both sides; see dr::ImpedancesAndEta
  struct ImpAndEta : public initializer::VariantVariable<seissol::dr::ImpedancesAndEta> {};
  /// the matrices of the Riemann problem of the face; see dr::ImpedanceMatricesOf
  struct ImpedanceMatrices : public initializer::VariantVariable<seissol::dr::ImpedanceMatrices> {};
  /// what the impedance of a point needs from the material of the two sides, where it belongs to
  /// the point and the timestep (dr::NodalImpedance)
  struct NodalImpedanceParams
      : public initializer::VariantVariable<seissol::dr::NodalImpedanceParameters> {};
  /// the background stress of a damaged side of a face that is not damaged itself, which the
  /// initial stress of the face takes in
  struct SideBackground : public initializer::VariantVariable<seissol::dr::SideBackground> {};
  /// the stress (Pa) of every source of this face, per point, in the coordinates of the face: the
  /// nucleations, then the initial state; see dr::stressSourceCount
  struct StressSourceInFaultCS : public initializer::VariantVariable<PointStresses> {};
  /// the pore pressure (Pa) of every source of this face, per point; zero without poroelasticity
  struct StressSourcePressure : public initializer::VariantVariable<PointReals> {};
  /// the onset (s) of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceOnset : public initializer::VariantVariable<PointReals> {};
  /// the rise time (s) of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceRiseTime : public initializer::VariantVariable<PointReals> {};
  /// the friction coefficient, per point
  struct Mu : public initializer::VariantVariable<PointReals> {};
  /// the magnitude of the slip rate, integrated over time (m), per point; the slip that linear slip
  /// weakening depends on
  struct AccumulatedSlipMagnitude : public initializer::VariantVariable<PointReals> {};
  /// the slip along the first tangent of the face (m), per point
  struct Slip1 : public initializer::VariantVariable<PointReals> {};
  /// the slip along the second tangent of the face (m), per point
  struct Slip2 : public initializer::VariantVariable<PointReals> {};
  /// the magnitude of the slip rate of the last sub-step (m/s), per point
  struct SlipRateMagnitude : public initializer::VariantVariable<PointReals> {};
  /// the slip rate of the last sub-step along the first tangent of the face (m/s), per point
  struct SlipRate1 : public initializer::VariantVariable<PointReals> {};
  /// the slip rate of the last sub-step along the second tangent of the face (m/s), per point
  struct SlipRate2 : public initializer::VariantVariable<PointReals> {};
  /// when the slip rate first exceeded 0.001 m/s (s), per point; zero until then
  struct RuptureTime : public initializer::VariantVariable<PointReals> {};
  /// when the friction first fell to its dynamic level (s), per point; zero until then
  struct DynStressTime : public initializer::VariantVariable<PointReals> {};
  /// whether RuptureTime is still to be set, per point
  struct RuptureTimePending : public initializer::VariantVariable<PointFlags> {};
  /// whether DynStressTime is still to be set, per point
  struct DynStressTimePending : public initializer::VariantVariable<PointFlags> {};
  /// the largest slip rate so far (m/s), per point
  struct PeakSlipRate : public initializer::VariantVariable<PointReals> {};
  /// the shear traction of the last sub-step along the first tangent of the face (Pa), per point,
  /// without the stress sources
  struct Traction1 : public initializer::VariantVariable<PointReals> {};
  /// as Traction1, along the second tangent
  struct Traction2 : public initializer::VariantVariable<PointReals> {};
  /// the unknowns of the cell on the plus side at the time points of the step and the points of the
  /// face, in the coordinates of the face; what the friction law gets from the waves
  struct QInterpolatedPlus : public initializer::VariantVariable<QInterpolatedTimeArray> {};
  /// as QInterpolatedPlus, of the cell on the minus side
  struct QInterpolatedMinus : public initializer::VariantVariable<QInterpolatedTimeArray> {};

  /// where the trace of each side at one point in time is formed on the device, by a kernel that
  /// needs it apart: two per face
  struct TracesOnDevice : public initializer::VariantScratchpad<Real> {};
  /// what the sides of the faces in another configuration go through on the device (see
  /// kernels::FaultConfigBoundary)
  struct SidesOnDevice : public initializer::Scratchpad<std::uint8_t> {};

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
      storage.add<SidesOnDevice>(LayerMask(), Alignment, AllocationMode::DeviceOnly);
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
  struct NoTrace {};
  template <typename Cfg>
  using RestTraceArray = std::conditional_t<kernels::TransportsMoreThanState<Cfg>,
                                            Real<Cfg>[kernels::SolverOf<Cfg>::FaceTraceSize],
                                            NoTrace>;
  /// which face of the mesh it is, and which side of it
  struct SideInformation : public initializer::Variable<FaultSideInformation> {};
  /// the state that the face imposes on the cell, summed up over the step
  struct ImposedState : public initializer::VariantVariable<DynamicRupture::QInterpolatedArray> {};
  /// the lift of the side (see kernels::FaultFluxLayout)
  struct FluxSolver : public initializer::VariantVariable<DynamicRupture::FluxSolverArray> {};
  /// the rotation into the coordinates of the fault, at the points of the configuration of the cell
  struct GodunovData : public initializer::VariantVariable<DRGodunovData> {};
  /// what the side takes out of the part of its own waves that the face does not read
  struct Absorption : public initializer::VariantVariable<seissol::dr::FaultAbsorption> {};
  /// what the solver of the cell keeps of its material, as DynamicRupture::SideLocalDataPlus
  struct LocalData : public initializer::VariantVariable<DynamicRupture::SideLocalData> {};
  /// what the cell writes on the face per unit of time as long as nothing moves (see
  /// initializer::backgroundTrace()): the trace of the background stress of a damaged solid
  struct RestTrace : public initializer::VariantVariable<RestTraceArray> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;

  /// Registers the variables of the sides in `storage`.
  static void addTo(Storage& storage) {
    using namespace seissol::initializer;
    const auto mask = LayerMask(Ghost);
    Faces::addTo(storage);
    storage.add<SideInformation>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<ImposedState>(mask, PagesizeHeap, allocationModeDR());
    storage.add<FluxSolver>(mask, Alignment, allocationModeDR());
    storage.add<GodunovData>(mask, Alignment, allocationModeDR());
    storage.add<Absorption>(mask, Alignment, allocationModeDR());
    storage.add<LocalData>(mask, Alignment, AllocationMode::HostOnly, true);
    storage.add<RestTrace>(mask, Alignment, allocationModeDR(), true);
  }
};

/// The variables of linear slip weakening: the friction coefficient falls linearly from the static
/// to the dynamic one while the fault slips by the critical distance.
struct LTSLinearSlipWeakening : public DynamicRupture {
  /// the critical slip distance (m), per point
  struct DC : public initializer::VariantVariable<PointReals> {};
  /// the static friction coefficient, per point
  struct MuS : public initializer::VariantVariable<PointReals> {};
  /// the dynamic friction coefficient, per point
  struct MuD : public initializer::VariantVariable<PointReals> {};
  /// the cohesion (Pa), per point; a negative one strengthens the fault
  struct Cohesion : public initializer::VariantVariable<PointReals> {};
  /// when the friction begins to fall even without slip (s), per point; the largest real, i.e.
  /// never, if the fault file does not give it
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

/// The variables of linear slip weakening with a regularized strength, for faults between two
/// materials (see dr::friction_law::BiMaterialFault).
struct LTSLinearSlipWeakeningBimaterial : public LTSLinearSlipWeakening {
  /// the strength that acts (Pa), per point; it follows that of the law with a delay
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

/// The variables of the rate-and-state friction laws; the aging law, the slip law, and severe
/// velocity weakening need no others.
struct LTSRateAndState : public DynamicRupture {
  /// the parameter a of the law, which scales the direct effect of the slip rate, per point
  struct RsA : public initializer::VariantVariable<PointReals> {};
  /// the characteristic slip distance L (m), per point
  struct RsSl0 : public initializer::VariantVariable<PointReals> {};
  /// the state variable at the end of the last time step, per point: a time (s) for the aging and
  /// the slip law, a slip (m) for severe velocity weakening, a number for fast velocity weakening
  struct StateVariable : public initializer::VariantVariable<PointReals> {};
  /// the reference friction coefficient, per point
  struct RsF0 : public initializer::VariantVariable<PointReals> {};
  /// the weakened friction coefficient, per point: that of fast velocity weakening at high slip
  /// rates; for all laws, DynStressTime is when the friction comes close to it
  struct RsMuW : public initializer::VariantVariable<PointReals> {};
  /// the parameter b of the law, which scales the effect of the state variable, per point
  struct RsB : public initializer::VariantVariable<PointReals> {};
  /// whether the Newton iterations for the slip rate have all converged so far, per point
  struct ConvergenceInner : public initializer::VariantVariable<PointFlags> {};
  /// whether the iterations of slip rate and state variable have all converged so far, per point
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

/// The variables of rate-and-state friction with fast velocity weakening.
struct LTSRateAndStateFastVelocityWeakening : public LTSRateAndState {
  /// the slip rate above which the friction weakens (m/s), per point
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

/// The variables that thermal pressurization adds to those of a rate-and-state friction law: a
/// descriptor derives from both, and calls the functions of both. The shear zone is the thin layer
/// at the fault that the friction heats, which raises the pressure of the fluid in its pores.
struct LTSThermalPressurization {
  public:
  LTSThermalPressurization() = default;
  explicit LTSThermalPressurization(const initializer::parameters::DRParameters* parameters)
      : tpGridPointCount(parameters->tpGridPoints) {}

  /// the wavenumber grid the pressurization is integrated on; see dr::misc::DefaultTpGridPoints
  std::size_t tpGridPointCount{dr::misc::DefaultTpGridPoints};

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  /// the temperature in the shear zone (K), per point
  struct Temperature : public initializer::VariantVariable<PointReals> {};
  /// the pore pressure in the shear zone (Pa), per point; negative, like a compressive stress
  struct Pressure : public initializer::VariantVariable<PointReals> {};
  /// the Fourier coefficient of the change of temperature at one wavenumber, per point; the
  /// wavenumbers of a face follow each other: the index is ltsFace * tpGridPointCount + tpGridPoint
  struct Theta : public initializer::VariantVariable<PointReals> {};
  /// as Theta, of the combination of pore pressure and temperature that
  /// dr::friction_law::ThermalPressurization explains
  struct Sigma : public initializer::VariantVariable<PointReals> {};
  /// the half width of the shear zone (m), per point
  struct HalfWidthShearZone : public initializer::VariantVariable<PointReals> {};
  /// the hydraulic diffusivity (m^2/s), per point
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

/// The variables of the aging law, the slip law, and severe velocity weakening with thermal
/// pressurization.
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

/// The variables of fast velocity weakening with thermal pressurization.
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

/// The variables of the imposed slip rates: how far the fault slips, and from when on. The source
/// time function of a derived descriptor distributes the slip over time.
struct LTSImposedSlipRates : public DynamicRupture {
  /// the whole slip to impose along the first tangent of the face (m), per point
  struct ImposedSlipDirection1 : public initializer::VariantVariable<PointReals> {};
  /// the whole slip to impose along the second tangent of the face (m), per point
  struct ImposedSlipDirection2 : public initializer::VariantVariable<PointReals> {};
  /// when the slip begins (s), per point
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

/// The variables of imposed slip rates after a regularized Yoffe function (see
/// dr::friction_law::YoffeSTF).
struct LTSImposedSlipRatesYoffe : public LTSImposedSlipRates {
  /// half the duration of the triangle that smooths the Yoffe function (s), per point
  struct TauS : public initializer::VariantVariable<PointReals> {};
  /// the rise time of the Yoffe function without the smoothing (s), per point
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

/// The variables of imposed slip rates after a smooth pulse (see dr::friction_law::GaussianSTF).
struct LTSImposedSlipRatesGaussian : public LTSImposedSlipRates {
  /// how long the pulse lasts (s), per point
  struct RiseTime : public initializer::VariantVariable<PointReals> {};

  explicit LTSImposedSlipRatesGaussian(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}

  void addTo(Storage& storage) override {
    LTSImposedSlipRates::addTo(storage);
    const auto mask = initializer::LayerMask(Ghost);
    storage.add<RiseTime>(mask, Alignment, allocationModeDR(), true);
  }
};

/// The variables of a slip that is imposed at once (see dr::friction_law::DeltaSTF): those of all
/// imposed slip rates.
struct LTSImposedSlipRatesDelta : public LTSImposedSlipRates {
  explicit LTSImposedSlipRatesDelta(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_
