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
#include "Features/DynamicRupture/Physics/FaultSkin.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

#include <cstdint>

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
  /// whether the roughness of the faults drags on their slip
  bool hasRoughnessDrag{false};
  /// whether the faults may open
  bool hasOpening{false};
  explicit DynamicRupture(const initializer::parameters::DRParameters* parameters)
      : stressSourceCount(dr::stressSourceCount(*parameters)),
        hasRoughnessDrag(parameters->isRoughnessDragOn), hasOpening(parameters->isOpeningOn) {}

  virtual ~DynamicRupture() = default;

  // The data of a fault face are held in the reals and the layout of the configuration of its
  // layer.
  template <typename Cfg>
  using RealPtr = Real<Cfg>*;
  template <typename Cfg>
  using PointReals = Real<Cfg>[dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using PointDoubles = double[dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using PointFlags = bool[dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using PointCounts = std::uint32_t[dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using PointStresses = Real<Cfg>[6][dr::misc::NumPaddedPoints<Cfg>];
  template <typename Cfg>
  using QInterpolatedArray = Real<Cfg>[tensor::QInterpolated<Cfg>::size()];
  template <typename Cfg>
  using QInterpolatedTimeArray =
      Real<Cfg>[Cfg::ConvergenceOrder][tensor::QInterpolated<Cfg>::size()];
  template <typename Cfg>
  using FluxSolverArray = Real<Cfg>[tensor::fluxSolver<Cfg>::size()];
  template <typename Cfg>
  using FaceSkin = seissol::dr::FaultSkin<Cfg>;

  /// pointer to the degrees of freedom of the cell on the plus side, on the host
  struct TimeDofsPlus : public initializer::VariantVariable<RealPtr> {};
  /// pointer to the degrees of freedom of the cell on the minus side, on the host
  struct TimeDofsMinus : public initializer::VariantVariable<RealPtr> {};
  /// pointer to the time derivatives of the cell on the plus side (LTS::Derivatives), on the host
  struct TimeDerivativePlus : public initializer::VariantVariable<RealPtr> {};
  /// pointer to the time derivatives of the cell on the minus side (LTS::Derivatives), on the host
  struct TimeDerivativeMinus : public initializer::VariantVariable<RealPtr> {};
  /// as TimeDerivativePlus, to those on the device
  struct TimeDerivativePlusDevice : public initializer::VariantVariable<RealPtr> {};
  /// as TimeDerivativeMinus, to those on the device
  struct TimeDerivativeMinusDevice : public initializer::VariantVariable<RealPtr> {};
  /// the state that the friction law imposes on the plus side, per quantity and point, integrated
  /// over the time step, in the coordinates of the face; the cell there takes its flux from it
  struct ImposedStatePlus : public initializer::VariantVariable<QInterpolatedArray> {};
  /// as ImposedStatePlus, on the minus side
  struct ImposedStateMinus : public initializer::VariantVariable<QInterpolatedArray> {};
  /// matrices for the interpolation to the points and for the energies; see DRGodunovData
  struct GodunovData : public initializer::VariantVariable<DRGodunovData> {};
  /// the matrix that turns ImposedStatePlus into the flux into the cell on the plus side
  struct FluxSolverPlus : public initializer::VariantVariable<FluxSolverArray> {};
  /// the matrix that turns ImposedStateMinus into the flux into the cell on the minus side
  struct FluxSolverMinus : public initializer::VariantVariable<FluxSolverArray> {};
  /// which face of the mesh this is; see DRFaceInformation
  struct FaceInformation : public initializer::Variable<DRFaceInformation> {};
  /// the density (kg/m^3) and the wave speeds (m/s) of the material on the plus side
  struct WaveSpeedsPlus : public initializer::Variable<model::IsotropicWaveSpeeds> {};
  /// the density (kg/m^3) and the wave speeds (m/s) of the material on the minus side
  struct WaveSpeedsMinus : public initializer::Variable<model::IsotropicWaveSpeeds> {};
  /// what the friction solver sums up for the energies, per point; see DREnergyOutput
  struct DREnergyOutputVar : public initializer::VariantVariable<DREnergyOutput> {};

  /// the scalar impedances of both sides; see dr::ImpedancesAndEta
  struct ImpAndEta : public initializer::VariantVariable<seissol::dr::ImpedancesAndEta> {};
  /// the impedances as full matrices; only set for anisotropic and poroelastic materials
  struct ImpedanceMatrices : public initializer::VariantVariable<seissol::dr::ImpedanceMatrices> {};
  /// how much the fault holds back the pore fluid of a porous medium; see dr::FaultSkin
  struct Skin : public initializer::VariantVariable<FaceSkin> {};
  /// how much the drag of the roughness grows per slip (Pa/m), per point; only with a drag (see
  /// dr::friction_law::drag::RoughnessDrag)
  struct DragStiffness : public initializer::VariantVariable<PointReals> {};
  /// the largest drag of the roughness (Pa), per point; only with a drag
  struct DragLimit : public initializer::VariantVariable<PointReals> {};
  /// the tensile strength of the unbroken fault (Pa), per point; as the others down to
  /// OpeningEnergy only with faults that may open (see dr::friction_law::opening)
  struct TensileStrength : public initializer::VariantVariable<PointReals> {};
  /// the slip and opening that break the bond of the two sides (m), per point
  struct BondDistance : public initializer::VariantVariable<PointReals> {};
  /// the pressure that the pore fluid loses in a wide gap (Pa), per point
  struct GapPressureLoss : public initializer::VariantVariable<PointReals> {};
  /// the width of the gap from which on its fluid has lost that pressure (m), per point
  struct GapPressureLossWidth : public initializer::VariantVariable<PointReals> {};
  /// the width of the gap between the two sides (m), per point; zero where they touch
  struct Gap : public initializer::VariantVariable<PointReals> {};
  /// all the opening so far (m), per point, which closing does not take back
  struct Opening : public initializer::VariantVariable<PointReals> {};
  /// the opening rate of the last sub-step (m/s), per point; negative while the gap closes
  struct OpeningRate : public initializer::VariantVariable<PointReals> {};
  /// the work of the change of the normal stress on the opening (J), per point, the quadrature
  /// weight and the area of the face included; as DREnergyOutput::frictionalEnergy
  struct OpeningEnergy : public initializer::VariantVariable<PointDoubles> {};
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

  /// scratch memory of the device for the degrees of freedom of the cells on the plus side at a
  /// time point; only the kernels of some code generators need it
  struct IdofsPlusOnDevice : public initializer::VariantScratchpad<Real> {};
  /// as IdofsPlusOnDevice, for the cells on the minus side
  struct IdofsMinusOnDevice : public initializer::VariantScratchpad<Real> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;
  template <typename Cfg>
  using Ref = initializer::CellRef<Cfg>;
  using Backmap = initializer::StorageBackmap<1>;

  virtual void addTo(Storage& storage);

  virtual void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                           Storage& storage) const;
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

  void addTo(Storage& storage) override;
};

/// The variables of linear slip weakening with a regularized strength, for faults between two
/// materials (see dr::friction_law::PrakashClifton).
struct LTSLinearSlipWeakeningBimaterial : public LTSLinearSlipWeakening {
  /// the strength that acts (Pa), per point; it follows that of the law with a delay
  struct RegularizedStrength : public initializer::VariantVariable<PointReals> {};

  explicit LTSLinearSlipWeakeningBimaterial(const initializer::parameters::DRParameters* parameters)
      : LTSLinearSlipWeakening(parameters) {}

  void addTo(Storage& storage) override;

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override;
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
  /// in how many sub-steps so far the Newton iteration for the slip rate has stopped at its limit
  /// without converging, per point
  struct UnconvergedSlipRates : public initializer::VariantVariable<PointCounts> {};
  /// the same for the iteration of the slip rate and what depends on it: the state variable, the
  /// pressure and the direction of the slip
  struct UnconvergedStates : public initializer::VariantVariable<PointCounts> {};

  explicit LTSRateAndState(const initializer::parameters::DRParameters* parameters)
      : DynamicRupture(parameters) {}

  void addTo(Storage& storage) override;

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override;
};

/// The variables of rate-and-state friction with fast velocity weakening.
struct LTSRateAndStateFastVelocityWeakening : public LTSRateAndState {
  /// the slip rate above which the friction weakens (m/s), per point
  struct RsSrW : public initializer::VariantVariable<PointReals> {};

  explicit LTSRateAndStateFastVelocityWeakening(
      const initializer::parameters::DRParameters* parameters)
      : LTSRateAndState(parameters) {}

  void addTo(Storage& storage) override;
};

/// The variables that thermal pressurization adds to those of a friction law (see LTSWithTerms).
/// The shear zone is the thin layer at the fault that the friction heats, which raises the pressure
/// of the fluid in its pores.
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
  /// as Theta, for the pore pressure
  struct PressureSpectrum : public initializer::VariantVariable<PointReals> {};
  /// the half width of the shear zone (m), per point
  struct HalfWidthShearZone : public initializer::VariantVariable<PointReals> {};
  /// the hydraulic diffusivity (m^2/s), per point
  struct HydraulicDiffusivity : public initializer::VariantVariable<PointReals> {};

  void addTo(DynamicRupture::Storage& storage) const;

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   DynamicRupture::Storage& storage) const;
};

/// The parameters of the nonlinear radiation damping per point (see
/// dr::friction_law::nrd::Damping). It has no state, and thus nothing for the checkpoint.
struct LTSNonlinearDamping {
  public:
  explicit LTSNonlinearDamping(const initializer::parameters::DRParameters* /*parameters*/) {}

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  /// C_r of the damping (Pa), `nrd_stress` in the file of the fault
  struct DampingStress : public initializer::VariantVariable<PointReals> {};
  /// V_0 of the damping (m/s), `nrd_slipRate` in the file of the fault
  struct DampingSlipRate : public initializer::VariantVariable<PointReals> {};

  static void addTo(DynamicRupture::Storage& storage);

  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& /*manager*/,
                                          DynamicRupture::Storage& /*storage*/) {}
};

/// The variable that the regularization after Prakash and Clifton adds to those of a law of rate
/// and state (see dr::friction_law::RegularizedNormalStress).
struct LTSRegularizedNormalStress {
  public:
  explicit LTSRegularizedNormalStress(const initializer::parameters::DRParameters* /*parameters*/) {
  }

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  /// the normal stress that the strength takes (Pa), per point, not positive; it follows the
  /// effective normal stress of the fault with a delay
  struct NormalStress : public initializer::VariantVariable<PointReals> {};

  static void addTo(DynamicRupture::Storage& storage);

  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                          DynamicRupture::Storage& storage);
};

/// The flow of the shear zone per point (see dr::friction_law::viscous_flow::Flow). It has no
/// state, and thus nothing for the checkpoint.
struct LTSViscousFlow {
  public:
  explicit LTSViscousFlow(const initializer::parameters::DRParameters* /*parameters*/) {}

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  /// the traction (Pa) under which the shear zone flows at the reference slip rate, `flow_stress`
  /// in the file of the fault; infinite where it does not flow
  struct Stress : public initializer::VariantVariable<PointReals> {};
  /// the inverse of the exponent n of the flow, `flow_exponent` in the file of the fault
  struct InverseExponent : public initializer::VariantVariable<PointReals> {};

  static void addTo(DynamicRupture::Storage& storage);

  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& /*manager*/,
                                          DynamicRupture::Storage& /*storage*/) {}
};

/// The variables that the dilatancy of the shear zone adds to those of a law of rate and state (see
/// dr::friction_law::SegallRiceDilatancy).
struct LTSDilatancy {
  public:
  explicit LTSDilatancy(const initializer::parameters::DRParameters* /*parameters*/) {}

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  /// the porosity of the shear zone, per point, counted from the one that it starts with
  struct Porosity : public initializer::VariantVariable<PointReals> {};
  /// how much the steady porosity grows where the slip rate grows by the factor e, per point;
  /// `dil_coefficient` in the file of the fault
  struct Coefficient : public initializer::VariantVariable<PointReals> {};
  /// the slip over which the porosity approaches its steady state (m), per point; `dil_slipScale`
  /// in the file of the fault
  struct SlipScale : public initializer::VariantVariable<PointReals> {};

  static void addTo(DynamicRupture::Storage& storage);

  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                          DynamicRupture::Storage& storage);
};

/// The variables of a shear zone whose fluid flows in from the rock beside it (see
/// dr::friction_law::DrainedDilatancy).
struct LTSDrainage {
  public:
  explicit LTSDrainage(const initializer::parameters::DRParameters* /*parameters*/) {}

  template <typename Cfg>
  using PointReals = DynamicRupture::PointReals<Cfg>;

  /// the change of the pore pressure in the shear zone since the start (Pa), per point; a fall is
  /// positive, like a tensile stress
  struct Pressure : public initializer::VariantVariable<PointReals> {};
  /// the time within which the pressure evens out (s), per point; `dil_drainageTime` in the file of
  /// the fault
  struct DrainageTime : public initializer::VariantVariable<PointReals> {};

  static void addTo(DynamicRupture::Storage& storage);

  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                          DynamicRupture::Storage& storage);
};

/**
 * The storage `LawT` of a friction law together with the variables of the terms `TermTs` that add
 * to the law (e.g. LTSThermalPressurization).
 */
template <typename LawT, typename... TermTs>
struct LTSWithTerms : public LawT, public TermTs... {
  explicit LTSWithTerms(const initializer::parameters::DRParameters* parameters)
      : LawT(parameters), TermTs(parameters)... {}

  void addTo(DynamicRupture::Storage& storage) override {
    LawT::addTo(storage);
    (TermTs::addTo(storage), ...);
  }

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   DynamicRupture::Storage& storage) const override {
    LawT::registerCheckpointVariables(manager, storage);
    (TermTs::registerCheckpointVariables(manager, storage), ...);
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

  void addTo(Storage& storage) override;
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

  void addTo(Storage& storage) override;
};

/// The variables of imposed slip rates after a smooth pulse (see dr::friction_law::GaussianSTF).
struct LTSImposedSlipRatesGaussian : public LTSImposedSlipRates {
  /// how long the pulse lasts (s), per point
  struct RiseTime : public initializer::VariantVariable<PointReals> {};

  explicit LTSImposedSlipRatesGaussian(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}

  void addTo(Storage& storage) override;
};

/// The variables of a slip that is imposed at once (see dr::friction_law::DeltaSTF): those of all
/// imposed slip rates.
struct LTSImposedSlipRatesDelta : public LTSImposedSlipRates {
  explicit LTSImposedSlipRatesDelta(const initializer::parameters::DRParameters* parameters)
      : LTSImposedSlipRates(parameters) {}
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_STORAGE_H_
