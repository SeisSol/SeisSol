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
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/FaultFluxLayout.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <array>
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
  // A fault hands its cells either the traction or the state that the friction law imposes
  // (FaultHandsTraction), and the law reads the Riemann problem of the face or the states of both
  // sides accordingly; what a configuration does not use of the two takes one real (see
  // dr::FaultLoadLayout).

  /// the state of a side at the points of a face, or the one to impose on it
  template <typename Cfg>
  using QInterpolatedArray = Real<Cfg>[dr::FaultLoadLayout<Cfg>::State];
  /// the state of a side at the time points of a step
  template <typename Cfg>
  using QInterpolatedTimeArray = Real<Cfg>[Cfg::ConvergenceOrder][dr::FaultLoadLayout<Cfg>::State];
  /// the Riemann problem of a face at the time points of a step
  template <typename Cfg>
  using FaultLoadArray = Real<Cfg>[Cfg::ConvergenceOrder][dr::FaultLoadLayout<Cfg>::Load];
  /// the traction that the friction law imposes on a face, at its points
  template <typename Cfg>
  using ImposedTractionArray = Real<Cfg>[dr::FaultLoadLayout<Cfg>::Traction];
  /// the traction of a face as traces of the wave field on it, one per side
  template <typename Cfg>
  using TractionTraceArray =
      Real<Cfg>[2][FaultHandsTraction<Cfg> ? kernels::SolverOf<Cfg>::FaceTraceSize : 1];
  /// the lift of the imposed state of a side (see kernels::FaultFluxLayout)
  template <typename Cfg>
  using FluxSolverArray =
      Real<Cfg>[FaultHandsTraction<Cfg> ? 1 : kernels::FaultFluxLayout<Cfg>::Size];

  // What the cells of the two sides hold is in the reals and the layout of their own configurations
  // (DRFaceInformation::sideConfigs), so the pointers to it carry no type.

  /// pointer to the degrees of freedom of the cell on the plus side, on the host
  struct TimeDofsPlus : public initializer::Variable<void*> {};
  /// pointer to the degrees of freedom of the cell on the minus side, on the host
  struct TimeDofsMinus : public initializer::Variable<void*> {};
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
  /// side in the configuration of the face, and for a ghost cell
  struct OtherSides : public initializer::Variable<std::array<initializer::StoragePosition, 2>> {};
  /// the state that the friction law imposes on the plus side, per quantity and point, integrated
  /// over the time step, in the coordinates of the face; the cell there takes its flux from it
  struct ImposedStatePlus : public initializer::VariantVariable<QInterpolatedArray> {};
  /// as ImposedStatePlus, on the minus side
  struct ImposedStateMinus : public initializer::VariantVariable<QInterpolatedArray> {};
  /// the traction that the friction law imposes on both sides instead (FaultHandsTraction): along
  /// the normal and the two tangents of the face, per point, integrated over the time step
  struct ImposedTraction : public initializer::VariantVariable<ImposedTractionArray> {};
  /// this traction as the traces that the cells of the plus and of the minus side read on the face
  /// in place of the one of a neighbor (see kernels::writeTractionTraces)
  struct TractionTraces : public initializer::VariantVariable<TractionTraceArray> {};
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
  /// the stress (Pa) of every source of this face, per point, in the coordinates of the face: the
  /// nucleations, then the initial state; see dr::stressSourceCount
  struct StressSourceInFaultCS : public initializer::VariantVariable<PointStresses> {};
  /// the pore pressure (Pa) of every source of this face, per point; zero without poroelasticity
  struct StressSourcePressure : public initializer::VariantVariable<PointReals> {};
  /// the onset (s) of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceOnset : public initializer::VariantVariable<PointReals> {};
  /// the rise time (s) of every source of this face, per point; see dr::stressSourceCount
  struct StressSourceRiseTime : public initializer::VariantVariable<PointReals> {};
  /// whether the fault files give this source as a traction along the normal, the strike and the
  /// dip, or as a stress of the medium: only the former turns with a curved face
  struct StressSourceIsTraction : public initializer::Variable<bool> {};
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
  /// what the friction law gets from the waves instead where the fault hands its cells the traction
  /// (FaultHandsTraction): the traction of a fault that does not slip and the jump of the velocity
  /// across it, at the same points (see dr::friction_law::common::LoadColumns)
  struct FaultLoad : public initializer::VariantVariable<FaultLoadArray> {};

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

  virtual void addTo(Storage& storage);

  virtual void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                           Storage& storage) const;
};

/**
 * The sides of the faces of the faults whose cell computes in another configuration than the face
 * (see dr::faultConfig), in a storage of their own: as faces of these cells (see Faces), each in
 * the layer and the configuration of its cell, a cell of this rank. A side holds what the cell
 * applies of the face (LTS::DRMapping) in its own reals and layout: the state the face imposes on
 * it, which the face converts after every step (see kernels::FaultConfigBoundary), and the lift; or
 * the traction of that state as the trace of a neighbor.
 */
struct FaultSides {
  /// which face of the mesh it is, and which side of it
  struct SideInformation : public initializer::Variable<FaultSideInformation> {};
  /// the state that the face imposes on the cell, summed up over the step
  struct ImposedState : public initializer::VariantVariable<DynamicRupture::QInterpolatedArray> {};
  /// the traction of that state as traces (see DynamicRupture::TractionTraces), of which the cell
  /// reads the one for its side
  struct TractionTraces : public initializer::VariantVariable<DynamicRupture::TractionTraceArray> {
  };
  /// the lift of the side (see kernels::FaultFluxLayout)
  struct FluxSolver : public initializer::VariantVariable<DynamicRupture::FluxSolverArray> {};
  /// the rotation into the coordinates of the fault, at the points of the configuration of the cell
  struct GodunovData : public initializer::VariantVariable<DRGodunovData> {};
  /// what the side takes out of the part of its own waves that the face does not read
  struct Absorption : public initializer::VariantVariable<seissol::dr::FaultAbsorption> {};

  using Storage = initializer::Storage;
  using Layer = initializer::Layer;

  /// Registers the variables of the sides in `storage`.
  static void addTo(Storage& storage);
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
/// materials (see dr::friction_law::BiMaterialFault).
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
  /// whether the Newton iterations for the slip rate have all converged so far, per point
  struct ConvergenceInner : public initializer::VariantVariable<PointFlags> {};
  /// whether the iterations of slip rate and state variable have all converged so far, per point
  struct ConvergenceOuter : public initializer::VariantVariable<PointFlags> {};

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

/// The variables of the aging law, the slip law, and severe velocity weakening with thermal
/// pressurization.
struct LTSRateAndStateThermalPressurization : public LTSRateAndState,
                                              public LTSThermalPressurization {
  explicit LTSRateAndStateThermalPressurization(
      const initializer::parameters::DRParameters* parameters)
      : LTSRateAndState(parameters), LTSThermalPressurization(parameters) {}

  void addTo(Storage& storage) override;

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override;
};

/// The variables of fast velocity weakening with thermal pressurization.
struct LTSRateAndStateThermalPressurizationFastVelocityWeakening
    : public LTSRateAndStateFastVelocityWeakening,
      public LTSThermalPressurization {
  explicit LTSRateAndStateThermalPressurizationFastVelocityWeakening(
      const initializer::parameters::DRParameters* parameters)
      : LTSRateAndStateFastVelocityWeakening(parameters), LTSThermalPressurization(parameters) {}

  void addTo(Storage& storage) override;

  void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                   Storage& storage) const override;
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
