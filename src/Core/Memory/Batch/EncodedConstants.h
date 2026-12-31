// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MEMORY_BATCH_ENCODEDCONSTANTS_H_
#define SEISSOL_SRC_CORE_MEMORY_BATCH_ENCODEDCONSTANTS_H_

#include "Core/Common/Literals.h"
#include "Core/Common/TypeId.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstdlib>

namespace seissol::recording {

/**
 * A variable of the recorded batches (see BatchTable), named by the type `Tag`. A batch takes any
 * variable, so that every part of the program can name its own, e.g.
 *
 *   struct MyVariableTag {};
 *   inline constexpr BatchVariable<MyVariableTag> MyVariable{};
 */
template <typename Tag>
struct BatchVariable {
  /// The index of the variable in the tables of the batches (see TypeId).
  [[nodiscard]] static std::uint32_t id() { return TypeId<TypeDomain::Batch, Tag>; }
};

/**
 * A kernel that batches are recorded for, named by the type `Tag`: a bit of the keys of its batches
 * (see ConditionalKey); kernels that run together combine their bits (see operator||). As with the
 * variables, every part of the program can name its own kernels, up to 64 in all.
 */
template <typename Tag>
struct KernelName {
  [[nodiscard]] static std::size_t bit() {
    const auto id = TypeId<TypeDomain::Kernel, Tag>;
    assert(id < 64 && "too many kernel names for the bits of a key");
    return std::size_t{1} << id;
  }

  // (hidden friends, so that they do not hide the operators of the encoded constants)

  /// The bit of the kernel, for the key of a batch.
  friend std::size_t operator*(KernelName /*kernel*/) { return bit(); }

  /// The bits of two kernels that run together, for the key of their batch.
  template <typename OtherTag>
  friend std::size_t operator||(KernelName /*first*/, KernelName<OtherTag> /*second*/) {
    return bit() | KernelName<OtherTag>::bit();
  }
};

} // namespace seissol::recording

namespace seissol::recording::inner_keys {

/**
 * The variables of the batches of the Wave Propagation (Wp) solver.
 */
struct Wp {
  /// The names of the variables, for BatchTable::set() and BatchTable::get().
  struct Id {
    struct DofsTag {};
    static constexpr BatchVariable<DofsTag> Dofs{};
    struct IdofsTag {};
    static constexpr BatchVariable<IdofsTag> Idofs{};
    struct LocalIntegrationDataTag {};
    static constexpr BatchVariable<LocalIntegrationDataTag> LocalIntegrationData{};
    struct NeighborIntegrationDataTag {};
    static constexpr BatchVariable<NeighborIntegrationDataTag> NeighborIntegrationData{};
    struct BuffersTag {};
    static constexpr BatchVariable<BuffersTag> Buffers{};
    struct DerivativesTag {};
    static constexpr BatchVariable<DerivativesTag> Derivatives{};
    struct GodunovTag {};
    static constexpr BatchVariable<GodunovTag> Godunov{};
    struct FluxSolverTag {};
    static constexpr BatchVariable<FluxSolverTag> FluxSolver{};
    struct FaceDisplacementTag {};
    static constexpr BatchVariable<FaceDisplacementTag> FaceDisplacement{};
    struct NodalStressTensorTag {};
    static constexpr BatchVariable<NodalStressTensorTag> NodalStressTensor{};
    struct PstrainsTag {};
    static constexpr BatchVariable<PstrainsTag> Pstrains{};
    struct InitialLoadTag {};
    static constexpr BatchVariable<InitialLoadTag> InitialLoad{};
    // the rates at which the waves of a cell of the sponge decay
    struct SpongeRateTag {};
    static constexpr BatchVariable<SpongeRateTag> SpongeRate{};
    struct NodalAvgDisplacementsTag {};
    static constexpr BatchVariable<NodalAvgDisplacementsTag> NodalAvgDisplacements{};
    struct TTag {};
    static constexpr BatchVariable<TTag> T{};
    struct TinvTag {};
    static constexpr BatchVariable<TinvTag> Tinv{};
    struct FSGDataTag {};
    static constexpr BatchVariable<FSGDataTag> FSGData{};
    struct RhosTag {};
    static constexpr BatchVariable<RhosTag> Rhos{};
    struct DirichletOffsetTag {};
    static constexpr BatchVariable<DirichletOffsetTag> DirichletOffset{};
    // the state outside of a face that may be curved, as an affine map of the one of the cell at
    // the points of the face, and the normal of a displaced surface at its nodes with the weights
    // of the normal stress there
    struct ExteriorStateTag {};
    static constexpr BatchVariable<ExteriorStateTag> ExteriorState{};
    struct SurfaceNormalTag {};
    static constexpr BatchVariable<SurfaceNormalTag> SurfaceNormal{};
    struct SurfaceStressTag {};
    static constexpr BatchVariable<SurfaceStressTag> SurfaceStress{};
    struct ZinvExtraTag {};
    static constexpr BatchVariable<ZinvExtraTag> ZinvExtra{};
    struct IdofsAneTag {};
    static constexpr BatchVariable<IdofsAneTag> IdofsAne{};
    struct DofsAneTag {};
    static constexpr BatchVariable<DofsAneTag> DofsAne{};
    struct DofsExtTag {};
    static constexpr BatchVariable<DofsExtTag> DofsExt{};
    struct DerivativesAneTag {};
    static constexpr BatchVariable<DerivativesAneTag> DerivativesAne{};
    struct DerivativesExtTag {};
    static constexpr BatchVariable<DerivativesExtTag> DerivativesExt{};
    struct AnalyticalTag {};
    static constexpr BatchVariable<AnalyticalTag> Analytical{};
    struct QEtaNodalTag {};
    static constexpr BatchVariable<QEtaNodalTag> QEtaNodal{};
    struct IntegralsTag {};
    static constexpr BatchVariable<IntegralsTag> Integrals{};
    // a trace of a neighbor of another configuration in the canonical form of the family
    struct CanonicalTraceTag {};
    static constexpr BatchVariable<CanonicalTraceTag> CanonicalTrace{};
    // the coupling matrix of a face towards a neighbor of another family
    struct CouplingTag {};
    static constexpr BatchVariable<CouplingTag> Coupling{};
    // what the faces of a cell lift into: its field, or the extended field of a solver that keeps
    // the memory variables apart; its flux buffer, where the cell is weight-adjusted
    struct FluxTargetTag {};
    static constexpr BatchVariable<FluxTargetTag> FluxTarget{};
    // the flux buffer of a weight-adjusted cell (see WeightAdjustable)
    struct FluxBufferTag {};
    static constexpr BatchVariable<FluxBufferTag> FluxBuffer{};
    // the trace a cell writes on one of its faces (LTS::FaceTraces)
    struct FaceTraceTag {};
    static constexpr BatchVariable<FaceTraceTag> FaceTrace{};
    // what the corrector of a face reads as the trace of the neighbor across it
    struct FaceTraceNeighborTag {};
    static constexpr BatchVariable<FaceTraceNeighborTag> FaceTraceNeighbor{};
    // what a cell writes on a face for the neighbor across it (LTS::FaceBuffers), or reads there
    // from the neighbor
    struct FaceBufferTag {};
    static constexpr BatchVariable<FaceBufferTag> FaceBuffer{};
    // the time integrals of the neighbors, face after face
    struct NeighborIdofsTag {};
    static constexpr BatchVariable<NeighborIdofsTag> NeighborIdofs{};
    // the integrals that a cell leaves for the correctors of its neighbors, beside its time
    // integral (recording::IntegralExchange)
    struct IntegralsForNeighborsTag {};
    static constexpr BatchVariable<IntegralsForNeighborsTag> IntegralsForNeighbors{};
    // what a cell writes on its faces beside its traces (kernels::FaceWrites)
    struct FaceWritesTag {};
    static constexpr BatchVariable<FaceWritesTag> FaceWrites{};
  };
};

/**
 * The variables of the batches of the Dynamic Rupture (Dr) solver.
 */
struct Dr {
  /// The names of the variables, for BatchTable::set() and BatchTable::get().
  struct Id {
    // the traces of the time derivatives that the two sides write on the fault face
    struct DerivativesPlusTag {};
    static constexpr BatchVariable<DerivativesPlusTag> DerivativesPlus{};
    struct DerivativesMinusTag {};
    static constexpr BatchVariable<DerivativesMinusTag> DerivativesMinus{};
    struct IdofsPlusTag {};
    static constexpr BatchVariable<IdofsPlusTag> IdofsPlus{};
    struct IdofsMinusTag {};
    static constexpr BatchVariable<IdofsMinusTag> IdofsMinus{};
    struct QInterpolatedPlusTag {};
    static constexpr BatchVariable<QInterpolatedPlusTag> QInterpolatedPlus{};
    struct QInterpolatedMinusTag {};
    static constexpr BatchVariable<QInterpolatedMinusTag> QInterpolatedMinus{};
    struct TinvTTag {};
    static constexpr BatchVariable<TinvTTag> TinvT{};
    // the traces of the time derivatives a side writes on the fault face
    struct FaceDerivativesTag {};
    static constexpr BatchVariable<FaceDerivativesTag> FaceDerivatives{};
    // where the trace of a side at one point in time is formed, for a kernel that needs it apart
    struct TraceTag {};
    static constexpr BatchVariable<TraceTag> Trace{};
    // the state of a side at the points of the fault face
    struct QInterpolatedTag {};
    static constexpr BatchVariable<QInterpolatedTag> QInterpolated{};
    // what forms the Riemann problem of the face from these traces, and where it is at the points
    // of the fault face
    struct LoadMatricesTag {};
    static constexpr BatchVariable<LoadMatricesTag> LoadMatrices{};
    struct FaultLoadTag {};
    static constexpr BatchVariable<FaultLoadTag> FaultLoad{};
    // the traction that the friction law imposes, at the points and as traces for the cells of both
    // sides
    struct ImposedTractionTag {};
    static constexpr BatchVariable<ImposedTractionTag> ImposedTraction{};
    struct TractionTracesTag {};
    static constexpr BatchVariable<TractionTracesTag> TractionTraces{};
  };
};

/**
 * The cells a batch works on, by their index in the layer.
 */
struct Indices {
  /// The name of the variable, for BatchTable::set() and BatchTable::get().
  struct Id {
    struct CellsTag {};
    static constexpr BatchVariable<CellsTag> Cells{};
    // for each cell of the layer and each of its faces: which of the faces of the neighbor it is
    struct NeighborSidesTag {};
    static constexpr BatchVariable<NeighborSidesTag> NeighborSides{};
  };
};
} // namespace seissol::recording::inner_keys

namespace seissol::recording {
constexpr size_t AllBits = ~0_UZ;
constexpr size_t encodeAny(unsigned count) { return ~(AllBits << count); }

/// The kernels of the solvers that batches are recorded for.
struct KernelNames {
  struct TimeTag {};
  static constexpr KernelName<TimeTag> Time{};
  struct VolumeTag {};
  static constexpr KernelName<VolumeTag> Volume{};
  struct LocalFluxTag {};
  static constexpr KernelName<LocalFluxTag> LocalFlux{};
  struct NeighborFluxTag {};
  static constexpr KernelName<NeighborFluxTag> NeighborFlux{};
  struct FaceDisplacementsTag {};
  static constexpr KernelName<FaceDisplacementsTag> FaceDisplacements{};
  struct PlasticityTag {};
  static constexpr KernelName<PlasticityTag> Plasticity{};
  struct SpongeTag {};
  static constexpr KernelName<SpongeTag> Sponge{};
  struct DrSpaceMapTag {};
  static constexpr KernelName<DrSpaceMapTag> DrSpaceMap{};
  // the traction that a fault hands its cells (see FaultHandsTraction)
  struct DrTractionTag {};
  static constexpr KernelName<DrTractionTag> DrTraction{};
  struct BoundaryConditionsTag {};
  static constexpr KernelName<BoundaryConditionsTag> BoundaryConditions{};
  // the time integrals of the neighbors of another configuration
  struct ConfigBoundaryTag {};
  static constexpr KernelName<ConfigBoundaryTag> ConfigBoundary{};
  // what a cell writes on its faces: the traces of its time integral, of its time derivatives, and
  // their sum over the steps of a neighbor that takes fewer
  struct FaceTraceTag {};
  static constexpr KernelName<FaceTraceTag> FaceTrace{};
  // the corrector of a face, from the two traces of the face
  struct FaceCorrectorTag {};
  static constexpr KernelName<FaceCorrectorTag> FaceCorrector{};
  // the part of the flux of a face in the trace of the cell alone (see OwnTraceFluxes)
  struct OwnTraceTag {};
  static constexpr KernelName<OwnTraceTag> OwnTrace{};
  // the correctors of the faces of a cell from the numbers of their waves (see FactoredFlux)
  struct FluxNumbersTag {};
  static constexpr KernelName<FluxNumbersTag> FluxNumbers{};
  // the correctors of the faces of a cell from the time integrals of its neighbors (see
  // ReadsNeighborIntegrals)
  struct NeighborIntegralsTag {};
  static constexpr KernelName<NeighborIntegralsTag> NeighborIntegrals{};
  // the inverse weight of the medium of a weight-adjusted cell (see WeightAdjustable)
  struct WeightAdjustTag {};
  static constexpr KernelName<WeightAdjustTag> WeightAdjust{};
};

/// The kind of a batch, for its ConditionalKey: neighbors that provide time derivatives, with the
/// same time step (`WithGtsDerivatives`) or a larger one (`WithLtsDerivatives`); cells that
/// accumulate their time integrals over several steps (`WithLtsBuffers`); or a boundary condition.
/// A kind is a bit; `None`, for batches without one, has all of them set.
enum struct ComputationKind : size_t {
  WithoutDerivatives = 1 << 0,
  WithDerivatives = 1 << 1,
  WithLtsDerivatives = 1 << 2,
  WithGtsDerivatives = 1 << 3,
  WithGtsBuffers = 1 << 4,
  WithLtsBuffers = 1 << 5,
  FreeSurfaceGravity = 1 << 6,
  Dirichlet = 1 << 7,
  Analytical = 1 << 8,
  WithSubsteps = 1 << 9,
  Count = 10,
  None = encodeAny(Count)
};

/// The kind of the faces of a batch, for its ConditionalKey. A kind is a bit, so that
/// `!FaceKinds::DynamicRupture` stands for all other faces; `None` has all bits set.
enum struct FaceKinds : size_t {
  Regular = 1 << 0,
  FreeSurface = 1 << 1,
  Outflow = 1 << 2,
  DynamicRupture = 1 << 3,
  Count = 4,
  None = encodeAny(Count)
};

/// The side of the cells whose faces a batch holds, for its ConditionalKey: 0 to `Count` - 1, or
/// `Any` for a batch of no particular one.
enum struct FaceId : size_t { Count = 4, Any = AllBits };
/// The relation of regular faces to the cell on their other side, for the ConditionalKey of a
/// batch: the side of the neighbor plus `PerFace` times the side of the cell, so that a side of the
/// cell has `PerFace` of the `Count` relations.
enum struct FaceRelations : size_t { PerFace = 4, Count = 16, Any = AllBits };
/// The relation of dynamic rupture faces to their cells, for the ConditionalKey of a batch: the
/// side of the cell, plus the number of sides if the cell lies on the minus side of the fault, so
/// that a side of the cell has `PerFace` of the `Count` relations.
enum struct DrFaceRelations : size_t { PerFace = 2, Count = 8, Any = AllBits };

} // namespace seissol::recording

#endif // SEISSOL_SRC_CORE_MEMORY_BATCH_ENCODEDCONSTANTS_H_
