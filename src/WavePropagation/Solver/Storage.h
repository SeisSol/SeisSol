// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STORAGE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
// the variables of the solvers that keep some for themselves, as the build gathers them
// (src/configprint.cmake)
#include "SolverStorage.h" // IWYU pragma: export

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <utility>

/**
 * The variables of the cells of the wave propagation in the storage of the cells (see LTS): their
 * unknowns, their buffers and derivatives, the data of their integration, their materials, and the
 * mappings of their faces. The solvers add what they keep beyond that (see
 * Solver/<solver>/Storage.h).
 */
namespace seissol::LTS {

// The unknowns of a cell and what is derived from them are held in the reals and the layout of
// the configuration of their layer.
template <typename Cfg>
using DofsArray = Real<Cfg>[tensor::Q<Cfg>::size()];
template <typename Cfg>
using RealPtr = Real<Cfg>*;
template <typename Cfg>
using FaceRealPtrs = std::array<Real<Cfg>*, Cell::NumFaces>;
// The data of the integration, the material and the mappings of the faces of a cell are those
// of the configuration of its layer as well.
template <typename Cfg>
using FaceDRMappings = std::array<CellDRMapping<Cfg>, Cell::NumFaces>;
template <typename Cfg>
using EnergyDataOf = model::MaterialOf<Cfg>::template EnergyData<Cfg>;
// (one real where the configuration has no flux buffer, as a variable needs a size)
template <typename Cfg>
using FluxBufferArray = Real<Cfg>[zeroGuard(kernels::size<tensor::fluxBuffer<Cfg>>())];
/// How many points the material of a cell of the configuration `Cfg` is sampled at inside it (see
/// NodalPointGenerator::materialPoints).
template <typename Cfg>
constexpr std::size_t MaterialNodes = tensor::materialNodes<Cfg>::Shape[0];
template <typename Cfg>
using NodalMaterialArray = std::array<model::MaterialOf<Cfg>, MaterialNodes<Cfg>>;

struct Dofs : public initializer::VariantVariable<DofsArray> {};
struct DofsHalo : public initializer::VariantVariable<DofsArray> {};
// What the neighbor across each face writes there for this cell: its FaceBuffers of that face (see
// FaceTraces), in the reals of its own configuration.
struct FaceNeighbors : public initializer::Variable<std::array<void*, Cell::NumFaces>> {};
struct LocalIntegration : public initializer::VariantVariable<LocalIntegrationData> {};
struct NeighboringIntegration : public initializer::VariantVariable<NeighboringIntegrationData> {};
// per face towards a neighbor of another family in another configuration: the coupling matrix
// of the face, the contribution of the neighbor to the Godunov state in the quantities of the
// cell (see kernels::ConfigBoundary), in the bucket CouplingMatrices; null for the other faces
struct Coupling : public initializer::VariantVariable<FaceRealPtrs> {};
struct CouplingMatrices : public initializer::VariantBucket<Real> {};
struct MaterialData : public initializer::VariantVariable<model::MaterialOf> {};
/// The material of a cell at the points it is sampled at inside the cell, where the run samples it
/// (WavePropagationParameters::materialNodal); of the ghost cells as well, since a fault face reads
/// the material of both its cells at its own points, and one of them can sit on another rank.
struct NodalMaterialData : public initializer::VariantVariable<NodalMaterialArray> {};
struct Material : public initializer::Variable<CellMaterialData> {};
struct DRMapping : public initializer::VariantVariable<FaceDRMappings> {};
/// Where the data of the boundary condition of each face of a cell is, where its face type keeps
/// any (see Boundary): the index of the face among those of its type in the layer of the same color
/// of their storage; NoBoundarySlot for the others.
struct BoundarySlots : public initializer::Variable<std::array<std::uint32_t, Cell::NumFaces>> {};
inline constexpr std::uint32_t NoBoundarySlot = std::numeric_limits<std::uint32_t>::max();
/// Where the displacement of each face of a cell is kept, where the face keeps one (the free
/// surface, with or without gravity, and the sides of an elastic-acoustic interface, see
/// SurfaceLTS): the index of the face among those of the storage of the surface in the layer of the
/// same color; NoSurfaceSlot for the others.
struct SurfaceSlots : public initializer::Variable<std::array<std::uint32_t, Cell::NumFaces>> {};
inline constexpr std::uint32_t NoSurfaceSlot = std::numeric_limits<std::uint32_t>::max();
// The traces of the cells on their faces and what they write there for their neighbors (see
// FaceTraces and FaceBuffers): of the interior in Buffers; of the copy and ghost layers, which MPI
// sends and receives, in BuffersHalo, which SEISSOL_USM_MPI makes unified memory (see
// AllocationPreset::TimebucketHalo). withBuffersOf() picks the one of a layer.
struct Buffers : public initializer::VariantBucket<Real> {};
struct BuffersHalo : public initializer::VariantBucket<Real> {};

// The traces of a cell on its faces (see kernels::writeFaceTraces), in the bucket of its buffers:
// on each face, the trace of its time integral over its step, which its own corrector reads
// (FaceTraces), and what it writes there for the neighbor across the face (FaceBuffers, see
// LtsSetup::faceBuffer): the same trace where the neighbor runs at the same time step, the traces
// summed over its steps where the neighbor takes a larger one, the traces of its time derivatives
// where the neighbor takes a smaller one or the face is on a fault, and none at a boundary. A ghost
// cell has only what its neighbors read of it. FaceNeighbors points to the FaceBuffers of the
// neighbor on the same face.
struct FaceTraces : public initializer::VariantVariable<FaceRealPtrs> {};
struct FaceBuffers : public initializer::VariantVariable<FaceRealPtrs> {};
struct FaceTracesDevice : public initializer::VariantVariable<FaceRealPtrs> {};
struct FaceBuffersDevice : public initializer::VariantVariable<FaceRealPtrs> {};
/// A trace of zeros, which the corrector of a face without a neighbor reads as the neighbor's (see
/// kernels::applyFaceCorrectors). One per layer.
struct ZeroFaceTrace : public initializer::VariantBucket<Real> {};
/// The operators of the two sides of a face, the identity and the reflection, laid out as the
/// device kernels that take the side of a face as data read them (tensor::traceSide); a cell points
/// each of its faces to the one of the side it is on there (CellLocalInformation::traceSides). One
/// pair per layer, on a device only.
struct TraceSideOperators : public initializer::VariantBucket<Real> {};

struct FaceNeighborsDevice : public initializer::Variable<std::array<void*, Cell::NumFaces>> {};
struct CouplingDevice : public initializer::VariantVariable<FaceRealPtrs> {};
struct DRMappingDevice : public initializer::VariantVariable<FaceDRMappings> {};

struct EnergyData : public initializer::VariantVariable<EnergyDataOf> {};

struct IntegratedDofsScratch : public initializer::VariantScratchpad<Real> {};
struct DerivativesScratch : public initializer::VariantScratchpad<Real> {};
struct NodalAvgDisplacements : public initializer::VariantScratchpad<Real> {};
struct AnalyticScratch : public initializer::VariantScratchpad<Real> {};

// the time integrals of the neighbors of other configurations, in their configuration, in the
// canonical form, and converted (see kernels::ConfigBoundary); in bytes, as they mix reals
struct ConfigBoundaryScratch : public initializer::Scratchpad<std::uint8_t> {};

struct Integrals : public initializer::VariantVariable<DofsArray> {};

/// What the faces of a weight-adjusted cell lift without material within one step, until the cell
/// applies the inverse weight of its medium to it (see WeightAdjustable). It has the shape of what
/// the faces lift into: the field, or the extended field of a solver that keeps the memory
/// variables apart. Every cell has one where a cell can be weight-adjusted; one that is not leaves
/// it alone.
struct FluxBuffer : public initializer::VariantVariable<FluxBufferArray> {};

/// Calls `function` with the bucket that holds the traces and face buffers of the cells of
/// `layer`: Buffers in the interior, BuffersHalo in the copy and ghost layers.
template <typename F>
void withBuffersOf(const Layer& layer, F&& function) {
  if (layer.getIdentifier().halo == HaloType::Interior) {
    std::invoke(std::forward<F>(function), Buffers{});
  } else {
    std::invoke(std::forward<F>(function), BuffersHalo{});
  }
}

/// Adds the variables of the cells of the wave propagation to `storage`, before it gets
/// allocated; with those of the core (see addTo()).
inline void addWavePropagation(Storage& storage, const SimulationSettings& settings) {
  using namespace initializer;
  LayerMask integralMask;
  if (settings.integrate) {
    integralMask = LayerMask(Ghost);
  } else {
    integralMask = LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior);
  }

  storage.add<Dofs>(LayerMask(Ghost), PagesizeHeap, allocationModeWP(AllocationPreset::Dofs));
  storage.add<DofsHalo>(LayerMask(Copy) | LayerMask(Interior),
                        PagesizeHeap,
                        allocationModeWP(AllocationPreset::Dofs));

  // what the solvers keep for themselves
  addSolverStorage(storage);

  storage.add<FaceNeighbors>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<LocalIntegration>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<NeighboringIntegration>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<Coupling>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<CouplingMatrices>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<MaterialData>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<NodalMaterialData>(settings.materialNodal
                                     ? LayerMask()
                                     : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior),
                                 Alignment,
                                 AllocationMode::HostOnly,
                                 true);
  storage.add<Material>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<DRMapping>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::Constant), true);
  storage.add<BoundarySlots>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<SurfaceSlots>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);

  // TODO(David): remove/rename "constant" flag (the data is temporary; and copying it for IO is
  // handled differently)
  storage.add<Buffers>(LayerMask(Ghost) | LayerMask(Copy),
                       PagesizeHeap,
                       allocationModeWP(AllocationPreset::Timebucket),
                       true);
  storage.add<BuffersHalo>(
      LayerMask(Interior), PagesizeHeap, allocationModeWP(AllocationPreset::TimebucketHalo), true);
  storage.add<FaceTraces>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<FaceBuffers>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<FaceTracesDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceBuffersDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  // read by the kernels on the device as well: ConstantShared, which a device build allocates there
  // (Constant stays on the host)
  storage.add<ZeroFaceTrace>(
      LayerMask(Ghost), PagesizeHeap, allocationModeWP(AllocationPreset::ConstantShared), true);
  storage.add<TraceSideOperators>(
      LayerMask(Ghost), PagesizeHeap, allocationModeWP(AllocationPreset::ConstantShared), true);

  storage.add<CouplingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceNeighborsDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<DRMappingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);

  storage.add<EnergyData>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<Integrals>(integralMask, Alignment, allocationModeWP(AllocationPreset::Dofs));
  // the flux buffers, where a cell of this rank is weight-adjusted
  storage.add<FluxBuffer>(AnyWeightAdjustable && settings.weightAdjusted
                              ? LayerMask(Ghost)
                              : LayerMask(Ghost) | LayerMask(Copy) | LayerMask(Interior),
                          PagesizeHeap,
                          allocationModeWP(AllocationPreset::Dofs));

  if constexpr (isDeviceOn()) {
    const auto mode = AllocationMode::DeviceOnly;

    storage.add<IntegratedDofsScratch>(LayerMask(), Alignment, mode);
    storage.add<DerivativesScratch>(LayerMask(), Alignment, mode);
    storage.add<NodalAvgDisplacements>(LayerMask(), Alignment, mode);
    storage.add<AnalyticScratch>(LayerMask(), Alignment, AllocationMode::HostDevicePinned);
    storage.add<ConfigBoundaryScratch>(LayerMask(), Alignment, mode);
  }
}

} // namespace seissol::LTS

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STORAGE_H_
