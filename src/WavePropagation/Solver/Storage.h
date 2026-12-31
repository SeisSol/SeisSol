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
 * unknowns, their traces on the faces, the data of their integration, their materials, and the
 * mappings of their faces. The solvers add what they keep beyond that (see
 * `Solver/<solver>/Storage.h`). They belong to the copy and interior cells, and to the ghost cells
 * only where their descriptions say so.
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

/// The unknowns of a cell: the coefficients of its basis functions, on the host and on the device.
struct Dofs : public initializer::VariantVariable<DofsArray> {};
/// The unknowns of a ghost cell, for the outputs only: writer::DofSync fetches them to the host.
struct DofsHalo : public initializer::VariantVariable<DofsArray> {};
/// Per face, pointer to what the neighbor across it writes there for this cell, on the host: its
/// FaceBuffers of that face, in the reals of its own configuration; null at a boundary of the
/// domain and on a fault.
struct FaceNeighbors : public initializer::Variable<std::array<void*, Cell::NumFaces>> {};
/// What the predictor and the local integration of a cell read, on the host and on the device; see
/// LocalIntegrationData.
struct LocalIntegration : public initializer::VariantVariable<LocalIntegrationData> {};
/// What the neighbor integration of a cell reads, on the host and on the device; see
/// NeighboringIntegrationData.
struct NeighboringIntegration : public initializer::VariantVariable<NeighboringIntegrationData> {};
/// Per face towards a neighbor of another family in another configuration, pointer to what the face
/// keeps of the coupling of the two (see kernels::ConfigBoundary): in CouplingMatrices on the host;
/// null for the other faces. That is the coupling matrix, the contribution of the neighbor to the
/// Godunov state in the quantities of the cell; a companion keeps what the corrector of its own
/// that such a face takes applies at the points of it (kernels::CouplingLayout).
struct Coupling : public initializer::VariantVariable<FaceRealPtrs> {};
/// The matrices that Coupling and CouplingDevice point to, on the host and on the device.
struct CouplingMatrices : public initializer::VariantBucket<Real> {};
/// The material of a cell, of the type that its configuration sets, on the host. Ghost cells have
/// it as well.
struct MaterialData : public initializer::VariantVariable<model::MaterialOf> {};
/// The material of a cell at the points it is sampled at inside the cell, where the run samples it
/// (WavePropagationParameters::materialNodal); of the ghost cells as well, since a fault face reads
/// the material of both its cells at its own points, and one of them can sit on another rank.
struct NodalMaterialData : public initializer::VariantVariable<NodalMaterialArray> {};
/// Pointers to the MaterialData of a cell and of its neighbors, on the host; at a boundary of the
/// domain, the material of the cell takes the place of the neighbor's.
struct Material : public initializer::Variable<CellMaterialData> {};
/// Per face of a fault, what the cell takes from the dynamic rupture there, on the host; see
/// CellDRMapping.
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
/// The memory of the FaceTraces and FaceBuffers of the interior cells, on the host and on the
/// device; withBuffersOf() picks the bucket of a layer.
struct Buffers : public initializer::VariantBucket<Real> {};
/// As Buffers, of the copy and ghost cells: what MPI sends and receives, and what SEISSOL_USM_MPI
/// puts into unified memory (see AllocationPreset::TimebucketHalo).
struct BuffersHalo : public initializer::VariantBucket<Real> {};

/// Per face of a cell, the trace of its time integral over its step, which its own corrector reads
/// (see kernels::writeFaceTraces); in the bucket of its buffers, on the host. A ghost cell has
/// none.
struct FaceTraces : public initializer::VariantVariable<FaceRealPtrs> {};
/// Per face of a cell, what it writes there for the neighbor across the face (see
/// LtsSetup::faceBuffer), in the bucket of its buffers, on the host: its FaceTraces where the
/// neighbor runs at the same time step, the traces summed over its steps where the neighbor takes a
/// larger one, the traces of its time derivatives where the neighbor takes a smaller one or the
/// face is on a fault, and none at a boundary. A ghost cell has only what its neighbors read of it.
/// FaceNeighbors points to the FaceBuffers of the neighbor on the same face.
struct FaceBuffers : public initializer::VariantVariable<FaceRealPtrs> {};
/// As FaceTraces, to the memory of the device. The pointers themselves lie on the host, for the
/// recorders of the batches, and are valid in a build for a device only.
struct FaceTracesDevice : public initializer::VariantVariable<FaceRealPtrs> {};
/// As FaceBuffers, on the device; see FaceTracesDevice.
struct FaceBuffersDevice : public initializer::VariantVariable<FaceRealPtrs> {};
/// A trace of zeros, which the corrector of a face without a neighbor reads as the neighbor's (see
/// kernels::applyFaceCorrectors), or a time integral of zeros where it reads those of the neighbors
/// (kernels::ZeroTraceSize). One per layer.
struct ZeroFaceTrace : public initializer::VariantBucket<Real> {};

/// As FaceNeighbors, on the device; see FaceTracesDevice.
struct FaceNeighborsDevice : public initializer::Variable<std::array<void*, Cell::NumFaces>> {};
/// As Coupling, on the device; see FaceTracesDevice.
struct CouplingDevice : public initializer::VariantVariable<FaceRealPtrs> {};
/// As DRMapping, on the device; see FaceTracesDevice.
struct DRMappingDevice : public initializer::VariantVariable<FaceDRMappings> {};

/// What the energy output reads of the material of a cell besides its MaterialData, computed once
/// at the setup (see model::EnergyCompute); on the host.
struct EnergyData : public initializer::VariantVariable<EnergyDataOf> {};

/// Scratch memory of the device for the time integrals of the cells, from which they write their
/// traces, and after that in the neighbor integration, for the traces over the step of a cell of
/// the neighbors that take a larger one. Where the correctors read integrals instead of traces, it
/// has these as well, and keeps them for that (recording::IntegralExchange).
struct IntegratedDofsScratch : public initializer::VariantScratchpad<Real> {};
/// Scratch memory of the device for the evolution of the cells, of which they keep traces only.
struct DerivativesScratch : public initializer::VariantScratchpad<Real> {};
/// Scratch memory of the device: per face of a free surface with gravity, what one kernel leaves
/// there for another one (kernels::LocalBoundary::SurfaceScratchSize): the traces of the time
/// derivatives of the cell, or the displacement along the normal at the nodes, integrated over the
/// time step.
struct SurfaceScratch : public initializer::VariantScratchpad<Real> {};
/// Scratch memory in a build for a device: per face of an analytical boundary, the state behind it
/// at the nodes, integrated over the time step; the host evaluates it, and the device reads it.
struct AnalyticScratch : public initializer::VariantScratchpad<Real> {};

/// Scratch memory of the device for the traces of the neighbors of other configurations: in their
/// configuration, in the canonical form, and converted (see kernels::ConfigBoundary); in bytes, as
/// they mix reals.
struct ConfigBoundaryScratch : public initializer::Scratchpad<std::uint8_t> {};

/// The time integral of the unknowns since the start of the simulation, on the host and on the
/// device, for the wave field outputs that ask for it; without memory if none does.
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
    storage.add<SurfaceScratch>(LayerMask(), Alignment, mode);
    storage.add<AnalyticScratch>(LayerMask(), Alignment, AllocationMode::HostDevicePinned);
    storage.add<ConfigBoundaryScratch>(LayerMask(), Alignment, mode);
  }
}

} // namespace seissol::LTS

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STORAGE_H_
