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
#include "WavePropagation/Solver/CellData.h"
// the variables of the solvers that keep some for themselves, as the build gathers them
// (src/configprint.cmake)
#include "SolverStorage.h" // IWYU pragma: export

#include <array>
#include <cstdint>
#include <functional>
#include <utility>

/**
 * The variables of the cells of the wave propagation in the storage of the cells (see LTS): their
 * unknowns, their buffers and derivatives, the data of their integration, their materials, and the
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
using FaceBoundaryMappings = std::array<CellBoundaryMapping<Cfg>, Cell::NumFaces>;
template <typename Cfg>
using EnergyDataOf = model::MaterialOf<Cfg>::template EnergyData<Cfg>;

/// The unknowns of a cell: the coefficients of its basis functions, on the host and on the device.
struct Dofs : public initializer::VariantVariable<DofsArray> {};
/// The unknowns of a ghost cell, for the outputs only: writer::DofSync fetches them to the host.
struct DofsHalo : public initializer::VariantVariable<DofsArray> {};
/// Pointer to the time integral of the unknowns over the last time step, which the neighbors with
/// the same step read: in Buffers or BuffersHalo on the host, null if the cell keeps none (see
/// LtsSetup::hasBuffer()). Ghost cells have it as well.
struct StepIntegrals : public initializer::VariantVariable<RealPtr> {};
/// As StepIntegrals, to the integral over all steps since the last reset, which the neighbors with
/// a larger step read.
struct AccumulatedIntegrals : public initializer::VariantVariable<RealPtr> {};
/// As StepIntegrals, to the evolution of the unknowns over the last step in the form that the
/// solver of the cell gives it, which the neighbors with a smaller step and the dynamic rupture
/// read.
struct Derivatives : public initializer::VariantVariable<RealPtr> {};
/// Per face, pointer to what the neighbor provides there (see LtsSetup::neighborBuffer()): its
/// StepIntegrals, AccumulatedIntegrals or Derivatives on the host, in the reals of its own
/// configuration; null without a neighbor.
struct FaceNeighbors : public initializer::Variable<std::array<void*, Cell::NumFaces>> {};
/// What the predictor and the local integration of a cell read, on the host and on the device; see
/// LocalIntegrationData.
struct LocalIntegration : public initializer::VariantVariable<LocalIntegrationData> {};
/// What the neighbor integration of a cell reads, on the host and on the device; see
/// NeighboringIntegrationData.
struct NeighboringIntegration : public initializer::VariantVariable<NeighboringIntegrationData> {};
/// Per face towards a neighbor of another family in another configuration, pointer to the coupling
/// matrix of the face, the contribution of the neighbor to the Godunov state in the quantities of
/// the cell (see kernels::ConfigBoundary): in CouplingMatrices on the host; null for the other
/// faces.
struct Coupling : public initializer::VariantVariable<FaceRealPtrs> {};
/// The matrices that Coupling and CouplingDevice point to, on the host and on the device.
struct CouplingMatrices : public initializer::VariantBucket<Real> {};
/// The material of a cell, of the type that its configuration sets, on the host. Ghost cells have
/// it as well.
struct MaterialData : public initializer::VariantVariable<model::MaterialOf> {};
/// Pointers to the MaterialData of a cell and of its neighbors, on the host; at a boundary of the
/// domain, the material of the cell takes the place of the neighbor's.
struct Material : public initializer::Variable<CellMaterialData> {};
/// Per face of a fault, what the cell takes from the dynamic rupture there, on the host; see
/// CellDRMapping.
struct DRMapping : public initializer::VariantVariable<FaceDRMappings> {};
/// Per face, where the data of its boundary condition lie on the host, if it has any; see
/// CellBoundaryMapping.
struct BoundaryMapping : public initializer::VariantVariable<FaceBoundaryMappings> {};
/// Per face, pointer to its displacement (m) in SurfaceLTS::DisplacementDofs on the host; null if
/// the face keeps none (see requiresDisplacement()).
struct FaceDisplacements : public initializer::VariantVariable<FaceRealPtrs> {};
/// The memory of the StepIntegrals, AccumulatedIntegrals and Derivatives of the interior cells, on
/// the host and on the device; withBuffersOf() picks the bucket of a layer.
struct Buffers : public initializer::VariantBucket<Real> {};
/// As Buffers, of the copy and ghost cells: what MPI sends and receives, and what SEISSOL_USM_MPI
/// puts into unified memory (see AllocationPreset::TimebucketHalo).
struct BuffersHalo : public initializer::VariantBucket<Real> {};

/// As StepIntegrals, to the memory of the device. The pointers themselves lie on the host, for the
/// recorders of the batches, and are valid in a build for a device only.
struct StepIntegralsDevice : public initializer::VariantVariable<RealPtr> {};
/// As AccumulatedIntegrals, on the device; see StepIntegralsDevice.
struct AccumulatedIntegralsDevice : public initializer::VariantVariable<RealPtr> {};
/// As Derivatives, on the device; see StepIntegralsDevice.
struct DerivativesDevice : public initializer::VariantVariable<RealPtr> {};
/// As FaceNeighbors, on the device; see StepIntegralsDevice.
struct FaceNeighborsDevice : public initializer::Variable<std::array<void*, Cell::NumFaces>> {};
/// As FaceDisplacements, on the device; see StepIntegralsDevice.
struct FaceDisplacementsDevice : public initializer::VariantVariable<FaceRealPtrs> {};
/// As Coupling, on the device; see StepIntegralsDevice.
struct CouplingDevice : public initializer::VariantVariable<FaceRealPtrs> {};
/// As DRMapping, on the device; see StepIntegralsDevice.
struct DRMappingDevice : public initializer::VariantVariable<FaceDRMappings> {};
/// As BoundaryMapping, on the device; see StepIntegralsDevice.
struct BoundaryMappingDevice : public initializer::VariantVariable<FaceBoundaryMappings> {};

/// What the energy output reads of the material of a cell besides its MaterialData, computed once
/// at the setup (see model::EnergyCompute); on the host.
struct EnergyData : public initializer::VariantVariable<EnergyDataOf> {};

/// Scratch memory of the device for the time integrals that nobody keeps: of the cells without
/// StepIntegrals in the local integration, and of the neighbors that provide Derivatives in the
/// neighbor integration.
struct IntegratedDofsScratch : public initializer::VariantScratchpad<Real> {};
/// Scratch memory of the device for the evolution of the cells that keep no Derivatives.
struct DerivativesScratch : public initializer::VariantScratchpad<Real> {};
/// Scratch memory of the device: per face of a free surface with gravity, its displacement along
/// the normal at the nodes, integrated over the time step (not an average).
struct NodalAvgDisplacements : public initializer::VariantScratchpad<Real> {};
/// Scratch memory in a build for a device: per face of an analytical boundary, the state behind it
/// at the nodes, integrated over the time step; the host evaluates it, and the device reads it.
struct AnalyticScratch : public initializer::VariantScratchpad<Real> {};

/// Scratch memory of the device for the time integrals of the neighbors of other configurations: in
/// their configuration, in the canonical form, and converted (see kernels::ConfigBoundary); in
/// bytes, as they mix reals.
struct ConfigBoundaryScratch : public initializer::Scratchpad<std::uint8_t> {};

/// The time integral of the unknowns since the start of the simulation, on the host and on the
/// device, for the wave field outputs that ask for it; without memory if none does.
struct Integrals : public initializer::VariantVariable<DofsArray> {};

/// Calls `function` with the bucket that holds the buffers and derivatives of the cells of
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

  storage.add<StepIntegrals>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<AccumulatedIntegrals>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
  storage.add<Derivatives>(
      LayerMask(), Alignment, allocationModeWP(AllocationPreset::TimedofsConstant), true);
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
  storage.add<Material>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<DRMapping>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::Constant), true);
  storage.add<BoundaryMapping>(
      LayerMask(Ghost), Alignment, allocationModeWP(AllocationPreset::Constant), true);
  storage.add<FaceDisplacements>(LayerMask(Ghost), PagesizeHeap, AllocationMode::HostOnly, true);

  // TODO(David): remove/rename "constant" flag (the data is temporary; and copying it for IO is
  // handled differently)
  storage.add<Buffers>(LayerMask(Ghost) | LayerMask(Copy),
                       PagesizeHeap,
                       allocationModeWP(AllocationPreset::Timebucket),
                       true);
  storage.add<BuffersHalo>(
      LayerMask(Interior), PagesizeHeap, allocationModeWP(AllocationPreset::TimebucketHalo), true);

  storage.add<StepIntegralsDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<AccumulatedIntegralsDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<DerivativesDevice>(LayerMask(), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceDisplacementsDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<CouplingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<FaceNeighborsDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<DRMappingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<BoundaryMappingDevice>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);

  storage.add<EnergyData>(LayerMask(Ghost), Alignment, AllocationMode::HostOnly, true);
  storage.add<Integrals>(integralMask, Alignment, allocationModeWP(AllocationPreset::Dofs));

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
