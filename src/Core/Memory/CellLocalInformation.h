// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_MEMORY_CELLLOCALINFORMATION_H_
#define SEISSOL_SRC_CORE_MEMORY_CELLLOCALINFORMATION_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Backmap.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace seissol {

/// What the time stepping needs to know of a cell besides its data: the types of its faces, how its
/// neighbors lie there and in which configuration they compute, and which buffers it and they
/// provide. A ghost cell knows the types of all its faces, but its neighbors only where it shares a
/// face with a cell of this rank.
struct CellLocalInformation {
  // types of the faces
  std::array<FaceType, Cell::NumFaces> faceTypes{};

  // per face: the side of the neighbor there, and the orientation of the face; the kernels need
  // the latter to be zero, which the numbering of the vertices of all cells ensures
  std::array<std::array<uint8_t, 2>, Cell::NumFaces> faceRelations{};

  // the configurations the face neighbors compute in (the maximum value if there is none)
  std::array<std::uint32_t, Cell::NumFaces> neighborConfigIds{};

  // LTS setup
  LtsSetup ltsSetup;

  // plasticity enabled
  bool plasticityEnabled{false};

  // whether the cell lifts its fluxes without material into its flux buffer and applies the inverse
  // weight of its medium once they are all in (see WeightAdjustable). Set for the cells of this
  // rank; a ghost cell computes nothing here.
  bool weightAdjusted{false};

  // a bit for every face whose flux has a part in the trace of the cell alone, on top of the one in
  // the jump of the two traces (see initializer::splitGodunovStates). Set with the flux matrices.
  std::uint8_t ownTraceFluxes{0};

  [[nodiscard]] bool hasOwnTraceFlux(std::size_t face) const {
    return ((static_cast<std::uint32_t>(ownTraceFluxes) >> face) & 1U) != 0;
  }

  // whether the numbers of the waves at the faces of the cell stand for its flux matrices, so that
  // a kernel of a device can take the correctors of its faces from them (see FactoredFlux). Set
  // with the flux matrices.
  bool factoredFlux{false};

  // whether the cell belongs to the sponge, in which the waves decay
  bool spongeEnabled{false};
};

/// Whether somebody reads the time derivatives of the cell: a neighbor or dynamic rupture their
/// traces, or integrals of these over the steps of the neighbor, which the cell writes on a face;
/// or the condition of the free surface with gravity the derivatives themselves, in the same step.
[[nodiscard]] inline bool needsDerivatives(const CellLocalInformation& cellInformation) {
  return cellInformation.ltsSetup.hasBuffer(BufferType::Derivatives) ||
         cellInformation.ltsSetup.hasBuffer(BufferType::SubstepIntegrals) ||
         std::ranges::find(cellInformation.faceTypes, FaceType::FreeSurfaceGravity) !=
             cellInformation.faceTypes.end();
}

/// Where a cell comes from and where it lies: its ids in the mesh, its layer, the positions of its
/// neighbors, its rank and its group. For the setup and the outputs; the time stepping hardly needs
/// it.
struct SecondaryCellLocalInformation {
  // global mesh ID
  std::size_t globalId{};

  // local mesh ID (for interior/copy) or position in the linearized ghost layer
  std::size_t meshId{};

  // simulation copy ID
  std::size_t copyId{};

  // storage positions of the face neighbors
  std::array<initializer::StoragePosition, Cell::NumFaces> faceNeighbors;

  // ID in layer
  std::size_t layerId{};

  // layer color
  std::size_t color{};

  // own config ID
  std::uint32_t configId{};

  // unique global id of the time cluster
  std::uint64_t clusterId{};

  // interior, ghost or copy layer cell
  HaloType halo{};

  // rank of the own cell
  int rank{-1};

  // cell group (for material parameters etc.)
  int group{0};

  // rank of all neighboring cells
  std::array<int, Cell::NumFaces> neighborRanks{};

  // duplicate id of own cell
  uint8_t duplicate{};
};

} // namespace seissol
#endif // SEISSOL_SRC_CORE_MEMORY_CELLLOCALINFORMATION_H_
