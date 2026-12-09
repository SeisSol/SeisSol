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

#include <array>
#include <cstddef>
#include <cstdint>

namespace seissol {

// cell local information
struct CellLocalInformation {
  // types of the faces
  std::array<FaceType, Cell::NumFaces> faceTypes{};

  // mapping of the neighboring elements to the references element in relation to this element
  std::array<std::array<uint8_t, 2>, Cell::NumFaces> faceRelations{};

  // the configurations the face neighbors compute in (the maximum value if there is none)
  std::array<std::uint32_t, Cell::NumFaces> neighborConfigIds{};

  // LTS setup
  LtsSetup ltsSetup;

  // for every face, which of the two parametrisations of the face its traces are written in: 0
  // where this cell's own, 1 where the neighbor's, whose traces this cell then writes reflected
  // (see initializer::deriveTraceSides). Set for the cells of this rank.
  std::array<std::uint8_t, Cell::NumFaces> traceSides{};

  // plasticity enabled
  bool plasticityEnabled{false};

  // whether the cell lifts its fluxes without material into its flux buffer and applies the inverse
  // weight of its medium once they are all in (see WeightAdjustable). Set for the cells of this
  // rank; a ghost cell computes nothing here.
  bool weightAdjusted{false};

  // whether the cell is curved: then it is weight-adjusted with the weight J W, J its Jacobian
  // determinant (see initializer::CurvedCell), and forms its volume term in the split form (see
  // kernels::CurvedSplit). Set for the cells of this rank.
  bool curved{false};
};

// cell local information which is not needed during the main iterations, but only during setup and
// (maybe) output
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
