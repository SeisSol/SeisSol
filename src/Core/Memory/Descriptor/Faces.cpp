// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Faces.h"

#include "Core/Common/Constants.h"
#include "Core/Common/Iterator.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::initializer {

void layoutFaces(const LTS::Storage& cells, Storage& faces, const FaceSelector& selects) {
  const LayerMask ghostMask(Ghost);

  faces.setLayerCount(cells.getColorMap());
  // the data of the faces get read for the outputs as the data of their cells do
  faces.setSnapshots(cells.snapshots());
  faces.fixate();

  for (auto [layer, faceLayer] : common::zip(cells.leaves(ghostMask), faces.leaves(ghostMask))) {
    // (with OpenMP enabled, Clang 18 does not let a parallel region capture a structured binding)
    const auto& cellLayer = layer;
    const auto cellCount = cellLayer.size();
    std::size_t faceCount = 0;
#pragma omp parallel for schedule(static) reduction(+ : faceCount)
    for (std::size_t cell = 0; cell < cellCount; ++cell) {
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        if (selects(cellLayer, cell, side)) {
          ++faceCount;
        }
      }
    }
    faceLayer.setNumberOfCells(faceCount);
  }
  faces.allocateVariables();
  faces.touchVariables();

  // the position of a cell in the storage of all cells, as StorageBackmap counts it
  const auto* first = cells.var<LTS::SecondaryInformation>();
  for (auto [layer, faceLayer] : common::zip(cells.leaves(ghostMask), faces.leaves(ghostMask))) {
    const auto offset = static_cast<std::size_t>(layer.var<LTS::SecondaryInformation>() - first);
    auto* cellPosition = faceLayer.var<Faces::CellPosition>();
    auto* faceSide = faceLayer.var<Faces::Side>();
    std::size_t face = 0;
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        if (selects(layer, cell, side)) {
          cellPosition[face] = StoragePosition(layer.id(), cell, offset + cell);
          faceSide[face] = static_cast<std::uint8_t>(side);
          ++face;
        }
      }
    }
    assert(face == faceLayer.size());
  }
}

std::vector<std::size_t>
    faceIdentifiers(const LTS::Storage& cells, const Storage& faces, std::size_t copyCount) {
  const LayerMask ghostMask(Ghost);
  std::vector<std::size_t> identifiers;
  identifiers.reserve(faces.size(ghostMask));
  for (const auto& faceLayer : faces.leaves(ghostMask)) {
    const auto* cellPosition = faceLayer.var<Faces::CellPosition>();
    const auto* faceSide = faceLayer.var<Faces::Side>();
    for (std::size_t face = 0; face < faceLayer.size(); ++face) {
      // the global id rather than the id of the cell in the mesh: that one is local to a rank, and
      // a restart may distribute the cells differently
      const auto& cell = cells.lookup<LTS::SecondaryInformation>(cellPosition[face]);
      identifiers.push_back((cell.globalId * Cell::NumFaces + faceSide[face]) * copyCount +
                            cell.copyId);
    }
  }
  return identifiers;
}

} // namespace seissol::initializer
