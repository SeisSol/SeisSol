// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Faces.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"

#include <cstddef>
#include <cstdint>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

void layoutFaces(const LTS::Storage& cells,
                 Storage& faces,
                 const std::vector<std::vector<FaceOfCell>>& facesOfLayer) {
  faces.setLayerCount(cells.getColorMap());
  // the data of the faces get read for the outputs as the data of their cells do
  faces.setSnapshots(cells.snapshots());
  faces.fixate();

  for (auto& faceLayer : faces.leaves()) {
    const auto& layerFaces = facesOfLayer.at(faceLayer.id());
    if (faceLayer.getIdentifier().halo == HaloType::Ghost && !layerFaces.empty()) {
      logError() << "A storage of faces got faces in a layer of ghost cells, which keeps no data.";
    }
    faceLayer.setNumberOfCells(layerFaces.size());
  }
  faces.allocateVariables();
  faces.touchVariables();

  // the position of a cell in the storage of all cells, as StorageBackmap counts it
  const auto* first = cells.var<LTS::SecondaryInformation>();
  std::vector<std::size_t> offsets(cells.getColorMap().size());
  for (const auto& layer : cells.leaves()) {
    offsets[layer.id()] = static_cast<std::size_t>(layer.var<LTS::SecondaryInformation>() - first);
  }
  for (auto& faceLayer : faces.leaves(LayerMask(Ghost))) {
    auto* cellPosition = faceLayer.var<Faces::CellPosition>();
    auto* faceSide = faceLayer.var<Faces::Side>();
    const auto& layerFaces = facesOfLayer[faceLayer.id()];
    for (std::size_t face = 0; face < layerFaces.size(); ++face) {
      const auto& position = layerFaces[face].cell;
      cellPosition[face] =
          StoragePosition(position.color, position.cell, offsets[position.color] + position.cell);
      faceSide[face] = layerFaces[face].side;
    }
  }
}

void layoutFaces(const LTS::Storage& cells, Storage& faces, const FaceSelector& selects) {
  const LayerMask ghostMask(Ghost);
  std::vector<std::vector<FaceOfCell>> facesOfLayer(cells.getColorMap().size());
  for (const auto& layer : cells.leaves(ghostMask)) {
    auto& layerFaces = facesOfLayer[layer.id()];
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        if (selects(layer, cell, side)) {
          layerFaces.push_back(FaceOfCell{.cell = StoragePosition(layer.id(), cell, 0),
                                          .side = static_cast<std::uint8_t>(side)});
        }
      }
    }
  }
  layoutFaces(cells, faces, facesOfLayer);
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
