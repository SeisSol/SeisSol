// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_MEMORY_DESCRIPTOR_FACES_H_
#define SEISSOL_SRC_CORE_MEMORY_DESCRIPTOR_FACES_H_

#include "Alignment.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <vector>

namespace seissol {

/**
 * The faces of cells that the wave propagation or a feature keeps data on, in a storage of their
 * own with the layers of the storage of the cells (see LTS): each a face of a cell of that storage,
 * its side. A face of one cell (e.g. of a boundary condition, or of the free surface) lies in the
 * layer of its cell; a face between two cells (e.g. of a fault) is the face of one of them, e.g. of
 * its plus side, which may be a ghost cell, and lies in the layer its owner decides (for a fault:
 * that of the copy cells where one of its sides is a ghost). The owner of such a storage registers
 * its own variables besides these, and lays the faces out with initializer::layoutFaces().
 */
struct Faces {
  //! where the cell of a face is in the storage of the cells
  struct CellPosition : public initializer::Variable<initializer::StoragePosition> {};
  //! which side of its cell a face is
  struct Side : public initializer::Variable<std::uint8_t> {};

  /// Registers the variables of the faces (on the host) in `storage`.
  static void addTo(initializer::Storage& storage) {
    const initializer::LayerMask mask(Ghost);
    storage.add<CellPosition>(mask, Alignment, initializer::AllocationMode::HostOnly);
    storage.add<Side>(mask, Alignment, initializer::AllocationMode::HostOnly);
  }
};

namespace initializer {

/// A face in a storage of faces: the side `side` of the cell at `cell` in the storage of the cells.
struct FaceOfCell {
  StoragePosition cell;
  std::uint8_t side{};
};

/**
 * Lays out the faces `facesOfLayer` in `faces`, whose variables are registered (those of Faces
 * among them): those of each layer (by its color in `cells`) in their order there; a layer of ghost
 * cells gets none, as it keeps no data of faces. Gives `faces`
 * the layers of `cells` and their snapshots (see Storage::setSnapshots()), allocates the faces,
 * and sets the position of the cell and the side of each of them.
 */
void layoutFaces(const LTS::Storage& cells,
                 Storage& faces,
                 const std::vector<std::vector<FaceOfCell>>& facesOfLayer);

/// Whether a storage of faces holds the side `side` of the cell `cell` of the layer `layer` of the
/// storage of the cells.
using FaceSelector =
    std::function<bool(const LTS::Layer& layer, std::size_t cell, std::size_t side)>;

/**
 * Lays out the faces of the copy and interior cells of `cells` that `selects` selects in `faces`
 * (see the other layoutFaces()): the faces of a layer of cells in the layer of the same color, in
 * the order of their cells and sides.
 */
void layoutFaces(const LTS::Storage& cells, Storage& faces, const FaceSelector& selects);

/**
 * The identifiers of the faces of `faces` (laid out with layoutFaces() from `cells`) in the order
 * of the storage, which do not depend on how the cells are distributed over the ranks, e.g. for
 * the checkpoints: by the global id of the cell of a face, its side, and its copy of the
 * `copyCount` copies of the cells.
 */
std::vector<std::size_t>
    faceIdentifiers(const LTS::Storage& cells, const Storage& faces, std::size_t copyCount);

} // namespace initializer

} // namespace seissol

#endif // SEISSOL_SRC_CORE_MEMORY_DESCRIPTOR_FACES_H_
