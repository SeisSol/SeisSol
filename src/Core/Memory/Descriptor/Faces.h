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
 * The faces of cells that the wave propagation or a feature keeps data on (e.g. those of the
 * boundary conditions, or those of the free surface), in a storage of their own: each a face of a
 * cell of the storage of the cells (see LTS), in the layer of the same color as the one of its
 * cell, the faces of a layer in the order of their cells and sides. The owner of such a storage
 * registers its own variables besides these, and lays the faces out with
 * initializer::layoutFaces().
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

/// Whether a storage of faces holds the side `side` of the cell `cell` of the layer `layer` of the
/// storage of the cells.
using FaceSelector =
    std::function<bool(const LTS::Layer& layer, std::size_t cell, std::size_t side)>;

/**
 * Lays out the faces of the copy and interior cells of `cells` that `selects` selects in `faces`,
 * whose variables are registered (those of Faces among them): gives it the layers of `cells` and
 * their snapshots (see Storage::setSnapshots()), allocates the faces, and sets the position of the
 * cell and the side of each of them.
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
