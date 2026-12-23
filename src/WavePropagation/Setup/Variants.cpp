// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Setup/Variants.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Typedefs.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// What the neighbour of the cell `cell` across its face `face` has: its variant and whether its
/// material varies, from the cells of this rank or from the ghost metadata.
struct Neighbor {
  bool exists{false};
  std::uint8_t variant{0};
  bool materialVaries{false};
};

Neighbor neighborOf(const geometry::MeshReader& meshReader, std::size_t cell, std::size_t face) {
  const auto& element = meshReader.getElements()[cell];
  if (element.neighbors[face].hasValue()) {
    const auto& neighbor = meshReader.getElements()[element.neighbors[face].value()];
    return {.exists = true, .variant = neighbor.variant, .materialVaries = neighbor.materialVaries};
  }
  const auto rank = element.neighborRanks[face];
  if (rank != Mpi::mpi.rank()) {
    const auto& ghost = meshReader.getGhostlayerMetadata().at(rank)[element.mpiIndices[face]];
    return {.exists = true,
            .variant = static_cast<std::uint8_t>(ghost.variant),
            .materialVaries = ghost.materialVaries != 0};
  }
  return {};
}

} // namespace

void closeVariants(geometry::MeshReader& meshReader) {
  const auto& elements = meshReader.getElements();
  std::vector<std::uint8_t> variants(elements.size());

  // the neighbours of the cells whose material varies inside them: through the regular faces,
  // periodic ones among them; a fault face is the next step, the other faces have no neighbour
  std::size_t promoted = 0;
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    auto variant = elements[cell].variant;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (elements[cell].boundaries[face] != FaceType::Regular) {
        continue;
      }
      const auto neighbor = neighborOf(meshReader, cell, face);
      if (neighbor.exists && neighbor.materialVaries) {
        variant = std::max(variant, static_cast<std::uint8_t>(OperatorVariant::Nodal));
      }
    }
    promoted += variant != elements[cell].variant ? 1 : 0;
    variants[cell] = variant;
  }
  meshReader.setVariants(variants);
  meshReader.exchangeGhostlayerMetadata();

  // the two sides of every fault face the higher of their variants, until nothing changes: a cell
  // may lie on a fault with several faces
  bool changed = true;
  while (changed) {
    changed = false;
    for (std::size_t cell = 0; cell < elements.size(); ++cell) {
      auto variant = elements[cell].variant;
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if (elements[cell].boundaries[face] != FaceType::DynamicRupture) {
          continue;
        }
        const auto neighbor = neighborOf(meshReader, cell, face);
        if (neighbor.exists) {
          variant = std::max(variant, neighbor.variant);
        }
      }
      if (variant != elements[cell].variant) {
        changed = true;
        ++promoted;
      }
      variants[cell] = variant;
    }
    meshReader.setVariants(variants);
    meshReader.exchangeGhostlayerMetadata();
    changed = Mpi::mpi.allreduce(changed ? 1 : 0, MPI_MAX) != 0;
  }

  std::size_t counts[3] = {0, 0, 0};
  for (const auto& element : elements) {
    ++counts[std::min<std::size_t>(element.variant, 2)];
  }
  const auto standard = Mpi::mpi.allreduce(counts[0], MPI_SUM);
  const auto nodal = Mpi::mpi.allreduce(counts[1], MPI_SUM);
  const auto curved = Mpi::mpi.allreduce(counts[2], MPI_SUM);
  if (nodal + curved > 0) {
    const auto globalPromoted = Mpi::mpi.allreduce(promoted, MPI_SUM);
    // what the cells need; a companion chosen for a mesh group gives its cells at least its own
    logInfo() << "Cells that need a companion of their configuration:" << nodal
              << "the nodal one (the material varies inside them, or next to them)," << curved
              << "the curved one;" << standard << "need none." << globalPromoted
              << "of them for their neighbours.";
  }
}

} // namespace seissol::initializer
