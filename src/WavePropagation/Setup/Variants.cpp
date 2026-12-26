// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Setup/Variants.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Common/Typedefs.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Parallel/MPI.h"
#include "WavePropagation/Solver/ConfigBoundary.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <mpi.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

/// What the neighbour of the cell `cell` across its face `face` has: its mesh group, its variant,
/// its lower order and whether its material varies, from the cells of this rank or from the ghost
/// metadata.
struct Neighbor {
  bool exists{false};
  int group{0};
  std::uint8_t variant{0};
  std::uint8_t lowerOrder{0};
  bool materialVaries{false};
};

Neighbor neighborOf(const geometry::MeshReader& meshReader, std::size_t cell, std::size_t face) {
  const auto& element = meshReader.getElements()[cell];
  if (element.neighbors[face].hasValue()) {
    const auto& neighbor = meshReader.getElements()[element.neighbors[face].value()];
    return {.exists = true,
            .group = neighbor.group,
            .variant = neighbor.variant,
            .lowerOrder = neighbor.lowerOrder,
            .materialVaries = neighbor.materialVaries};
  }
  const auto rank = element.neighborRanks[face];
  if (rank != Mpi::mpi.rank()) {
    const auto& ghost = meshReader.getGhostlayerMetadata().at(rank)[element.mpiIndices[face]];
    return {.exists = true,
            .group = ghost.group,
            .variant = static_cast<std::uint8_t>(ghost.variant),
            .lowerOrder = static_cast<std::uint8_t>(ghost.lowerOrder),
            .materialVaries = ghost.materialVaries != 0};
  }
  return {};
}

/// The variant that a cell of the group `group` with the variant `variant` needs next to its
/// neighbour `neighbor` across a fault: the higher one of both, and next to a cell of its own
/// configuration also that of the companion which the run chose for the group of the neighbour.
/// (The cells at a fault keep the orders of their groups, see chooseLowerOrders.)
std::uint8_t variantAtFault(int group,
                            std::uint8_t variant,
                            const Neighbor& neighbor,
                            const parameters::RunConfigs& runConfigs) {
  auto needed = std::max(variant, neighbor.variant);
  const auto neighborConfig = runConfigs.configOfCell(neighbor.group, neighbor.variant);
  if (baseConfig(neighborConfig) == baseConfig(runConfigs.configOfGroup(group))) {
    needed = std::max(needed, static_cast<std::uint8_t>(configValue(neighborConfig).variant));
  }
  return needed;
}

/// Tells where the curved cells have an order that their scheme does not integrate exactly (see
/// exactGeometryOrder).
void reportGeometryOrder(const geometry::MeshReader& meshReader,
                         const parameters::RunConfigs& runConfigs) {
  constexpr auto None = std::numeric_limits<std::uint64_t>::max();
  auto lowestOrder = None;
  for (const auto& element : meshReader.getElements()) {
    if (element.variant == static_cast<std::uint8_t>(OperatorVariant::Curved)) {
      const auto config =
          runConfigs.configOfCell(element.group, element.variant, element.lowerOrder);
      lowestOrder = std::min<std::uint64_t>(lowestOrder, configValue(config).convergenceOrder);
    }
  }
  const auto order = Mpi::mpi.allreduce(lowestOrder, MPI_MIN);
  const auto geometryOrder = meshReader.geometryOrder();
  if (order != None && geometryOrder > exactGeometryOrder(order)) {
    logInfo() << "The curved cells have the order" << geometryOrder << "and compute in order"
              << order
              << ": a constant stress, such as an initial one, moves them by an error of the order "
                 "of the scheme. In cells of up to order"
              << exactGeometryOrder(order) << "it stays constant.";
  }
}

/// Which cells are weight-adjusted, with their final variants (see closeVariants).
void closeWeightAdjusted(geometry::MeshReader& meshReader,
                         const parameters::RunConfigs& runConfigs) {
  const auto& elements = meshReader.getElements();
  std::vector<std::uint8_t> weightAdjusted(elements.size());
  std::size_t count = 0;
  std::size_t forced = 0;
#pragma omp parallel for schedule(static) reduction(+ : count, forced)
  for (std::size_t cell = 0; cell < elements.size(); ++cell) {
    const auto& element = elements[cell];
    const auto config = runConfigs.configOfCell(element.group, element.variant, element.lowerOrder);
    bool adjusted = kernels::alwaysWeightAdjusted(config);
    for (std::size_t face = 0; face < Cell::NumFaces && !adjusted; ++face) {
      // (a fault supplies the flux of a cell itself, whatever the medium on its other side)
      if (element.boundaries[face] != FaceType::Regular) {
        continue;
      }
      const auto neighbor = neighborOf(meshReader, cell, face);
      adjusted =
          neighbor.exists &&
          kernels::weightAdjustedTowards(
              config,
              runConfigs.configOfCell(neighbor.group, neighbor.variant, neighbor.lowerOrder));
    }
    forced += adjusted ? 1 : 0;
    adjusted = adjusted || element.weightAdjusted;
    count += adjusted ? 1 : 0;
    weightAdjusted[cell] = adjusted ? 1 : 0;
  }
  const auto globalForced = Mpi::mpi.allreduce(forced, MPI_SUM);
  if (globalForced == 0) {
    return;
  }
  meshReader.setWeightAdjusted(weightAdjusted);
  meshReader.exchangeGhostlayerMetadata();
  logInfo() << Mpi::mpi.allreduce(count, MPI_SUM)
            << "cells are weight-adjusted (they lift their fluxes without their material and apply "
               "its inverse weight afterwards),"
            << globalForced
            << "of them whatever their material does: as every cell of their companion does, or "
               "for a face towards a medium of another kind.";
}

} // namespace

void closeVariants(geometry::MeshReader& meshReader, const parameters::RunConfigs& runConfigs) {
  const auto& elements = meshReader.getElements();
  std::vector<std::uint8_t> variants(elements.size());

  // the neighbours of the cells whose material varies inside them: through the regular faces,
  // periodic ones among them; a fault face is the next step, the other faces have no neighbour
  std::size_t promoted = 0;
#pragma omp parallel for schedule(static) reduction(+ : promoted)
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
#pragma omp parallel for schedule(static) reduction(|| : changed) reduction(+ : promoted)
    for (std::size_t cell = 0; cell < elements.size(); ++cell) {
      auto variant = elements[cell].variant;
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if (elements[cell].boundaries[face] != FaceType::DynamicRupture) {
          continue;
        }
        const auto neighbor = neighborOf(meshReader, cell, face);
        if (neighbor.exists) {
          variant = variantAtFault(elements[cell].group, variant, neighbor, runConfigs);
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
  reportGeometryOrder(meshReader, runConfigs);

  closeWeightAdjusted(meshReader, runConfigs);
}

} // namespace seissol::initializer
