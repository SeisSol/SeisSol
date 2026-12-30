// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Sebastian Rettenberger

#include "LtsSetup.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

/**
 * Derives the storage requirements of a single cell from its face types and the time cluster IDs
 * of its face neighbors.
 *
 * The result is encoded in the LtsSetup bitmap. The field positions follow from BufferCountBits
 * and Cell::NumFaces (see LtsSetup.h); with the current values the layout is:
 *
 *   bits  0 - 11: the BufferType each face neighbor writes on its face, three bits per face
 *   bits 12 - 15: one flag per face, set iff that neighbor runs at the same time step
 *   bits 16 - 27: the BufferType this cell writes on each face for the neighbor, three bits per
 *                 face, all set where it writes none
 *   bits 28 - 29: over how many steps of a neighbor this cell writes the integrals, less one
 *   bits 30 - 31: over how many steps of this cell a neighbor writes the integrals, less one
 *
 *     Example: a cell with GTS neighbors over faces 0 and 1, a neighbor in a coarser cluster of
 *     twice the time step over face 2, and a free-surface boundary over face 3.
 *
 *     [ 31 30 | 29 28 | 27 26 25 | 24 23 22 | 21 20 19 | 18 17 16 | 15 14 13 12 ]
 *     [  0  1 |  0  0 |  1  1  1 |  0  1  0 |  0  0  0 |  0  0  0 |  0  0  1  1 ]
 *
 *     [ 11 10  9 |  8  7  6 |  5  4  3 |  2  1  0 ]
 *     [  0  0  0 |  0  1  1 |  0  0  0 |  0  0  0 ]
 *
 *  Faces 0 and 1 supply StepIntegrals and are marked as same-timestep, and the cell writes
 *  StepIntegrals there in turn. Face 2 supplies SubstepIntegrals, of which this cell reads those
 *  over its own step, one of two, and the cell writes AccumulatedIntegrals there for the coarser
 *  neighbor. Face 3 is a boundary face: it reads the default and the cell writes nothing there.
 *
 * @return LTS setup of the cell
 * @param ownPrimary primary cell information struct of the cell in consideration
 * @param ownSecondary secondary cell information struct of the cell in consideration
 * @param neighborClusters face-neighbor LTS cluster IDs
 * @param clusters the time steps of the clusters
 **/
LtsSetup getLtsSetup(const CellLocalInformation& ownPrimary,
                     const SecondaryCellLocalInformation& ownSecondary,
                     const std::array<std::uint64_t, Cell::NumFaces>& neighborClusters,
                     const ClusterLayout& clusters) {
  // how many steps the cluster `smaller` takes within one of the cluster `larger`
  const auto steps = [&](std::uint64_t larger, std::uint64_t smaller) {
    assert(clusters.clusterRate(larger) % clusters.clusterRate(smaller) == 0);
    return static_cast<std::uint32_t>(clusters.clusterRate(larger) / clusters.clusterRate(smaller));
  };

  // reset the LTS setup
  LtsSetup ltsSetup{};

  // iterate over the faces
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {

    const auto bcType = getBCType(ownPrimary.faceTypes[face]);

    if (bcType == BCType::External) {
      // continue for external boundary conditions without Neighbor kernel usage
      continue;
    } else if (ownPrimary.faceTypes[face] == FaceType::DynamicRupture) {
      // dynamic rupture faces are always global time stepping but operate on derivatives

      // face-neighbor provides GTS+derivatives
      ltsSetup.setNeighborBuffer(face, BufferType::Derivatives);
      ltsSetup.setNeighborGTSRelation(face, true);

      // cell is required to provide derivatives for dynamic rupture
      ltsSetup.setFaceBuffer(face, BufferType::Derivatives);
    }
    // derive the LTS setup based on the cluster ids
    else {
      // neighboring cluster has a larger time step than this cluster
      if (ownSecondary.clusterId < neighborClusters[face]) {
        // neighbor delivers the integrals over each of our steps, or time derivatives
        const auto substeps = steps(neighborClusters[face], ownSecondary.clusterId);
        if (substeps <= MaxSubsteps) {
          ltsSetup.setNeighborBuffer(face, BufferType::SubstepIntegrals);
          ltsSetup.setNeighborSubsteps(substeps);
        } else {
          ltsSetup.setNeighborBuffer(face, BufferType::Derivatives);
        }

        // the face buffer is used in LTS-fashion
        ltsSetup.setFaceBuffer(face, BufferType::AccumulatedIntegrals);
      } else if (ownSecondary.clusterId == neighborClusters[face]) {
        // GTS relation
        ltsSetup.setNeighborGTSRelation(face, true);
        ltsSetup.setFaceBuffer(face, BufferType::StepIntegrals);
        ltsSetup.setNeighborBuffer(face, BufferType::StepIntegrals);
      } else if (ownSecondary.clusterId > neighborClusters[face]) {
        // cell is required to provide the integrals over each step of the neighbor, or derivatives
        const auto substeps = steps(ownSecondary.clusterId, neighborClusters[face]);
        if (substeps <= MaxSubsteps) {
          ltsSetup.setFaceBuffer(face, BufferType::SubstepIntegrals);
          ltsSetup.setSubsteps(substeps);
        } else {
          ltsSetup.setFaceBuffer(face, BufferType::Derivatives);
        }
        ltsSetup.setNeighborBuffer(face, BufferType::AccumulatedIntegrals);
      }
    }
  }

  return ltsSetup;
}

/**
 * Derives the lts setups of all given cells.
 **/
void deriveLtsSetups(const MeshLayout& layout,
                     const ClusterLayout& clusters,
                     LTS::Storage& storage) {
  MPI_Datatype ghostElementType = MPI_DATATYPE_NULL;
  MPI_Datatype ghostElementTypePre = MPI_DATATYPE_NULL;

  // What a ghost cell takes over from the rank of its cell: the LTS setup, and the types of all of
  // its faces, of which this rank only knows those that it shares with the cell. The numerical flux
  // of a face depends on whether one of its two cells has a dynamic rupture face, wherever that is.

  // cf. partially https://stackoverflow.com/a/33624425
  const int datatypeCount = 2;
  const std::vector<int> datatypeBlocklen{1, sizeof(CellLocalInformation::faceTypes)};
  const std::vector<MPI_Aint> datatypeDisplacement{offsetof(CellLocalInformation, ltsSetup),
                                                   offsetof(CellLocalInformation, faceTypes)};
  const std::vector<MPI_Datatype> datatypeDatatype{MPI_UINT32_T, MPI_BYTE};
  static_assert(sizeof(std::uint32_t) == sizeof(LtsSetup));

  MPI_Type_create_struct(datatypeCount,
                         datatypeBlocklen.data(),
                         datatypeDisplacement.data(),
                         datatypeDatatype.data(),
                         &ghostElementTypePre);
  const MPI_Aint lb = 0;
  const MPI_Aint extent = sizeof(CellLocalInformation);
  MPI_Type_create_resized(ghostElementTypePre, lb, extent, &ghostElementType);
  MPI_Type_commit(&ghostElementType);

  // iterate over time clusters
  for (auto& layer : storage.leaves(Ghost)) {
    auto* primaryInformationLocal = layer.var<LTS::CellInformation>();
    const auto* secondaryInformationLocal = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      std::array<uint64_t, Cell::NumFaces> neighborClusters{};
      for (std::size_t face = 0; face < Cell::NumFaces; face++) {
        // only continue for non-boundary faces
        if (isInternalFaceType(primaryInformationLocal[cell].faceTypes[face])) {
          // get neighboring cell id
          const auto& neighbor = secondaryInformationLocal[cell].faceNeighbors[face];

          // get neighboring setup
          neighborClusters[face] = storage.lookup<LTS::SecondaryInformation>(neighbor).clusterId;
        }
      }

      // set the lts setup for this cell
      primaryInformationLocal[cell].ltsSetup = getLtsSetup(primaryInformationLocal[cell],
                                                           secondaryInformationLocal[cell],
                                                           neighborClusters,
                                                           clusters);
    }
  }

  // get the setup and the face types in the ghost layer
  haloCommunication<LTS::CellInformation>(layout, storage, ghostElementType);

  // we won't need the ghost element type after this anymore
  MPI_Type_free(&ghostElementType);
}

void checkFaceOrientations(LTS::Storage& storage) {
  std::size_t misoriented = 0;
  for (auto& layer : storage.leaves(Ghost)) {
    const auto* primary = layer.var<LTS::CellInformation>();
#pragma omp parallel for schedule(static) reduction(+ : misoriented)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
        if (isInternalFaceType(primary[cell].faceTypes[face]) &&
            primary[cell].faceRelations[face][1] != 0) {
          ++misoriented;
        }
      }
    }
  }
  if (misoriented > 0) {
    logError() << "The mesh has" << misoriented
               << "faces between two cells of this rank and their neighbors whose face orientation "
                  "index is not zero; the face traces need the canonical vertex numbering of the "
                  "mesh, which makes it zero.";
  }
}

} // namespace seissol::initializer
