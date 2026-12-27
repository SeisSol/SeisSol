// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Sebastian Rettenberger

#include "LtsSetup.h"

#include "Common/Constants.h"
#include "Initializer/BasicTypedefs.h"
#include "Initializer/CellLocalInformation.h"
#include "Initializer/LtsSetup.h"
#include "Initializer/TimeStepping/Halo.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/Tree/Layer.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <vector>

namespace seissol::initializer::internal {

namespace {

/**
 * Gets the lts setup in relation to the four face neighbors.
 *   Remark: Remember to perform the required normalization step.
 *
 * -------------------------------------------------------------------------------
 *
 *  0 in one of the first four bits: Face neighboring data are buffers.
 *  1 in one of the first four bits: Face neighboring data are derivatives.
 *
 *     Example 1:
 *     [           12 rem. bits               | buf/der bits ]
 *     [  -  -  -  -  -  -  -  -  -  -  -  -  |  0  1  1  0  ]
 *     [ 15 14 13 12 11 10  9  8  7  6  5  4  |  3  2  1  0  ]
 *  In Example 1 the data for face neighbors 0 and 3 are buffers and for 1 and 2 derivatives.
 *
 *  0 in one of bits 4 - 7: No global time stepping
 *  1 in one of bits 4 - 7: The  current cell has a global time stepping relation with the face
 *neighbor.
 *
 *     Example 2:
 *     [       8 rem. bits       |   GTS bits  | buf/der bits ]
 *     [  -  -  -  -  -  -  -  - | 0  0  1  1  |  0  1  1  0  ]
 *     [ 15 14 13 12 11 10  9  8 | 7  6  5  4  |  3  2  1  0  ]
 *  In Example 2 the data of face neighbors 0 and 3 are buffers, 1 and 2 deliver derivatives
 *  Face neighbor 0 has a GTS-relation and this cell works directly on the delivered buffer.
 *  Face neighbor 1 has a GTS-relation, but delivers derivatives -> The derivatives have to
 *translated to time integrated DOFs first. Face neighbor 2 has a LTS-relation and receives
 *derivatives from its neighbor -> The derivates have to be used for a partial time integration.
 *  Face neighbor 3 has a LTS-relation and can operate on the buffers directly.
 *
 * -------------------------------------------------------------------------------
 *
 *  1 in the eigth bit: the cell is required to work on time integration buffers.
 *  1 in the nineth bit: the cell is required to compute time derivatives.
 *
 *     Example 3:
 *     [     remaining     | der. buf. |       first 8 bits       ]
 *     [  -  -  -  -  -  - |  0    1   |  -  -  -  -  -  -  -  -  ]
 *     [ 15 14 13 12 11 10 |  9    8   |  7  6  5  4  3  2  1  0  ]
 *  In Example 3 only a buffer is stored as for example in global time stepping.
 *
 *     Example 4:
 *     [     remaining     | der. buf. |       first 8 bits       ]
 *     [  -  -  -  -  -  - |  1    1   |  -  -  -  -  -  -  -  -  ]
 *     [ 15 14 13 12 11 10 |  9    8   |  7  6  5  4  3  2  1  0  ]
 *  In Example 4 both (buffer+derivative) is stored.
 *
 * -------------------------------------------------------------------------------
 *
 *  1 in the tenth bit: the cell local buffer is a LTS buffer (reset on request only).
 *
 *     Example 5:
 *     [   remaining    | LTS buf. |          first 10 bits         ]
 *     [  -  -  -  -  - |     1    |  -  1  -  -  -  -  -  -  -  -  ]
 *     [ 15 14 13 12 11 |    10    |  9  8  7  6  5  4  3  2  1  0  ]
 *  In Example 5 the buffer is a LTS buffer (reset on request only). GTS buffers are updated in
 *every time step.
 *
 * @return LTS setup (without correction)
 * @param ownPrimary primary cell information struct of the cell in consideration
 * @param ownSecondary secondary cell information struct of the cell in consideration
 * @param neighborClusters face-neighbor LTS cluster IDs
 * @param copy true if the cell is part of the copy layer (only required for correctness in dynamic
 *rupture computations).
 **/
LtsSetup getLtsSetup(const CellLocalInformation& ownPrimary,
                     const SecondaryCellLocalInformation& ownSecondary,
                     const std::array<uint64_t, Cell::NumFaces>& neighborClusters,
                     bool copy = false) {
  // reset the LTS setup
  LtsSetup ltsSetup{};

  // iterate over the faces
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {

    const auto bcType = getBCType(ownPrimary.faceTypes[face]);

    if (bcType == BCType::ExternalNone) {
      // continue for external boundary conditions without Neighbor kernel usage
      continue;
    } else if (bcType == BCType::ExternalFake) {
      // needs the Neighbor kernel for whatever reason; add the cell itself as a fake neighbor
      // fake neighbors are GTS
      ltsSetup.setNeighborGTSRelation(face, true);
    } else if (ownPrimary.faceTypes[face] == FaceType::DynamicRupture) {
      // dynamic rupture faces are always global time stepping but operate on derivatives

      // face-neighbor provides GTS+derivatives
      ltsSetup.setNeighborHasDerivatives(face, true);
      ltsSetup.setNeighborGTSRelation(face, true);

      // cell is required to provide derivatives for dynamic rupture
      ltsSetup.setHasDerivatives(true);

      if (copy) {
        // set the buffer invalid in copy layers
        // TODO: Minor improvements possible: Non-DR MPI-neighbor for example
        ltsSetup.setAccumulateBuffers(true);
      }
    }
    // derive the LTS setup based on the cluster ids
    else {
      // neighboring cluster has a larger time step than this cluster
      if (ownSecondary.clusterId < neighborClusters[face]) {
        // neighbor delivers time derivatives
        ltsSetup.setNeighborHasDerivatives(face, true);

        // the cell-local buffer is used in LTS-fashion
        ltsSetup.setAccumulateBuffers(true);
      } else if (ownSecondary.clusterId == neighborClusters[face]) {
        // GTS relation
        ltsSetup.setNeighborGTSRelation(face, true);
      }

      if (ownSecondary.clusterId > neighborClusters[face]) {
        // cell is required to provide derivatives
        ltsSetup.setHasDerivatives(true);
      } else {
        // cell is required to provide a buffer
        ltsSetup.setHasBuffers(true);
      }
    }
  }

  // true lts buffer with gts required derivatives
  bool hasGTS = false;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    hasGTS |= ltsSetup.neighborGTSRelation(face);
  }
  if (ltsSetup.accumulateBuffers() && hasGTS) {
    ltsSetup.setHasDerivatives(true);
  }

  /*
   * Normalize for special case ExternalFake boundary types:
   *   If a cell provides either buffers in a LTS fashion or derivatives only,
   *   the neighboring contribution of the boundary intergral is required to work on the cells
   * derivatives. It's mostly non-relevant by now (all these operations can be done in the local
   * kernel); but maybe it'll be required again at some point.
   */
  for (std::size_t face = 0; face < Cell::NumFaces; face++) {
    // check for special case free-surface/dirichlet requirements
    const bool isSpecialCase = getBCType(ownPrimary.faceTypes[face]) == BCType::ExternalFake;

    // need special case face and either LTS buffers, or no buffers at all
    if (isSpecialCase && (ltsSetup.accumulateBuffers() || !ltsSetup.hasBuffers())) {

      // enable derivatives locally as well as for the neighbor
      ltsSetup.setHasDerivatives(true);
      ltsSetup.setNeighborHasDerivatives(face, true);
    }
  }

  return ltsSetup;
}

/**
 * Normalizes the LTS setup for the special case "GTS on derivatives":
 *   If a face neighbor provides true buffers to cells with larger time steps,
 *   the local cell is required to operate on derivatives of this face neighbor.
 *
 *   Example:
 *        | own |  fn 1 |  fn 2 | fn 3 | fn 4 |
 *   local|  dt |    dt | 0.5dt |   dt |   dt |
 *   fn 4 |  dt | 0.5dt |   2dt |   dt |   dt |
 *         -----------------------------------
 *   In the example the local cell is connected via face 4 with to a GTS neighbor.
 *   Face neighbor 4 is required to deliver true buffers to its second face neighbor.
 *   It follows that the local cell has to operate on the derivatives of face neighbor 4.
 *
 * @param neighboringSetups local time stepping setups for the neighboring cells, set to GTS (240)
 *if not defined (e.g. in case of boundary conditions).
 * @param localLtsSetup local time stepping setup of the local cell.
 **/
LtsSetup normalizeLtsSetup(const LtsSetup& localLtsSetup,
                           const std::array<bool, Cell::NumFaces>& neighborCache) {
  LtsSetup output(localLtsSetup);

  // iterate over the face neighbors
  for (std::size_t face = 0; face < Cell::NumFaces; face++) {
    // enforce derivatives if this is a "GTS on derivatives" relation
    if (localLtsSetup.neighborGTSRelation(face) && neighborCache[face]) {
      output.setNeighborHasDerivatives(face, true);
    }
  }
  return output;
}

} // namespace

/**
 * Derives the lts setups of all given cells.
 **/
void deriveLtsSetups(const MeshLayout& layout, LTS::Storage& storage) {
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
  const std::vector<MPI_Datatype> datatypeDatatype{MPI_UINT16_T, MPI_BYTE};
  static_assert(sizeof(uint16_t) == sizeof(LtsSetup));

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
    const auto isCopy = layer.getIdentifier().halo == HaloType::Copy;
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
      primaryInformationLocal[cell].ltsSetup = LtsSetup(getLtsSetup(primaryInformationLocal[cell],
                                                                    secondaryInformationLocal[cell],
                                                                    neighborClusters,
                                                                    isCopy));

      // assert that the cell operates at least on buffers or derivatives
      assert(primaryInformationLocal[cell].ltsSetup.hasBuffers() ||
             primaryInformationLocal[cell].ltsSetup.hasDerivatives());
    }
  }

  // exchange ltsSetup of the ghost layer for the normalization step
  haloCommunication<LTS::CellInformation>(layout, storage, ghostElementType);

  // iterate over cells and normalize the setups
  for (auto& layer : storage.leaves(Ghost)) {
    auto* primaryInformationLocal = layer.var<LTS::CellInformation>();
    const auto* secondaryInformationLocal = layer.var<LTS::SecondaryInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      std::array<bool, Cell::NumFaces> neighborCache{};

      // collect lts setups
      for (std::size_t face = 0; face < Cell::NumFaces; face++) {
        // only continue for non-boundary faces
        if (isInternalFaceType(primaryInformationLocal[cell].faceTypes[face])) {
          const auto& neighbor = secondaryInformationLocal[cell].faceNeighbors[face];
          neighborCache[face] =
              storage.lookup<LTS::CellInformation>(neighbor).ltsSetup.accumulateBuffers();
        }
      }

      primaryInformationLocal[cell].ltsSetup =
          normalizeLtsSetup(primaryInformationLocal[cell].ltsSetup, neighborCache);

      // assert that the cell operates at least on buffers or derivatives
      assert(primaryInformationLocal[cell].ltsSetup.hasBuffers() ||
             primaryInformationLocal[cell].ltsSetup.hasDerivatives());
    }
  }

  // get the final setup (after normalization) and the face types in the ghost layer
  haloCommunication<LTS::CellInformation>(layout, storage, ghostElementType);

  // we won't need the ghost element type after this anymore
  MPI_Type_free(&ghostElementType);
}

} // namespace seissol::initializer::internal
