// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_HALO_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_HALO_H_

#include "Core/Memory/Descriptor/LTS.h"

#include <cstddef>
#include <mpi.h>
#include <vector>

namespace seissol::initializer {

/// Consecutive cells of a copy or ghost layer that get exchanged with one other rank: `localId` is
/// the color of their layer, `remoteId` that of the ghost or copy layer of this rank that they
/// border on, `tag` the tag of the messages.
struct RemoteCellRegion {
  std::size_t tag{0};
  std::size_t localId{0};
  std::size_t remoteId{0};
  std::size_t count{0};
  int rank{-1};

  RemoteCellRegion(
      std::size_t tag, std::size_t localId, std::size_t remoteId, std::size_t count, int rank)
      : tag(tag), localId(localId), remoteId(remoteId), count(count), rank(rank) {}
};

/// The cells of one layer in the order of the storage, as indices of the elements of the mesh (or,
/// for a ghost layer, of its linear ghost layer). The cells of `regions` come first, region by
/// region; a cell in several regions is there once for each.
struct ClusterMap {
  std::vector<std::size_t> cellMap;
  std::vector<RemoteCellRegion> regions;
};

/// The cells of all layers of a rank, by the color of the layer.
using MeshLayout = std::vector<ClusterMap>;

/// Sends the variable `StorageT` of the copy layers into the ghost layers of the other ranks, in
/// host memory; `datatype` describes the value of one cell. Collective; returns once the ghost
/// layers are filled.
template <typename StorageT>
void haloCommunication(const MeshLayout& comm, LTS::Storage& storage, MPI_Datatype datatype) {
  haloCommunication(comm, storage.info<StorageT>().index, storage, datatype);
}

/// As above, for the variable with the index `varIndex`.
void haloCommunication(const MeshLayout& comm,
                       std::size_t varIndex,
                       LTS::Storage& storage,
                       MPI_Datatype datatype);

} // namespace seissol::initializer
#endif // SEISSOL_SRC_CORE_TIMESTEPPING_LAYOUT_HALO_H_
