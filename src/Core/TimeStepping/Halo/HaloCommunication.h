// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_HALO_HALOCOMMUNICATION_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_HALO_HALOCOMMUNICATION_H_

#include "Core/Common/Real.h"
#include "Core/Memory/Typedefs.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"

#include <cstddef>
#include <vector>
namespace seissol::solver {

/// A message of the halo exchange: `size` values of `datatype` at `data`, which hold the buffers of
/// consecutive cells of a copy or ghost layer, in the memory the kernels compute in; sent to or
/// received from `rank`.
struct RemoteCluster {
  void* data;
  std::size_t size;
  RealType datatype;
  int rank;
  std::size_t tag;

  RemoteCluster(void* data, std::size_t size, RealType datatype, int rank, std::size_t tag)
      : data(data), size(size), datatype(datatype), rank(rank), tag(tag) {}
};

/// The messages between a copy layer and a ghost layer of this rank: those sent from the copy
/// layer, and those received into the ghost layer.
struct RemoteClusterPair {
  std::vector<RemoteCluster> copy;
  std::vector<RemoteCluster> ghost;
};

/**
 * What a time cluster of this rank exchanges with one of the other ranks, for all configurations: a
 * message takes what the cells of all of them write for a rank (see HaloPart).
 */
struct HaloExchange {
  std::size_t localCluster{0};
  std::size_t remoteCluster{0};
  /// the copy layers whose cells write what goes out or read what comes in, by their color: one per
  /// configuration, all in the time cluster `localCluster`
  std::vector<std::size_t> copyLayers;
  /// likewise the ghost layers, in `remoteCluster`
  std::vector<std::size_t> ghostLayers;
  RemoteClusterPair regions;
};

using HaloCommunication = std::vector<HaloExchange>;
} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_HALO_HALOCOMMUNICATION_H_
