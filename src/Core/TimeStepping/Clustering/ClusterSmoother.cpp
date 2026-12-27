// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "Core/TimeStepping/Clustering/ClusterSmoother.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"

#include <PUML/Downward.h>
#include <PUML/Types.h>
#include <PUML/Upward.h>
#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <mpi.h>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

FaceType decodeFaceType(const geometry::BoundaryTagsView& boundaryTags,
                        std::size_t cell,
                        std::size_t face,
                        const FaceMap& faceMap) {
  const auto tag = boundaryTags.tag(cell, face);
  const auto faceType = faceMap.at(tag);
  if (!faceType.has_value()) {
    logError() << "Read invalid face tag during cluster determining:" << tag;
  }
  return *faceType;
}

// PUML's traversal API works in `PUML::LocalId` face and cell ids, and MPI counts are `int`.
// Those types appear verbatim wherever this file talks to either library; everything in between
// uses `std::size_t`.
ClusterSmoother::ClusterSmoother(const geometry::PumlMesh& mesh,
                                 const geometry::PumlCellArrays& arrays,
                                 const FaceMap& faceMap)
    : mesh_(&mesh), arrays_(arrays), faceMap_(&faceMap) {
  const auto& cells = mesh_->cells();
  const auto& faces = mesh_->faces();
  const auto boundaryTags = geometry::boundaryTagsOf(*mesh_, arrays_);

  // calls function(face id, rank of the neighbor) for the faces that a cell shares
  const auto forSharedFaces = [&](std::size_t cell, const auto& function) {
    PUML::LocalId faceids[Cell::NumFaces]{};
    PUML::Downward::faces(*mesh_, cells[cell], faceids);
    for (std::size_t f = 0; f < Cell::NumFaces; ++f) {
      // regular, dynamic rupture, and periodic boundary cells
      if (isInternalFaceType(decodeFaceType(boundaryTags, cell, f, *faceMap_))) {
        const auto& face = faces.at(faceids[f]);
        if (face.isShared()) {
          function(faceids[f], face.shared()[0]);
        }
      }
    }
  };

  // few cells share a face: all threads look for them
  std::vector<std::uint8_t> atBoundary(cells.size());
#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    forSharedFaces(cell, [&](std::size_t, int) { atBoundary[cell] = 1; });
  }

  std::unordered_map<int, std::vector<std::size_t>> rankToSharedFacesPre;
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    if (atBoundary[cell] != 0) {
      forSharedFaces(cell, [&](std::size_t face, int neighborRank) {
        rankToSharedFacesPre[neighborRank].push_back(face);
        localFaceIdToLocalCellId_[face] = cell;
      });
      boundaryCells_.emplace_back(cell);
    }
  }

  for (auto& sharedFaces : rankToSharedFacesPre) {
    std::ranges::sort(sharedFaces.second, [&](unsigned int a, unsigned int b) {
      return faces[a].gid() < faces[b].gid();
    });
  }

  rankToSharedFaces_ =
      decltype(rankToSharedFaces_)(rankToSharedFacesPre.begin(), rankToSharedFacesPre.end());

  for (std::size_t ex = 0; ex < rankToSharedFaces_.size(); ++ex) {
    const auto& exchange = rankToSharedFaces_[ex];
    for (std::size_t i = 0; i < exchange.second.size(); ++i) {
      sharedFaceToExchangeId_[exchange.second[i]] = {ex, i};
    }
  }

  // allocate the exchange buffers once; every sweep reuses them
  const auto numExchanges = rankToSharedFaces_.size();
  requests_.resize(2 * numExchanges);
  ghost_.resize(numExchanges);
  copy_.resize(numExchanges);
  for (std::size_t ex = 0; ex < numExchanges; ++ex) {
    const auto exchangeSize = rankToSharedFaces_[ex].second.size();
    ghost_[ex].resize(exchangeSize);
    copy_[ex].resize(exchangeSize);
  }
}

std::size_t ClusterSmoother::relaxOnce(std::vector<std::size_t>& clusterIds,
                                       const SmoothingRule& rule) {
  std::size_t numberOfReductions = 0;

  const auto& cells = mesh_->cells();
  const auto& faces = mesh_->faces();
  const auto boundaryTags = geometry::boundaryTagsOf(*mesh_, arrays_);

  // A cell reads the clusters of its neighbors while the threads of their cells may update them;
  // whether it sees the old or the new value only decides how many sweeps the relaxation takes.
#pragma omp parallel for reduction(+ : numberOfReductions)
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    std::size_t timeCluster = clusterIds[cell];

    PUML::LocalId faceids[Cell::NumFaces]{};
    PUML::Downward::faces(*mesh_, cells[cell], faceids);
    for (std::size_t f = 0; f < Cell::NumFaces; ++f) {
      const auto boundary = decodeFaceType(boundaryTags, cell, f, *faceMap_);
      // Continue for regular, dynamic rupture, and periodic boundary cells
      if (isInternalFaceType(boundary)) {
        // We treat MPI neighbors later
        const auto& face = faces.at(faceids[f]);
        if (!face.isShared()) {
          PUML::LocalId cellIds[2];
          PUML::Upward::cells(*mesh_, face, cellIds);

          const auto neighborCell = (cellIds[0] == cell) ? cellIds[1] : cellIds[0];
          std::size_t otherTimeCluster{};
#pragma omp atomic read
          otherTimeCluster = clusterIds[static_cast<std::size_t>(neighborCell)];

          // the rule yields a non-negative index difference, so the sum cannot wrap
          const auto admissible = otherTimeCluster + rule.differenceFor(boundary);

          if (timeCluster > admissible) {
            timeCluster = admissible;
            ++numberOfReductions;
          }
        }
      }
    }
#pragma omp atomic write
    clusterIds[cell] = timeCluster;
  }

  exchangeGhosts(clusterIds);

  // an index loop; OpenMP loop constructs take range-based loops only from OpenMP 5.0 on
#pragma omp parallel for reduction(+ : numberOfReductions)
  // NOLINTNEXTLINE(modernize-loop-convert)
  for (std::size_t bcell = 0; bcell < boundaryCells_.size(); ++bcell) {
    const auto cell = boundaryCells_[bcell];
    std::size_t& timeCluster = clusterIds[cell];

    PUML::LocalId faceids[Cell::NumFaces]{};
    PUML::Downward::faces(*mesh_, cells[cell], faceids);
    for (std::size_t f = 0; f < Cell::NumFaces; ++f) {
      const auto boundary = decodeFaceType(boundaryTags, cell, f, *faceMap_);
      // Continue for regular, dynamic rupture, and periodic boundary cells
      if (isInternalFaceType(boundary)) {
        // We treat MPI neighbors later
        const auto& face = faces.at(faceids[f]);
        if (face.isShared()) {
          const auto pos = sharedFaceToExchangeId_.at(faceids[f]);
          const auto otherTimeCluster = ghost_[pos.first][pos.second];

          const auto admissible = otherTimeCluster + rule.differenceFor(boundary);

          if (timeCluster > admissible) {
            timeCluster = admissible;
            ++numberOfReductions;
          }
        }
      }
    }
  }

  return numberOfReductions;
}

void ClusterSmoother::exchangeGhosts(const std::vector<std::size_t>& clusterIds) {
  const auto numExchanges = rankToSharedFaces_.size();

  for (std::size_t ex = 0; ex < numExchanges; ++ex) {
    const auto& exchange = rankToSharedFaces_[ex];
    const auto exchangeSize = exchange.second.size();

    for (std::size_t n = 0; n < exchangeSize; ++n) {
      copy_[ex][n] = clusterIds[localFaceIdToLocalCellId_[exchange.second[n]]];
    }
    MPI_Isend(copy_[ex].data(),
              exchangeSize,
              Mpi::castToMpiType<std::size_t>(),
              exchange.first,
              0,
              seissol::Mpi::mpi.comm(),
              &requests_[ex]);
    MPI_Irecv(ghost_[ex].data(),
              exchangeSize,
              Mpi::castToMpiType<std::size_t>(),
              exchange.first,
              0,
              seissol::Mpi::mpi.comm(),
              &requests_[numExchanges + ex]);
  }

  MPI_Waitall(2 * numExchanges, requests_.data(), MPI_STATUSES_IGNORE);
}

void ClusterSmoother::averageOverNeighbors(std::vector<double>& values) {
  // the exchange takes the bits of the values
  static_assert(sizeof(std::size_t) == sizeof(double));
  std::vector<std::size_t> bits(values.size());
  std::ranges::transform(
      values, bits.begin(), [](double value) { return std::bit_cast<std::size_t>(value); });
  exchangeGhosts(bits);

  const auto& cells = mesh_->cells();
  const auto& faces = mesh_->faces();
  const auto boundaryTags = geometry::boundaryTagsOf(*mesh_, arrays_);

  std::vector<double> means(values.size());
#pragma omp parallel for schedule(static)
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    double sum = values[cell];
    std::size_t count = 1;
    PUML::LocalId faceids[Cell::NumFaces]{};
    PUML::Downward::faces(*mesh_, cells[cell], faceids);
    for (std::size_t f = 0; f < Cell::NumFaces; ++f) {
      if (!isInternalFaceType(decodeFaceType(boundaryTags, cell, f, *faceMap_))) {
        continue;
      }
      const auto& face = faces.at(faceids[f]);
      if (face.isShared()) {
        const auto pos = sharedFaceToExchangeId_.at(faceids[f]);
        sum += std::bit_cast<double>(ghost_[pos.first][pos.second]);
      } else {
        PUML::LocalId cellIds[2];
        PUML::Upward::cells(*mesh_, face, cellIds);
        const auto neighborCell = (cellIds[0] == cell) ? cellIds[1] : cellIds[0];
        sum += values[static_cast<std::size_t>(neighborCell)];
      }
      ++count;
    }
    means[cell] = sum / static_cast<double>(count);
  }
  values = std::move(means);
}

std::size_t ClusterSmoother::relax(std::vector<std::size_t>& clusterIds,
                                   const SmoothingRule& rule,
                                   MPI_Comm comm) {
  std::size_t totalNumberOfReductions = 0;
  std::size_t globalNumberOfReductions = 0;
  do {
    const std::size_t localNumberOfReductions = relaxOnce(clusterIds, rule);

    globalNumberOfReductions = Mpi::mpi.allreduce(localNumberOfReductions, MPI_SUM, comm);
    totalNumberOfReductions += globalNumberOfReductions;
  } while (globalNumberOfReductions > 0);
  return totalNumberOfReductions;
}

} // namespace seissol::initializer
