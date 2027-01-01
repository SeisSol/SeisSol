// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FacePatch.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Geometry/Post.h"
#include "Core/Parallel/MPI.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"

#include <Eigen/Core>
#include <Eigen/Geometry> // IWYU pragma: keep
#include <Eigen/LU>       // IWYU pragma: keep
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <mpi.h>
#include <numeric>
#include <optional>
#include <set>
#include <utility>
#include <vector>

namespace seissol::dr {

namespace {

constexpr std::size_t CornersPerFace = 3;

/// The corners of a side of a cell as columns.
template <typename CornersT>
Eigen::Matrix3d cornersOfSide(const CornersT& corners, std::size_t side) {
  Eigen::Matrix3d ofSide;
  for (std::size_t i = 0; i < CornersPerFace; ++i) {
    ofSide.col(static_cast<Eigen::Index>(i)) = corners.col(MeshTools::FACE2NODES[side][i]);
  }
  return ofSide;
}

/// The normal of the triangle with the given corners, as long as twice its area.
Eigen::Vector3d normalOf(const Eigen::Matrix3d& corners) {
  const Eigen::Vector3d first = corners.col(1) - corners.col(0);
  const Eigen::Vector3d second = corners.col(2) - corners.col(0);
  return first.cross(second);
}

double determinantOf(const PatchCell& cell) {
  Eigen::Matrix3d edges = cell.corners.rightCols<3>();
  edges.colwise() -= cell.corners.col(0);
  return edges.determinant();
}

/// The numbers of the corners of a side of a cell.
std::array<std::size_t, CornersPerFace> verticesOfSide(const PatchCell& cell, std::size_t side) {
  std::array<std::size_t, CornersPerFace> vertices{};
  for (std::size_t i = 0; i < CornersPerFace; ++i) {
    vertices[i] = cell.vertices[MeshTools::FACE2NODES[side][i]];
  }
  return vertices;
}

} // namespace

bool flatten(FacePatch& patch) {
  // a cell may lose this much of its volume: what the stresses do in a flat cell has little to do
  // with what they do in the cell itself
  constexpr double SmallestVolume = 0.2;

  const auto middle = verticesOfSide(patch.cells.front(), patch.side);
  const auto atMiddle = [&](std::size_t vertex) {
    return std::ranges::find(middle, vertex) != middle.end();
  };

  // the faces of the fault by their edges, as far as all cells at an edge are in the patch
  std::vector<std::array<std::size_t, CornersPerFace>> faces{middle};
  std::map<std::pair<std::size_t, std::size_t>, std::vector<std::size_t>> facesAtEdge;
  const auto edgeOf = [](const auto& vertices, std::size_t i) {
    return std::minmax({vertices[i], vertices[(i + 1) % CornersPerFace]});
  };
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    const auto& cell = patch.cells[place];
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      // (each face once, from the first one of its two cells)
      const bool first = cell.neighbors[side].hasValue() && cell.neighbors[side].value() > place;
      if (!cell.onFault[side] || !first) {
        continue;
      }
      const auto vertices = verticesOfSide(cell, side);
      const bool isMiddle = place == 0 && side == patch.side;
      const std::size_t face = isMiddle ? 0 : faces.size();
      if (!isMiddle) {
        faces.push_back(vertices);
      }
      for (std::size_t i = 0; i < CornersPerFace; ++i) {
        const auto edge = edgeOf(vertices, i);
        if (atMiddle(edge.first) || atMiddle(edge.second)) {
          facesAtEdge[edge].push_back(face);
        }
      }
    }
  }

  // the sheet of the fault to which the face in the middle belongs
  for (std::size_t i = 0; i < CornersPerFace; ++i) {
    if (facesAtEdge.at(edgeOf(middle, i)).size() > 2) {
      return false;
    }
  }
  std::set<std::size_t> sheet{0};
  std::set<std::size_t> moved;
  for (std::vector<std::size_t> next{0}; !next.empty();) {
    const auto face = next.back();
    next.pop_back();
    for (std::size_t i = 0; i < CornersPerFace; ++i) {
      if (!atMiddle(faces[face][i])) {
        moved.insert(faces[face][i]);
      }
      const auto atEdge = facesAtEdge.find(edgeOf(faces[face], i));
      if (atEdge == facesAtEdge.end() || atEdge->second.size() != 2) {
        continue;
      }
      for (const auto other : atEdge->second) {
        if (sheet.insert(other).second) {
          next.push_back(other);
        }
      }
    }
  }

  const Eigen::Matrix3d plane = cornersOfSide(patch.cells.front().corners, patch.side);
  const Eigen::Vector3d normal = normalOf(plane).normalized();
  return std::ranges::all_of(patch.cells, [&](PatchCell& cell) {
    const double before = determinantOf(cell);
    for (std::size_t corner = 0; corner < Cell::NumVertices; ++corner) {
      if (moved.contains(cell.vertices[corner])) {
        auto position = cell.corners.col(static_cast<Eigen::Index>(corner));
        position -= normal.dot(position - plane.col(0)) * normal;
      }
    }
    return determinantOf(cell) / before >= SmallestVolume;
  });
}

FacePatches::FacePatches(const geometry::MeshReader& mesh) : mesh_(mesh) {
  // The cells of other ranks are known by the records of their neighbors, so that every round
  // reaches one cell farther.
  std::vector<std::size_t> incomplete(mesh.getFault().size());
  std::iota(incomplete.begin(), incomplete.end(), 0);
  while (true) {
    std::vector<std::vector<Address>> missingAt(incomplete.size());
#pragma omp parallel for schedule(static)
    for (std::size_t i = 0; i < incomplete.size(); ++i) {
      static_cast<void>(gather(incomplete[i], missingAt[i]));
    }
    std::set<Address> missing;
    std::vector<std::size_t> remaining;
    for (std::size_t i = 0; i < incomplete.size(); ++i) {
      if (!missingAt[i].empty()) {
        missing.insert(missingAt[i].begin(), missingAt[i].end());
        remaining.push_back(incomplete[i]);
      }
    }
    if (Mpi::mpi.allreduce(missing.size(), MPI_SUM) == 0) {
      break;
    }

    // (only the places on the other rank go there)
    struct Request {
      std::size_t cell;
      int rank;
    };
    std::vector<Request> requests;
    requests.reserve(missing.size());
    for (const auto& [rank, cell] : missing) {
      requests.push_back(Request{.cell = cell, .rank = rank});
    }
    const geometry::Post<Request> post(requests,
                                       [](const Request& request) { return request.rank; });
    std::vector<CellRecord> given;
    given.reserve(post.received().size());
    for (const auto& request : post.received()) {
      given.push_back(recordOf(request.cell));
    }
    const auto records = post.answers(given);
    for (std::size_t i = 0; i < requests.size(); ++i) {
      fetched_.emplace(Address{requests[i].rank, requests[i].cell}, records[i]);
    }
    incomplete = std::move(remaining);
  }
}

FacePatch FacePatches::of(std::size_t face) const {
  std::vector<Address> missing;
  return gather(face, missing);
}

FacePatches::CellRecord FacePatches::recordOf(std::size_t cell) const {
  const auto& element = mesh_.getElements()[cell];
  CellRecord record;
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    record.corners[i] = mesh_.getVertices()[element.vertices[i]].coords;
  }
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    const auto rank = element.neighborRanks[side];
    record.neighborSides[side] = element.neighborSides[side];
    record.faceTypes[side] = element.boundaries[side];
    record.neighborRanks[side] = rank;
    if (element.neighbors[side].hasValue()) {
      record.neighborCells[side] = element.neighbors[side].value();
    } else if (rank != Mpi::mpi.rank()) {
      record.neighborCells[side] =
          mesh_.getGhostlayerMetadata().at(rank)[element.mpiIndices[side]].localId;
    } else {
      // the boundary of the domain
      record.neighborRanks[side] = -1;
    }
  }
  return record;
}

std::optional<FacePatches::CellRecord> FacePatches::find(const Address& address) const {
  if (address.first == Mpi::mpi.rank()) {
    return recordOf(address.second);
  }
  const auto place = fetched_.find(address);
  return place == fetched_.end() ? std::nullopt : std::make_optional(place->second);
}

FacePatch FacePatches::gather(std::size_t face, std::vector<Address>& missing) const {
  const auto& fault = mesh_.getFault()[face];
  const auto addressBehind = [](const CellRecord& record, std::size_t side) {
    return Address{record.neighborRanks[side], record.neighborCells[side]};
  };

  FacePatch patch;
  patch.side = static_cast<std::uint8_t>(fault.side);
  std::vector<Address> addresses;
  std::vector<CellRecord> records;
  std::vector<Eigen::Vector3d> vertices;
  double tolerance = 0;

  // puts a cell into the patch, moved by `shift`
  const auto add =
      [&](const Address& address, const CellRecord& record, const Eigen::Vector3d& shift) {
        PatchCell cell;
        for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
          const Eigen::Vector3d position = Eigen::Vector3d::Map(record.corners[i].data()) + shift;
          cell.corners.col(static_cast<Eigen::Index>(i)) = position;
          const auto known = std::ranges::find_if(vertices, [&](const Eigen::Vector3d& vertex) {
            return (vertex - position).norm() <= tolerance;
          });
          cell.vertices[i] = static_cast<std::size_t>(known - vertices.begin());
          if (known == vertices.end()) {
            vertices.push_back(position);
          }
        }
        cell.neighborSides = record.neighborSides;
        for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
          cell.onFault[side] = record.faceTypes[side] == FaceType::DynamicRupture;
        }
        cell.sideOfFields = LTSWeakSymmetry::sideOf(record.faceTypes);
        patch.cells.push_back(cell);
        addresses.push_back(address);
        records.push_back(record);
      };

  const Address start = fault.element.hasValue()
                            ? Address{Mpi::mpi.rank(), fault.element.value()}
                            : addressBehind(recordOf(fault.neighborElement.value()),
                                            static_cast<std::uint8_t>(fault.neighborSide));
  const auto first = find(start);
  if (!first.has_value()) {
    missing.push_back(start);
    return patch;
  }
  add(start, *first, Eigen::Vector3d::Zero());
  const auto middle = verticesOfSide(patch.cells.front(), patch.side);
  // Where the mesh is periodic, a cell lies next to another one only after a shift, and may be in
  // the patch several times, at different places. Hence everything is found by its position.
  constexpr double RelativeTolerance = 1e-6;
  tolerance = RelativeTolerance *
              std::sqrt(normalOf(cornersOfSide(patch.cells.front().corners, patch.side)).norm());

  // cell by cell, over all faces that have a corner in common with the one in the middle
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      const auto behind = addressBehind(records[place], side);
      if (patch.cells[place].neighbors[side].hasValue() || behind.first < 0) {
        continue;
      }
      const std::size_t sideBehind = static_cast<std::uint8_t>(records[place].neighborSides[side]);
      const Eigen::Vector3d center =
          cornersOfSide(patch.cells[place].corners, side).rowwise().mean();

      std::size_t neighbor = 0;
      while (neighbor < patch.cells.size() &&
             (addresses[neighbor] != behind ||
              (cornersOfSide(patch.cells[neighbor].corners, sideBehind).rowwise().mean() - center)
                      .norm() > tolerance)) {
        ++neighbor;
      }
      if (neighbor == patch.cells.size()) {
        const auto vertexNumbers = verticesOfSide(patch.cells[place], side);
        if (std::ranges::find_first_of(vertexNumbers, middle) == vertexNumbers.end()) {
          continue;
        }
        const auto record = find(behind);
        if (!record.has_value()) {
          missing.push_back(behind);
          continue;
        }
        Eigen::Matrix<double, Cell::Dim, Cell::NumVertices> corners;
        for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
          corners.col(static_cast<Eigen::Index>(i)) =
              Eigen::Vector3d::Map(record->corners[i].data());
        }
        Eigen::Vector3d shift = center - cornersOfSide(corners, sideBehind).rowwise().mean();
        if (shift.norm() <= tolerance) {
          shift.setZero();
        }
        add(behind, *record, shift);
      }
      patch.cells[place].neighbors[side] = neighbor;
      patch.cells[neighbor].neighbors[sideBehind] = place;
    }
  }
  return patch;
}

} // namespace seissol::dr
