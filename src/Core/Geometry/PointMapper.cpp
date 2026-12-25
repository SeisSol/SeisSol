// SPDX-FileCopyrightText: 2015 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Rettenberger
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#include "PointMapper.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Parallel/MPI.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mpi.h>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::initializer {

CellPlanes::CellPlanes(const std::array<const CoordinateT*, Cell::NumVertices>& vertices) {
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    // as MeshTools::normal and MeshTools::pointOnPlane give them for a cell of a MeshReader
    const auto& first = *vertices[MeshTools::FACE2NODES[face][0]];
    CoordinateT ab{};
    CoordinateT ac{};
    MeshTools::sub(*vertices[MeshTools::FACE2NODES[face][1]], first, ab);
    MeshTools::sub(*vertices[MeshTools::FACE2NODES[face][2]], first, ac);
    CoordinateT n{};
    MeshTools::cross(ab, ac, n);

    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      equations_[i][face] = n[i];
    }
    equations_[Cell::Dim][face] = -MeshTools::dot(n, first);
    normLengths_[face] = std::sqrt(MeshTools::dot(n, n));
  }

  // The normals are not normalized, their length is twice the area of the face; hence the square
  // root of the largest one is about the edge length of the cell. What lies within a small
  // fraction of it from a face is on that face as far as round-off can tell.
  onFace_ = 1e-8 * std::sqrt(*std::ranges::max_element(normLengths_));
}

CellShape::CellShape(const Corners& corners,
                     std::size_t order,
                     const std::vector<CoordinateT>& nodes)
    : planes_(corners) {
  if (order <= 1) {
    return;
  }
  using Vector = geometry::CellTransform::VectorEigenT;
  std::array<Vector, Cell::NumVertices> vertices;
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    vertices[i] = Vector(corners[i]->data());
  }
  Curved cell{.order = order,
              .nodes = {},
              .offset = 0,
              .straight = geometry::AffineTransform(vertices),
              .map = {}};
  cell.nodes.reserve(nodes.size());
  for (const auto& node : nodes) {
    cell.nodes.emplace_back(node.data());
  }

  const auto lattice = geometry::IsoparametricTransform::latticeNodes(order);
  double nodeOffset = 0;
  for (std::size_t i = 0; i < lattice.size(); ++i) {
    nodeOffset =
        std::max(nodeOffset, (cell.nodes.at(i) - cell.straight.refToSpace(lattice[i])).norm());
  }
  // The offset of a point is a sum over the ones of the nodes, weighted by the Lagrange polynomials
  // of the nodes. None of them exceeds one by much in the cell.
  cell.offset = nodeOffset * static_cast<double>(lattice.size());
  // (else, the nodes are where a straight-sided cell has them)
  if (!planes_.onFace(cell.offset)) {
    curved_ = std::move(cell);
  }
}

CellShape CellShape::ofMeshCell(std::size_t id, const geometry::MeshReader& mesh) {
  const auto& vertices = mesh.getVertices();
  const auto& ids = mesh.getElements()[id].vertices;
  const Corners corners{&vertices[ids[0]].coords,
                        &vertices[ids[1]].coords,
                        &vertices[ids[2]].coords,
                        &vertices[ids[3]].coords};
  return mesh.geometryOrder() > 1 ? CellShape(corners, mesh.geometryOrder(), mesh.cellNodes(id))
                                  : CellShape(corners);
}

bool CellShape::mayHold(const CellPlanes::Fit& fit, double tolerance) const {
  const double beyond = tolerance > 0 ? tolerance / planes_.shortestNormal() : 0.0;
  return fit.distance <= offset() + beyond || planes_.onFace(fit.distance - offset());
}

std::optional<double> CellShape::keyInCurved(const CellPlanes::Point& point, double tolerance) {
  // (key() asks only a curved cell)
  auto& cell = *curved_;
  if (!cell.map.has_value()) {
    cell.map.emplace(cell.order, cell.nodes);
  }
  const auto reference =
      cell.map->findRef(geometry::CellTransform::VectorEigenT(point[0], point[1], point[2]));
  if (!reference.has_value()) {
    return {};
  }
  const auto fit = planes_.fit(CellPlanes::homogeneous(cell.straight.refToSpace(*reference)));
  const auto key = planes_.key(fit);
  // The reference coordinates have a round-off of their own, by which both cells of a face could
  // miss a point on it.
  if (fit.value <= tolerance || key == 0) {
    return key;
  }
  return {};
}

std::vector<bool> findUniqueMeshIds(const Eigen::Vector3d* points,
                                    const seissol::geometry::MeshReader& mesh,
                                    std::size_t numPoints,
                                    std::size_t* meshIds,
                                    double tolerance) {

  const auto& elements = mesh.getElements();

  auto points1 = std::vector<CellPlanes::Point>(numPoints);
  for (std::size_t point = 0; point < numPoints; ++point) {
    points1[point] = CellPlanes::homogeneous(points[point]);
  }

  // A point may lie in more than one cell: on a face or an edge the cells meet at, or within the
  // tolerance of several of them. The cell that is taken must not depend on which thread got to it
  // first, nor on how the mesh is partitioned, so the candidates are ranked by a key that is the
  // same wherever they are looked at:
  //   - a cell that holds the point up to round-off has the key zero; all of them are alike,
  //   - a cell that holds it only within the tolerance has the key by which it misses the point,
  //   - between cells of the same key, the one with the smallest global id wins.
  struct Candidate {
    double key{std::numeric_limits<double>::infinity()};
    std::size_t globalId{std::numeric_limits<std::size_t>::max()};
  };
  const auto better = [](const Candidate& a, const Candidate& b) {
    return a.key < b.key || (a.key == b.key && a.globalId < b.globalId);
  };

  std::vector<Candidate> best(numPoints);

  // an index loop; OpenMP loop constructs take range-based loops only from OpenMP 5.0 on
#pragma omp parallel for schedule(static)
  // NOLINTNEXTLINE(modernize-loop-convert)
  for (std::size_t elem = 0; elem < elements.size(); ++elem) {
    const auto& element = elements[elem];
    auto shape = CellShape::ofMeshCell(elem, mesh);

    for (std::size_t point = 0; point < numPoints; ++point) {
      const auto key = shape.key(points1[point], tolerance);

      if (key.has_value()) {
        // meaning: we're below tolerance to consider the cell
        const Candidate candidate{.key = *key, .globalId = element.globalId};

#pragma omp critical
        {
          if (better(candidate, best[point])) {
            best[point] = candidate;
            meshIds[point] = element.localId;
          }
        }
      }
    }
  }

  // now over all ranks: first the key, then the global id among the cells that share the best key
  std::vector<double> keys(numPoints);
  std::vector<std::uint64_t> globalIds(numPoints);
  for (std::size_t point = 0; point < numPoints; ++point) {
    keys[point] = best[point].key;
    globalIds[point] = static_cast<std::uint64_t>(best[point].globalId);
  }
  return assignPoints(keys, globalIds);
}

std::vector<bool> assignPoints(const std::vector<double>& keys,
                               const std::vector<std::uint64_t>& ids) {
  auto bestKeys = keys;
  seissol::Mpi::mpi.allreduceContainer(bestKeys, MPI_MIN);

  std::vector<std::uint64_t> bestIds(ids.size());
  for (std::size_t point = 0; point < ids.size(); ++point) {
    bestIds[point] =
        keys[point] == bestKeys[point] ? ids[point] : std::numeric_limits<std::uint64_t>::max();
  }
  seissol::Mpi::mpi.allreduceContainer(bestIds, MPI_MIN);

  std::vector<bool> assigned(keys.size());
  for (std::size_t point = 0; point < keys.size(); ++point) {
    assigned[point] = keys[point] < std::numeric_limits<double>::infinity() &&
                      keys[point] == bestKeys[point] && ids[point] == bestIds[point];
  }
  return assigned;
}

} // namespace seissol::initializer
