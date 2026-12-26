// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BoxMesh.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"

#include <PUML/DataHandle.h>
#include <PUML/PUML.h>
#include <PUML/Types.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::geometry {

namespace {

/// The six tetrahedra of a cube (Kuhn): each runs from the corner (0,0,0) along one axis after the
/// other to the corner (1,1,1), in one of the six orders of the axes.
constexpr std::array<std::array<std::size_t, Cell::Dim>, 6> AxisOrders{{
    {0, 1, 2},
    {0, 2, 1},
    {1, 0, 2},
    {1, 2, 0},
    {2, 0, 1},
    {2, 1, 0},
}};

/// The vertex opposite PUML face p of a tetrahedron, in the vertex order of the cell (see
/// PUML::Numbering<TETRAHEDRON>).
constexpr std::array<std::size_t, Cell::NumFaces> PumlFaceMissingVertex{3, 2, 0, 1};

using Corner = std::array<std::size_t, Cell::Dim>;

/// The corners of the tetrahedron `tet` of a cube, relative to the cube.
std::array<Corner, Cell::NumVertices> tetCorners(std::size_t tet) {
  std::array<Corner, Cell::NumVertices> corners{};
  for (std::size_t k = 1; k < Cell::NumVertices; ++k) {
    corners[k] = corners[k - 1];
    corners[k][AxisOrders[tet][k - 1]] = 1;
  }
  return corners;
}

} // namespace

std::size_t boxCellCount(const BoxMeshSpec& spec) {
  return AxisOrders.size() * spec.cubes[0] * spec.cubes[1] * spec.cubes[2];
}

std::unique_ptr<PUMLReader> readBoxMesh(const BoxMeshSpec& spec,
                                        const FaceMap& faceMap,
                                        const initializer::parameters::MeshTransform& transform) {
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    if (spec.cubes[d] == 0 || (spec.periodic[d] && spec.cubes[d] < 2)) {
      logError() << "A box needs one cube along each axis at least, and two along a periodic one;"
                 << "got" << spec.cubes[d] << "along axis" << d << ".";
    }
  }
  const auto& cubes = spec.cubes;
  const bool periodic = spec.periodic[0] || spec.periodic[1] || spec.periodic[2];

  // the vertices of the cubes, z the fastest
  const std::array<std::size_t, Cell::Dim> points{cubes[0] + 1, cubes[1] + 1, cubes[2] + 1};
  const auto vertexId = [&](const Corner& point) {
    return static_cast<PUML::GlobalId>((point[0] * points[1] + point[1]) * points[2] + point[2]);
  };
  // the same vertex for the topology, where the ends of a periodic axis are one
  const auto topologyId = [&](Corner point) {
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      if (spec.periodic[d] && point[d] == cubes[d]) {
        point[d] = 0;
      }
    }
    return vertexId(point);
  };

  PumlMesh mesh;
  mesh.setComm(Mpi::mpi.comm());
  mesh.setTotalSize(PUML::DataType::Cell, boxCellCount(spec));
  mesh.setTotalSize(PUML::DataType::Vertex, points[0] * points[1] * points[2]);

  const auto rank = Mpi::mpi.rank();
  const auto [firstCell, cellCount] = mesh.distributor(PUML::DataType::Cell).offsetAndSize(rank);
  const auto [firstVertex, vertexCount] =
      mesh.distributor(PUML::DataType::Vertex).offsetAndSize(rank);

  std::vector<double> coordinates(vertexCount * Cell::Dim);
  for (std::size_t i = 0; i < vertexCount; ++i) {
    auto id = firstVertex + i;
    Corner point{};
    for (std::size_t d = Cell::Dim; d-- > 0;) {
      point[d] = id % points[d];
      id /= points[d];
    }
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      coordinates[i * Cell::Dim + d] = spec.origin[d] + spec.extent[d] *
                                                            static_cast<double>(point[d]) /
                                                            static_cast<double>(cubes[d]);
    }
  }

  std::vector<PUML::GlobalId> connectivity(cellCount * Cell::NumVertices);
  std::vector<PUML::GlobalId> topology(periodic ? cellCount * Cell::NumVertices : 0);
  std::vector<int> groups(cellCount);
  std::vector<std::uint64_t> boundaries(cellCount);
  std::vector<std::size_t> cellIds(cellCount);
  for (std::size_t i = 0; i < cellCount; ++i) {
    const auto id = firstCell + i;
    cellIds[i] = id;
    auto cube = id / AxisOrders.size();
    Corner origin{};
    for (std::size_t d = Cell::Dim; d-- > 0;) {
      origin[d] = cube % cubes[d];
      cube /= cubes[d];
    }

    const auto corners = tetCorners(id % AxisOrders.size());
    CoordinateT center{};
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      Corner point{};
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        point[d] = origin[d] + corners[k][d];
        center[d] += (spec.origin[d] + spec.extent[d] * static_cast<double>(point[d]) /
                                           static_cast<double>(cubes[d])) /
                     Cell::NumVertices;
      }
      connectivity[i * Cell::NumVertices + k] = vertexId(point);
      if (periodic) {
        topology[i * Cell::NumVertices + k] = topologyId(point);
      }
    }
    groups[i] = spec.group ? spec.group(center) : 1;

    // a face at an end of an axis that is not periodic lies on the boundary of the box
    std::uint64_t tags = 0;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        if (spec.periodic[d]) {
          continue;
        }
        bool lower = origin[d] == 0;
        bool upper = origin[d] + 1 == cubes[d];
        for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
          if (k != PumlFaceMissingVertex[face]) {
            lower = lower && corners[k][d] == 0;
            upper = upper && corners[k][d] == 1;
          }
        }
        if (lower || upper) {
          const auto tag = spec.boundaryTags[d][upper ? 1 : 0];
          tags |= static_cast<std::uint64_t>(tag & 0xff) << (8 * face);
        }
      }
    }
    boundaries[i] = tags;
  }

  mesh.setConnectivity(mesh.addDataArray(
      "connectivity", connectivity.data(), PUML::DataType::Cell, {Cell::NumVertices}));
  mesh.setGeometry(
      mesh.addDataArray("geometry", coordinates.data(), PUML::DataType::Vertex, {Cell::Dim}));

  PumlCellArrays arrays;
  arrays.boundaryFormat = initializer::parameters::BoundaryFormat::I32;
  arrays.group = mesh.addDataArray(pumldata::Group, groups.data(), PUML::DataType::Cell, {});
  arrays.boundary =
      mesh.addDataArray(pumldata::Boundary, boundaries.data(), PUML::DataType::Cell, {});
  arrays.cellIdsAsInFile =
      mesh.addDataArray(pumldata::CellIdsAsInFile, cellIds.data(), PUML::DataType::Cell, {});

  std::optional<PUML::DataHandle<PUML::GlobalId>> topologyHandle;
  if (periodic) {
    topologyHandle = mesh.addDataArray(
        pumldata::Topology, topology.data(), PUML::DataType::Cell, {Cell::NumVertices});
  }

  logInfo() << "Box of" << cubes[0] << "x" << cubes[1] << "x" << cubes[2]
            << "cubes:" << boxCellCount(spec) << "cells.";
  return std::make_unique<PUMLReader>(std::move(mesh), arrays, faceMap, topologyHandle, transform);
}

} // namespace seissol::geometry
