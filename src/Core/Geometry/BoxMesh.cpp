// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BoxMesh.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/Geometry/PUMLReader.h"
#include "Core/Parallel/MPI.h"

#include <PUML/DataHandle.h>
#include <PUML/PUML.h>
#include <PUML/Types.h>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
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

/// The largest boundary tag of a face, which has eight bits (see BoundaryFormat::I32).
constexpr std::uint32_t MaxTag = 0xff;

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

/// The end of its cube along the axis `d`, 0 for the lower and 1 for the upper one, in which the
/// face `face` of the tetrahedron with the corners `corners` lies, if it lies in one.
std::optional<std::size_t> endOfFace(const std::array<Corner, Cell::NumVertices>& corners,
                                     std::size_t face,
                                     std::size_t d) {
  std::optional<std::size_t> end;
  for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
    if (k == PumlFaceMissingVertex[face]) {
      continue;
    }
    if (end.has_value() && end.value() != corners[k][d]) {
      return {};
    }
    end = corners[k][d];
  }
  return end;
}

/// The axis that `fault` is normal to: the one along which it has no extent.
std::size_t normalOf(const BoxFault& fault) {
  std::size_t normal = 0;
  while (normal + 1 < Cell::Dim && fault.planes[normal][0] != fault.planes[normal][1]) {
    ++normal;
  }
  return normal;
}

/// Ends the run if the box `spec` cannot be meshed.
void checkBox(const BoxMeshSpec& spec) {
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    if (spec.cubes[d] == 0 || (spec.periodic[d] && spec.cubes[d] < 2)) {
      logError() << "A box needs one cube along each axis at least, and two along a periodic one;"
                 << "got" << spec.cubes[d] << "along axis" << d << ".";
    }
    const auto& planes = spec.planes[d];
    if (!planes.empty() && planes.size() != spec.cubes[d] + 1) {
      logError() << "A box of" << spec.cubes[d] << "cubes along axis" << d << "has"
                 << spec.cubes[d] + 1 << "grid planes along it; got" << planes.size() << ".";
    }
    if (std::ranges::adjacent_find(planes, std::ranges::greater_equal{}) != planes.end()) {
      logError() << "The grid planes of a box have to ascend; those along axis" << d << "do not.";
    }
  }
  for (const auto& fault : spec.faults) {
    const auto normal = normalOf(fault);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      const auto [first, last] = fault.planes[d];
      const bool fits = d == normal ? first == last && first > 0 && first < spec.cubes[d]
                                    : first < last && last <= spec.cubes[d];
      if (!fits) {
        logError() << "A fault in a box is a rectangle in one of its grid planes, with cubes on"
                   << "both sides of it. Along axis" << d << ", it reaches from grid plane" << first
                   << "to" << last << "of" << spec.cubes[d] << ".";
      }
    }
    if (fault.tag > MaxTag) {
      logError() << "The tag of a fault in a box is at most" << MaxTag << "; got" << fault.tag
                 << ".";
    }
  }
}

} // namespace

std::size_t boxCellCount(const BoxMeshSpec& spec) {
  return AxisOrders.size() * spec.cubes[0] * spec.cubes[1] * spec.cubes[2];
}

std::size_t boxVertexCount(const BoxMeshSpec& spec) {
  return (spec.cubes[0] + 1) * (spec.cubes[1] + 1) * (spec.cubes[2] + 1);
}

std::vector<double> boxPlanes(const BoxMeshSpec& spec, std::size_t d) {
  if (!spec.planes[d].empty()) {
    return spec.planes[d];
  }
  std::vector<double> planes(spec.cubes[d] + 1);
  for (std::size_t i = 0; i < planes.size(); ++i) {
    planes[i] = spec.origin[d] +
                spec.extent[d] * static_cast<double>(i) / static_cast<double>(spec.cubes[d]);
  }
  return planes;
}

std::unique_ptr<PUMLReader>
    readBoxMesh(const BoxMeshSpec& spec,
                const FaceMap& faceMap,
                const initializer::parameters::MeshTransform& transform,
                const initializer::parameters::AbsorbingLayerParameters& layers) {
  checkBox(spec);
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
  const std::array<std::vector<double>, Cell::Dim> planes{
      boxPlanes(spec, 0), boxPlanes(spec, 1), boxPlanes(spec, 2)};

  PumlMesh mesh;
  mesh.setComm(Mpi::mpi.comm());
  mesh.setTotalSize(PUML::DataType::Cell, boxCellCount(spec));
  mesh.setTotalSize(PUML::DataType::Vertex, boxVertexCount(spec));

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
      coordinates[i * Cell::Dim + d] = planes[d][point[d]];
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

    auto corners = tetCorners(id % AxisOrders.size());
    if (spec.mirrored) {
      for (auto& corner : corners) {
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          corner[d] = origin[d] % 2 == 0 ? corner[d] : 1 - corner[d];
        }
      }
    }
    CoordinateT center{};
    for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
      Corner point{};
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        point[d] = origin[d] + corners[k][d];
        center[d] += planes[d][point[d]] / Cell::NumVertices;
      }
      connectivity[i * Cell::NumVertices + k] = vertexId(point);
      if (periodic) {
        topology[i * Cell::NumVertices + k] = topologyId(point);
      }
    }
    groups[i] = spec.group ? spec.group(center) : 1;

    // the tag of a face: that of the boundary of the box at the ends of the axes that are not
    // periodic, and inside of the box that of the fault it lies on
    const auto tagOf = [&](std::size_t face) -> std::uint32_t {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        const auto end = endOfFace(corners, face, d);
        if (end.has_value() && !spec.periodic[d] &&
            origin[d] + end.value() == end.value() * cubes[d]) {
          return spec.boundaryTags[d][end.value()];
        }
      }
      for (const auto& fault : spec.faults) {
        const auto normal = normalOf(fault);
        const auto end = endOfFace(corners, face, normal);
        bool inside = end.has_value() && origin[normal] + end.value() == fault.planes[normal][0];
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          inside = inside && (d == normal ||
                              (fault.planes[d][0] <= origin[d] && origin[d] < fault.planes[d][1]));
        }
        if (inside) {
          return fault.tag;
        }
      }
      return 0;
    };
    std::uint64_t tags = 0;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      tags |= static_cast<std::uint64_t>(tagOf(face) & MaxTag) << (8 * face);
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
  return std::make_unique<PUMLReader>(
      std::move(mesh), arrays, faceMap, topologyHandle, transform, layers);
}

} // namespace seissol::geometry
