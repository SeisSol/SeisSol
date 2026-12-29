// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "CellToVertexArray.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PUMLReader.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#ifdef USE_HDF
// PUML.h needs to be included before Downward.h

#include <PUML/Downward.h>
#include <PUML/Types.h>
#endif

namespace seissol::initializer {

namespace {

std::array<Eigen::Vector3d, Cell::NumVertices>
    vectorsOf(const std::array<CoordinateT, Cell::NumVertices>& vertices) {
  std::array<Eigen::Vector3d, Cell::NumVertices> vectors;
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    vectors[i] << vertices[i][0], vertices[i][1], vertices[i][2];
  }
  return vectors;
}

} // namespace

CellToVertexArray::CellToVertexArray(size_t size,
                                     CellToVertexFunction elementCoordinates,
                                     CellToGroupFunction elementGroups,
                                     CellToTransformFunction elementTransform,
                                     CellToVertexFunction modelCoordinates)
    : size(size), elementCoordinates(std::move(elementCoordinates)),
      elementGroups(std::move(elementGroups)), elementTransform(std::move(elementTransform)),
      modelCoordinates(modelCoordinates ? std::move(modelCoordinates) : this->elementCoordinates) {}

std::unique_ptr<seissol::geometry::CellTransform>
    CellToVertexArray::transformOf(size_t index) const {
  if (elementTransform) {
    return elementTransform(index);
  }
  return std::make_unique<seissol::geometry::AffineTransform>(elementCoordinates(index));
}

std::unique_ptr<seissol::geometry::CellTransform>
    CellToVertexArray::modelTransformOf(size_t index) const {
  const auto places = modelCoordinates(index);
  if (!elementTransform) {
    return std::make_unique<seissol::geometry::AffineTransform>(places);
  }
  auto transform = elementTransform(index);
  const auto vertices = elementCoordinates(index);
  if (places == vertices) {
    return transform;
  }
  std::array<Eigen::Vector3d, Cell::NumVertices> moves;
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    moves[i] = places[i] - vertices[i];
  }
  return std::make_unique<seissol::geometry::MovedTransform>(std::move(transform), moves);
}

CellToVertexArray
    CellToVertexArray::fromMeshReader(const seissol::geometry::MeshReader& meshReader) {
  const auto& elements = meshReader.getElements();
  const auto& vertices = meshReader.getVertices();

  auto array = CellToVertexArray(
      elements.size(),
      [&](size_t index) {
        std::array<Eigen::Vector3d, 4> verts;
        for (size_t i = 0; i < Cell::NumVertices; ++i) {
          const auto vindex = elements[index].vertices[i];
          const auto& vertex = vertices[vindex];
          verts[i] << vertex.coords[0], vertex.coords[1], vertex.coords[2];
        }
        return verts;
      },
      [&](size_t index) { return elements[index].group; },
      meshReader.geometryOrder() > 1 ? CellToTransformFunction([&meshReader](size_t index) {
        return seissol::geometry::cellTransformOf(index, meshReader);
      })
                                     : CellToTransformFunction{},
      [&](size_t index) { return vectorsOf(meshReader.modelVertices(elements[index])); });
  array.atFault = [&](size_t index) {
    const auto& boundaries = elements[index].boundaries;
    return std::ranges::find(boundaries, FaceType::DynamicRupture) != boundaries.end();
  };
  return array;
}

#ifdef USE_HDF
CellToVertexArray
    CellToVertexArray::fromPUML(const seissol::geometry::PumlMesh& mesh,
                                const seissol::geometry::PumlCellArrays& arrays,
                                const std::vector<seissol::geometry::VertexOrder>& vertexOrders) {
  const auto groups = mesh.data(arrays.group);
  const auto& elements = mesh.cells();
  const auto& vertices = mesh.vertices();
  assert(vertexOrders.size() == elements.size());
  const auto coordinates = [&mesh, &elements, &vertices, &vertexOrders](size_t cell) {
    std::array<Eigen::Vector3d, 4> x;
    PUML::LocalId vertLids[Cell::NumVertices]{};
    PUML::Downward::vertices(mesh, elements[cell], vertLids);
    const auto& order = vertexOrders[cell];
    for (std::size_t vtx = 0; vtx < Cell::NumVertices; ++vtx) {
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        x[vtx](d) = vertices[vertLids[order[vtx]]].coordinate()[d];
      }
    }
    return x;
  };
  const auto groupOf = [groups](size_t cell) { return groups[cell]; };
  // the nodes of a higher order travel with the cells only where the build has curved ones
  const auto transformOf = BuildCurvilinear && arrays.highOrder.order.valid()
                               ? CellToTransformFunction(seissol::geometry::cellTransformsOf(
                                     mesh, arrays.highOrder, vertexOrders))
                               : CellToTransformFunction{};
  if (!arrays.extruded.valid()) {
    return CellToVertexArray(elements.size(), coordinates, groupOf, transformOf);
  }
  const auto extruded = mesh.raggedData(arrays.extruded);
  return CellToVertexArray(
      elements.size(),
      coordinates,
      groupOf,
      transformOf,
      [coordinates, extruded, &vertexOrders](size_t cell) {
        return extruded.count(cell) == 0
                   ? coordinates(cell)
                   : vectorsOf(geometry::extrudedCellOf(extruded.begin(cell), vertexOrders[cell])
                                   .origins);
      });
}
#endif

CellToVertexArray CellToVertexArray::fromVectors(
    const std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>>& vertices,
    const std::vector<int>& groups) {
  assert(vertices.size() == groups.size());

  return CellToVertexArray(
      vertices.size(),
      [&](size_t idx) {
        std::array<Eigen::Vector3d, Cell::NumVertices> verts;
        for (size_t i = 0; i < Cell::NumVertices; ++i) {
          verts[i] << vertices[idx][i][0], vertices[idx][i][1], vertices[idx][i][2];
        }
        return verts;
      },
      [&](size_t i) { return groups[i]; });
}

CellToVertexArray CellToVertexArray::fromVectors(
    const std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>>& vertices,
    const std::vector<int>& groups,
    std::size_t order,
    const std::vector<std::vector<CoordinateT>>& nodes,
    const std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>>&
        modelVertices) {
  auto array = fromVectors(vertices, groups);
  assert(modelVertices.size() == vertices.size());
  array.modelCoordinates = [&modelVertices](size_t idx) { return vectorsOf(modelVertices[idx]); };
  if (order > 1) {
    assert(nodes.size() == vertices.size());
    array.elementTransform = [order, &nodes](size_t idx) {
      std::vector<seissol::geometry::CellTransform::VectorEigenT> cellNodes;
      cellNodes.reserve(nodes[idx].size());
      for (const auto& node : nodes[idx]) {
        cellNodes.emplace_back(node[0], node[1], node[2]);
      }
      return std::unique_ptr<seissol::geometry::CellTransform>(
          std::make_unique<seissol::geometry::IsoparametricTransform>(order, cellNodes));
    };
  }
  return array;
}

CellToVertexArray CellToVertexArray::join(std::vector<CellToVertexArray> arrays) {
  std::size_t totalSize = 0;
  std::vector<std::size_t> sizes(arrays.size());
  std::vector<std::size_t> offsets(arrays.size());
  for (std::size_t i = 0; i < arrays.size(); ++i) {
    offsets[i] = totalSize;
    totalSize += arrays[i].size;
    sizes[i] = totalSize;
  }
  // a map per cell only where one of the arrays has curved cells
  bool curved = false;
  for (const auto& array : arrays) {
    curved = curved || static_cast<bool>(array.elementTransform);
  }
  return CellToVertexArray(
      totalSize,
      [=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].elementCoordinates(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      },
      [=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].elementGroups(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      },
      curved ? CellToTransformFunction([=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].transformOf(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      })
             : CellToTransformFunction{},
      [=](size_t idx) {
        for (std::size_t i = 0; i < sizes.size(); ++i) {
          if (idx < sizes[i]) {
            return arrays[i].modelCoordinates(idx - offsets[i]);
          }
        }
        throw std::out_of_range(std::to_string(idx) + " vs " + std::to_string(totalSize));
      });
}

CellToVertexArray CellToVertexArray::subset(const CellToVertexArray& array,
                                            std::vector<std::size_t> indices) {
  const auto shared = std::make_shared<const std::vector<std::size_t>>(std::move(indices));
  return CellToVertexArray(
      shared->size(),
      [array, shared](size_t idx) { return array.elementCoordinates((*shared)[idx]); },
      [array, shared](size_t idx) { return array.elementGroups((*shared)[idx]); },
      array.elementTransform ? CellToTransformFunction([array, shared](size_t idx) {
        return array.elementTransform((*shared)[idx]);
      })
                             : CellToTransformFunction{},
      [array, shared](size_t idx) { return array.modelCoordinates((*shared)[idx]); });
}

void cellPointCoordinates(const CellToVertexArray& cells,
                          const std::vector<std::array<double, Cell::Dim>>& referencePoints,
                          std::size_t first,
                          std::size_t count,
                          double* xyz) {
  const auto pointsPerCell = referencePoints.size();
  std::unique_ptr<seissol::geometry::CellTransform> transform;
  std::size_t transformCell = 0;
  for (std::size_t i = 0; i < count; ++i) {
    const auto point = first + i;
    const auto cell = point / pointsPerCell;
    if (transform == nullptr || transformCell != cell) {
      transform = cells.modelTransformOf(cell);
      transformCell = cell;
    }
    const auto transformed = transform->refToSpace(referencePoints[point % pointsPerCell]);
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      xyz[i * Cell::Dim + d] = transformed[d];
    }
  }
}

} // namespace seissol::initializer
