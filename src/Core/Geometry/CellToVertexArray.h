// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_CORE_GEOMETRY_CELLTOVERTEXARRAY_H_
#define SEISSOL_SRC_CORE_GEOMETRY_CELLTOVERTEXARRAY_H_

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/PUMLReader.h"

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

namespace seissol::initializer {

// temporary struct until we have something like a lazy vector/iterator "map" (as in on-demand,
// element-wise function application)
struct CellToVertexArray {
  using CellToVertexFunction = std::function<std::array<Eigen::Vector3d, 4>(size_t)>;
  using CellToGroupFunction = std::function<int(size_t)>;
  using CellToTransformFunction =
      std::function<std::unique_ptr<seissol::geometry::CellTransform>(size_t)>;
  using CellToSlowdownFunction = std::function<double(size_t)>;

  /// `elementTransform` maps the reference cell onto a cell; left out, the cell is the
  /// straight-sided one through its vertices
  CellToVertexArray(size_t size,
                    CellToVertexFunction elementCoordinates,
                    CellToGroupFunction elementGroups,
                    CellToTransformFunction elementTransform = {});

  size_t size;
  CellToVertexFunction elementCoordinates;
  CellToGroupFunction elementGroups;
  /// what is sampled inside a cell is sampled through this map, which is curved where the cell is;
  /// empty where every cell is straight-sided
  CellToTransformFunction elementTransform;
  /// how many times slower the waves of a cell are than its material has them (Element::slowdown);
  /// empty where they are in no cell
  CellToSlowdownFunction slowdown;

  /// Whether a cell has a face on a fault, and functions that replace the values of the cells of
  /// all ranks (collectively): each by the mean over the cell and its neighbors, and each by the
  /// smallest one among the cell and those that the faces of faults connect it with. They are only
  /// there for all cells of a mesh, where the caller knows the faces between them, and empty else.
  std::function<bool(size_t)> atFault;
  std::function<void(std::vector<double>&)> averageOverNeighbors;
  std::function<void(std::vector<size_t>&)> smallestAcrossFaults;

  /// The map of the cell `index`: elementTransform where there is one, and otherwise the
  /// straight-sided cell through its vertices.
  [[nodiscard]] std::unique_ptr<seissol::geometry::CellTransform> transformOf(size_t index) const;

  static CellToVertexArray fromMeshReader(const seissol::geometry::MeshReader& meshReader);
#ifdef USE_HDF
  /// The cells of a PUML mesh before PUMLReader::getMesh(), which PUMLReader::read read with
  /// `arrays`, with their vertices in the given (canonical) order rather than in the order of the
  /// mesh file. The array refers to vertexOrders, which therefore has to outlive it.
  static CellToVertexArray
      fromPUML(const seissol::geometry::PumlMesh& mesh,
               const seissol::geometry::PumlCellArrays& arrays,
               const std::vector<seissol::geometry::VertexOrder>& vertexOrders);
  static CellToVertexArray
      fromPUML(const seissol::geometry::PumlMesh& mesh,
               const seissol::geometry::PumlCellArrays& arrays,
               std::vector<seissol::geometry::VertexOrder>&& vertexOrders) = delete;
#endif
  static CellToVertexArray
      fromVectors(const std::vector<std::array<std::array<double, 3>, 4>>& vertices,
                  const std::vector<int>& groups);
  /// The same for cells that may be curved: where `order` is above one, a cell maps through its
  /// `nodes` on the lattice of that order (see geometry::MeshReader::cellNodes). The array refers
  /// to the vectors, which therefore have to outlive it.
  static CellToVertexArray
      fromVectors(const std::vector<std::array<std::array<double, 3>, 4>>& vertices,
                  const std::vector<int>& groups,
                  std::size_t order,
                  const std::vector<std::vector<CoordinateT>>& nodes);
  static CellToVertexArray join(std::vector<CellToVertexArray> arrays);
  /// The cells of `array` at `indices`, in that order.
  static CellToVertexArray subset(const CellToVertexArray& array, std::vector<std::size_t> indices);
};

/// Writes the coordinates of the points [first, first + count) to xyz[i * 3 + d], with the points
/// `referencePoints` (in reference coordinates) in every cell of `cells`: point p is point
/// p % referencePoints.size() of the cell p / referencePoints.size(), through the map of the cell
/// (CellToVertexArray::transformOf), which is set up once per range and cell rather than per point.
void cellPointCoordinates(const CellToVertexArray& cells,
                          const std::vector<std::array<double, Cell::Dim>>& referencePoints,
                          std::size_t first,
                          std::size_t count,
                          double* xyz);

/// CellToVertexArray::slowdown at the points of `cells`, where every cell has `pointsPerCell` of
/// them, one cell after the other. Refers to `cells`.
std::function<double(std::size_t)> slowdownAtPoints(const CellToVertexArray& cells,
                                                    std::size_t pointsPerCell);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_GEOMETRY_CELLTOVERTEXARRAY_H_
