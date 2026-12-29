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

/// The vertices and the mesh groups of a number of cells, worked out for each cell on demand: of
/// the cells of a mesh reader, or of cells that no mesh reader has. The arrays of fromMeshReader(),
/// fromPUML() and fromVectors() refer to the data they are made from, which have to outlive them.
struct CellToVertexArray {
  using CellToVertexFunction = std::function<std::array<Eigen::Vector3d, 4>(size_t)>;
  using CellToGroupFunction = std::function<int(size_t)>;
  using CellToTransformFunction =
      std::function<std::unique_ptr<seissol::geometry::CellTransform>(size_t)>;

  /// `elementTransform` maps the reference cell onto a cell; left out, the cell is the
  /// straight-sided one through its vertices. Without `modelCoordinates`, the model is asked where
  /// the cells are.
  CellToVertexArray(size_t size,
                    CellToVertexFunction elementCoordinates,
                    CellToGroupFunction elementGroups,
                    CellToTransformFunction elementTransform = {},
                    CellToVertexFunction modelCoordinates = {});

  size_t size;
  CellToVertexFunction elementCoordinates;
  CellToGroupFunction elementGroups;
  /// what is sampled inside a cell is sampled through this map, which is curved where the cell is;
  /// empty where every cell is straight-sided
  CellToTransformFunction elementTransform;

  /// Whether a cell has a face on a fault, and a function that replaces the values of the cells of
  /// all ranks, each by the mean over the cell and its neighbors (collectively). Both are only
  /// there for all cells of a mesh, where the caller knows the faces between them, and empty else.
  std::function<bool(size_t)> atFault;
  std::function<void(std::vector<double>&)> averageOverNeighbors;

  /// The map of the cell `index`: elementTransform where there is one, and otherwise the
  /// straight-sided cell through its vertices.
  [[nodiscard]] std::unique_ptr<seissol::geometry::CellTransform> transformOf(size_t index) const;

  /// The vertices as the model sees them, where they are not those of the cell: a cell that SeisSol
  /// has put in front of the absorbing boundary takes the parameters of the medium from there (see
  /// ExtrudedCell).
  CellToVertexFunction modelCoordinates;

  /// The map by which the model is asked inside the cell `index`: the one of the cell (see
  /// transformOf()), moved along with its vertices to where modelCoordinates has them.
  [[nodiscard]] std::unique_ptr<seissol::geometry::CellTransform>
      modelTransformOf(size_t index) const;

  static CellToVertexArray fromMeshReader(const seissol::geometry::MeshReader& meshReader);
#ifdef USE_HDF
  /// The cells of a PUML mesh before PUMLReader::getMesh(), which PUMLReader::read read with
  /// `arrays`, with their vertices in the given (canonical) order rather than in the order of the
  /// mesh file.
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
  /// `nodes` on the lattice of that order (see geometry::MeshReader::cellNodes). The model sees the
  /// vertices of the cells at `modelVertices` (see geometry::MeshReader::modelVertices). The array
  /// refers to the vectors, which therefore have to outlive it.
  static CellToVertexArray
      fromVectors(const std::vector<std::array<std::array<double, 3>, 4>>& vertices,
                  const std::vector<int>& groups,
                  std::size_t order,
                  const std::vector<std::vector<CoordinateT>>& nodes,
                  const std::vector<std::array<std::array<double, 3>, 4>>& modelVertices);
  static CellToVertexArray join(std::vector<CellToVertexArray> arrays);
  /// The cells of `array` at `indices`, in that order.
  static CellToVertexArray subset(const CellToVertexArray& array, std::vector<std::size_t> indices);
};

/// Writes the coordinates of the points [first, first + count) to xyz[i * 3 + d], with the points
/// `referencePoints` (in reference coordinates) in every cell of `cells`: point p is point
/// p % referencePoints.size() of the cell p / referencePoints.size(). They are the points at which
/// the model is asked, in the cells as it sees them (CellToVertexArray::modelTransformOf). The map
/// of a cell is set up once per range and cell rather than per point.
void cellPointCoordinates(const CellToVertexArray& cells,
                          const std::vector<std::array<double, Cell::Dim>>& referencePoints,
                          std::size_t first,
                          std::size_t count,
                          double* xyz);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_GEOMETRY_CELLTOVERTEXARRAY_H_
