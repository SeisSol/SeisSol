// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_POINTGENERATORS_H_
#define SEISSOL_SRC_CORE_GEOMETRY_POINTGENERATORS_H_

#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/QueryGenerator.h"

#include <array>
#include <cstddef>
#include <functional>
#include <utility>
#include <vector>

namespace seissol::initializer {

/// Points in the coordinates of the reference cell.
using CellPoints = std::vector<std::array<double, Cell::Dim>>;

/// Points in the coordinates of the reference face.
using FacePoints = std::vector<std::array<double, Face::Dim>>;

/// How far a point on a face of a cell is pulled into the cell before the material is queried
/// there, as a fraction of the way to the barycentre of the cell. A point on a face of the mesh
/// lies on the boundary between two cells, and which side the model answers with there is a matter
/// of convention and of rounding, not of the cell -- where the material jumps across the face, a
/// layer boundary the mesh follows, say. Pulled inside, the point reads the material of the cell it
/// is asked for, which is what each side of the face sees, while a smooth material moves by far
/// less than the discretization sees.
constexpr double InwardPull = 1e-6;

/// Whether two sets are the same points, in the same order.
bool samePoints(const CellPoints& first, const CellPoints& second);

/// The points `points`, each pulled into the reference cell by InwardPull.
CellPoints pulledInward(CellPoints points);

/// Queries the points `points` in every cell, or only its barycenter if not `pointwise`.
class NodalPointGenerator : public QueryGenerator {
  public:
  NodalPointGenerator(CellToVertexArray cellToVertex, CellPoints points, bool pointwise = true)
      : cellToVertex_(std::move(cellToVertex)), points_(std::move(points)), pointwise_(pointwise) {}
  [[nodiscard]] data::DataTable generate() const override;
  [[nodiscard]] std::size_t outputPerCell() const override;
  [[nodiscard]] std::function<double(std::size_t)> slowdown() const override {
    return slowdownAtPoints(cellToVertex_, outputPerCell());
  }

  private:
  CellToVertexArray cellToVertex_;
  CellPoints points_;
  bool pointwise_{true};
};

/// Queries the four faces of every cell at the points `points` of the reference face, each pulled
/// into the cell by InwardPull; per cell, the points of face 0 come first, then those of face 1,
/// and so on.
class FacePointGenerator : public QueryGenerator {
  public:
  FacePointGenerator(CellToVertexArray cellToVertex, const FacePoints& points);

  /// Where point `i` of `points` on face `side` of the reference cell lies in that cell, pulled
  /// into it by InwardPull: the point the material is asked at, before the cell is mapped to space.
  static std::array<double, Cell::Dim>
      referencePoint(const FacePoints& points, std::size_t side, std::size_t i);

  [[nodiscard]] data::DataTable generate() const override;
  [[nodiscard]] std::size_t outputPerCell() const override;
  [[nodiscard]] std::function<double(std::size_t)> slowdown() const override {
    return slowdownAtPoints(cellToVertex_, outputPerCell());
  }

  private:
  CellToVertexArray cellToVertex_;
  // the points of all faces in the reference cell, the same for every cell
  CellPoints points_;
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_GEOMETRY_POINTGENERATORS_H_
