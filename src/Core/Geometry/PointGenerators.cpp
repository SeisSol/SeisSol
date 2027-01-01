// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PointGenerators.h"

#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/QueryGenerator.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace seissol::initializer {

bool samePoints(const CellPoints& first, const CellPoints& second) {
  if (first.size() != second.size()) {
    return false;
  }
  for (std::size_t i = 0; i < first.size(); ++i) {
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      if (std::abs(first[i][d] - second[i][d]) > 1e-10) {
        return false;
      }
    }
  }
  return true;
}

CellPoints pulledInward(CellPoints points) {
  for (auto& point : points) {
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      point[d] = (1 - InwardPull) * point[d] + InwardPull * Cell::ReferenceBarycenter[d];
    }
  }
  return points;
}

std::size_t NodalPointGenerator::outputPerCell() const { return pointwise_ ? points_.size() : 1; }

data::DataTable NodalPointGenerator::generate() const {
  const auto pointsPerCell = outputPerCell();

  // the points in every cell, or its barycenter only
  auto referencePoints = pointwise_ ? points_ : CellPoints{Cell::ReferenceBarycenter};

  data::DataTable table(cellToVertex_.size * pointsPerCell);
  bindPointSet(
      table,
      [this, referencePoints = std::move(referencePoints)](
          std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, referencePoints, first, count, xyz);
      },
      [this, pointsPerCell](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((first + i) / pointsPerCell);
        }
      });
  return table;
}

FacePointGenerator::FacePointGenerator(CellToVertexArray cellToVertex, const FacePoints& points)
    : cellToVertex_(std::move(cellToVertex)) {
  points_.reserve(Cell::NumFaces * points.size());
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    for (std::size_t i = 0; i < points.size(); ++i) {
      points_.push_back(referencePoint(points, side, i));
    }
  }
}

std::array<double, Cell::Dim>
    FacePointGenerator::referencePoint(const FacePoints& points, std::size_t side, std::size_t i) {
  const auto onFace = seissol::geometry::ReferenceFaceMap(side).faceToCell(
      seissol::geometry::ReferenceFaceMap::FaceVectorT(points[i][0], points[i][1]));
  std::array<double, Cell::Dim> inside{};
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    inside[d] = (1 - InwardPull) * onFace[d] + InwardPull * Cell::ReferenceBarycenter[d];
  }
  return inside;
}

std::size_t FacePointGenerator::outputPerCell() const { return points_.size(); }

data::DataTable FacePointGenerator::generate() const {
  const auto pointsPerCell = outputPerCell();
  data::DataTable table(cellToVertex_.size * pointsPerCell);
  bindPointSet(
      table,
      [this](std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, points_, first, count, xyz);
      },
      [this, pointsPerCell](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((first + i) / pointsPerCell);
        }
      });
  return table;
}

} // namespace seissol::initializer
