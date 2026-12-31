// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#include "PlasticityPointGenerator.h"

#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/QueryGenerator.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol::initializer {

std::size_t PlasticityPointGenerator::outputPerCell() const {
  return pointwise_ ? nodes_.size() : 1;
}

std::vector<std::array<double, Cell::Dim>> PlasticityPointGenerator::referencePoints() const {
  // the plasticity nodes of every element, or its barycenter only
  return pointwise_ ? nodes_ : std::vector<std::array<double, Cell::Dim>>{{1 / 4., 1 / 4., 1 / 4.}};
}

std::vector<Eigen::Vector3d> PlasticityPointGenerator::placesIn(std::size_t cell) const {
  const geometry::AffineTransform transform(cellToVertex_.elementCoordinates(cell));
  std::vector<Eigen::Vector3d> places;
  places.reserve(outputPerCell());
  for (const auto& point : referencePoints()) {
    places.push_back(transform.refToSpace(Eigen::Vector3d(point.data())));
  }
  return places;
}

data::DataTable PlasticityPointGenerator::generate() const {
  const auto pointsPerCell = outputPerCell();
  data::DataTable table(cellToVertex_.size * pointsPerCell);
  bindPointSet(
      table,
      [this, points = referencePoints()](std::size_t first, std::size_t count, double* xyz) {
        cellPointCoordinates(cellToVertex_, points, first, count, xyz);
      },
      [this, pointsPerCell](std::size_t first, std::size_t count, std::int32_t* out) {
        for (std::size_t i = 0; i < count; ++i) {
          out[i] = cellToVertex_.elementGroups((first + i) / pointsPerCell);
        }
      });
  return table;
}

} // namespace seissol::initializer
