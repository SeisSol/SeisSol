// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYPOINTGENERATOR_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYPOINTGENERATOR_H_

#include "Core/Common/Constants.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Geometry/QueryGenerator.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace seissol::initializer {

/// Queries the nodes of the plasticity of a configuration in each cell, given in reference
/// coordinates, or only the barycenter if not pointwise.
class PlasticityPointGenerator : public QueryGenerator {
  public:
  PlasticityPointGenerator(CellToVertexArray cellToVertex,
                           std::vector<std::array<double, Cell::Dim>> nodes,
                           bool pointwise = true)
      : cellToVertex_(std::move(cellToVertex)), nodes_(std::move(nodes)), pointwise_(pointwise) {}
  [[nodiscard]] data::DataTable generate() const override;
  [[nodiscard]] std::size_t outputPerCell() const override;

  /// Where the points of the cell `cell` are in it. (The query asks the model for them elsewhere if
  /// the cell is an extruded one, see CellToVertexArray::modelCoordinates.)
  [[nodiscard]] std::vector<Eigen::Vector3d> placesIn(std::size_t cell) const;

  private:
  /// the points of a cell, in reference coordinates
  [[nodiscard]] std::vector<std::array<double, Cell::Dim>> referencePoints() const;

  CellToVertexArray cellToVertex_;
  std::vector<std::array<double, Cell::Dim>> nodes_;
  bool pointwise_{true};
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SETUP_PLASTICITYPOINTGENERATOR_H_
