// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYFIELDS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYFIELDS_H_

#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshDefinition.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>

namespace seissol::dr {

/// The size of the fields of a cell (see LTSWeakSymmetry) with the map `jacobian`, F: they are
/// F S' F^T over it, S' being those of the reference cell, so that their amplitudes are stresses.
double scaleOfFields(const Eigen::Matrix3d& jacobian);

/// The vectors of a face of a fault as columns: its normal and its tangents.
Eigen::Matrix3d frameOfFault(const Fault& face);

/// The two sides of a face of a fault; its normal points from the plus side to the minus side.
enum class FaultSide { Plus, Minus };

/**
 * How the tractions of the fields of a cell at a face (see LTSWeakSymmetry) follow from those of
 * the reference cell there, which codegen/kernels/weak_symmetry.py gives for the outward normal as
 * long as twice the area of the face: (tau n)_r = sum_c matrix(r, c) (tau' n')_c. The components r
 * are those along the normal of `face`, a face of a fault, and along its two tangents; the cell is
 * on the side `side` of it, and `jacobian` is that of its map.
 */
Eigen::Matrix3d
    tractionOfFields(const Eigen::Matrix3d& jacobian, const Fault& face, FaultSide side);

/// Which tractions of the fields: all of them, or what the degrees of freedom of the cell lack of
/// them, which hold a part of the fields.
enum class FieldPart { Whole, BesideDofs };

/// The tractions of the fields at the point `point` of the face `side` of a cell of the
/// configuration `Cfg`, in the coordinates of its reference face: those of the field f with the
/// amplitude one in the column f, with their components by tractionOfFields(), `matrix`. No columns
/// for a configuration without the fields.
template <typename Cfg>
Eigen::Matrix3Xd tractionsOfFieldsAt(const Eigen::Vector2d& point,
                                     std::size_t side,
                                     const Eigen::Matrix3d& matrix,
                                     FieldPart part);

namespace weaksymmetry {

/// The table `Table` of the side `Side` of the reference cell, functions x components x fields: the
/// coefficients of all functions in one component after the other as rows, the fields as columns.
template <typename Table, unsigned Side>
Eigen::MatrixXd tableOfSide() {
  const auto view = Table::template view<Side>::create(Table::Values[Side]);
  // (the table stores only the entries within the bounds of those that are not zero)
  const Eigen::Index functions = view.shape(0);
  Eigen::MatrixXd coefficients = Eigen::MatrixXd::Zero(functions * view.shape(1), view.shape(2));
  view.forall([&](const auto* entry, const double& value) {
    coefficients(entry[0] + functions * entry[1], entry[2]) = value;
  });
  return coefficients;
}

/// tableOfSide() for all sides.
template <typename Table>
std::array<Eigen::MatrixXd, Cell::NumFaces> tableOfSides() {
  return {tableOfSide<Table, 0>(),
          tableOfSide<Table, 1>(),
          tableOfSide<Table, 2>(),
          tableOfSide<Table, 3>()};
}

} // namespace weaksymmetry

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_WEAKSYMMETRYFIELDS_H_
