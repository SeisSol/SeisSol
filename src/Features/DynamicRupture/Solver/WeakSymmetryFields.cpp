// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WeakSymmetryFields.h"

#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Numerical/BasisFunction.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "GeneratedCode/init.h"

#include <Eigen/Core>
#include <Eigen/Geometry> // IWYU pragma: keep
#include <Eigen/LU>       // IWYU pragma: keep
#include <cassert>
#include <cmath>
#include <cstddef>

namespace seissol::dr {

double scaleOfFields(const Eigen::Matrix3d& jacobian) {
  return std::pow(std::abs(jacobian.determinant()), 2.0 / 3.0);
}

Eigen::Matrix3d frameOfFault(const Fault& face) {
  Eigen::Matrix3d frame;
  for (Eigen::Index i = 0; i < 3; ++i) {
    frame(i, 0) = face.normal[i];
    frame(i, 1) = face.tangent1[i];
    frame(i, 2) = face.tangent2[i];
  }
  return frame;
}

Eigen::Matrix3d
    tractionOfFields(const Eigen::Matrix3d& jacobian, const Fault& face, FaultSide side) {
  // the area from this cell, and not from the one that happens to be on this rank: where two ranks
  // compute a face, both take the same tractions, to the last digit
  const auto& nodes =
      MeshTools::FACE2NODES[side == FaultSide::Plus ? face.side : face.neighborSide];
  const auto corner = [&](int node) -> Eigen::Vector3d {
    return node == 0 ? Eigen::Vector3d(Eigen::Vector3d::Zero())
                     : Eigen::Vector3d(jacobian.col(node - 1));
  };
  const double doubledArea =
      (corner(nodes[1]) - corner(nodes[0])).cross(corner(nodes[2]) - corner(nodes[0])).norm();
  // (tau n) dA = |det F| / s F (tau' n') dA', whichever sign the determinant has
  const double factor = std::abs(jacobian.determinant()) / (doubledArea * scaleOfFields(jacobian));
  return (side == FaultSide::Plus ? factor : -factor) * frameOfFault(face).transpose() * jacobian;
}

template <typename Cfg>
Eigen::Matrix3Xd tractionsOfFieldsAt(const Eigen::Vector2d& point,
                                     std::size_t side,
                                     const Eigen::Matrix3d& matrix,
                                     FieldPart part) {
  if constexpr (LTSWeakSymmetry::Available<Cfg>) {
    static const auto Whole =
        weaksymmetry::tableOfSides<weakSymmetryFields::init::tractionF64<Cfg>>();
    static const auto BesideDofs =
        weaksymmetry::tableOfSides<weakSymmetryFields::init::tractionAboveF64<Cfg>>();
    const auto& table = (part == FieldPart::Whole ? Whole : BesideDofs).at(side);
    const Eigen::Index functions = table.rows() / Cell::Dim;
    Eigen::RowVectorXd values(functions);
    basis_function::tri_dubiner::evaluatePolynomials(
        values.data(), point(0), point(1), Cfg::ConvergenceOrder - 1);
    assert(functions == Cfg::ConvergenceOrder * (Cfg::ConvergenceOrder + 1) / 2);
    Eigen::Matrix3Xd atPoint(Cell::Dim, table.cols());
    for (Eigen::Index component = 0; component < atPoint.rows(); ++component) {
      atPoint.row(component) = values * table.middleRows(component * functions, functions);
    }
    return matrix * atPoint;
  } else {
    return Eigen::Matrix3Xd(Cell::Dim, 0);
  }
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template Eigen::Matrix3Xd tractionsOfFieldsAt<Cfg>(                                              \
      const Eigen::Vector2d&, std::size_t, const Eigen::Matrix3d&, FieldPart);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr
