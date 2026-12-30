// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_LEASTSQUARES_H_
#define SEISSOL_SRC_CORE_NUMERICAL_LEASTSQUARES_H_

#include <Eigen/Dense>

namespace seissol::numerical {

/// The least-squares solution x of `matrix` * x = `right` among those without a negative entry, by
/// the active set method of Lawson and Hanson (1974). `matrix` has full column rank; it is meant
/// to be small. Where the solution of the least squares alone has no negative entry, it is that
/// one.
Eigen::VectorXd solveNonNegative(const Eigen::MatrixXd& matrix, const Eigen::VectorXd& right);

} // namespace seissol::numerical

#endif // SEISSOL_SRC_CORE_NUMERICAL_LEASTSQUARES_H_
