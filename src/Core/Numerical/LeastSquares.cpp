// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LeastSquares.h"

#include <Eigen/Dense>
#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::numerical {

Eigen::VectorXd solveNonNegative(const Eigen::MatrixXd& matrix, const Eigen::VectorXd& right) {
  Eigen::VectorXd solution = matrix.completeOrthogonalDecomposition().solve(right);
  if (solution.minCoeff() >= 0) {
    return solution;
  }

  const auto count = matrix.cols();
  solution.setZero();
  // which entries are held at zero
  std::vector<bool> isHeld(static_cast<std::size_t>(count), true);
  const auto held = [&](Eigen::Index j) { return isHeld[static_cast<std::size_t>(j)]; };
  // below which a slope is nothing but rounding
  const double noise =
      static_cast<double>(10 * matrix.rows()) * std::numeric_limits<double>::epsilon();

  // Each round lets one entry go that is held at zero. Rounding might make it hold and let go the
  // same ones forever, hence the limit.
  for (Eigen::Index round = 0; round < 3 * count; ++round) {
    // the entry that reduces the error the most by growing
    const Eigen::VectorXd error = right - matrix * solution;
    Eigen::Index steepest = -1;
    double largest = noise * right.norm();
    for (Eigen::Index j = 0; j < count; ++j) {
      const double slope = matrix.col(j).dot(error) / matrix.col(j).norm();
      if (held(j) && slope > largest) {
        steepest = j;
        largest = slope;
      }
    }
    if (steepest < 0) {
      break;
    }
    isHeld[static_cast<std::size_t>(steepest)] = false;

    // Go to the best solution with the entries that are held now, but only as far as to the first
    // other entry that gets to zero, which is held from there on.
    Eigen::Index first = 0;
    while (first >= 0) {
      // the solution of the least norm has zeros for columns of zeros
      Eigen::MatrixXd reduced = matrix;
      for (Eigen::Index j = 0; j < count; ++j) {
        if (held(j)) {
          reduced.col(j).setZero();
        }
      }
      const Eigen::VectorXd best = reduced.completeOrthogonalDecomposition().solve(right);
      first = -1;
      double step = 1;
      for (Eigen::Index j = 0; j < count; ++j) {
        if (!held(j) && best(j) <= 0) {
          const double stepToZero = best(j) < 0 ? solution(j) / (solution(j) - best(j)) : 1;
          if (first < 0 || stepToZero < step) {
            first = j;
            step = stepToZero;
          }
        }
      }
      solution = (solution + step * (best - solution)).cwiseMax(0.0);
      if (first >= 0) {
        solution(first) = 0;
        isHeld[static_cast<std::size_t>(first)] = true;
      }
    }
  }
  return solution;
}

} // namespace seissol::numerical
