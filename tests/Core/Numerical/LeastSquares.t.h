// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "doctest.h"

#include "Core/Numerical/LeastSquares.h"

#include <Eigen/Dense>
#include <cmath>
#include <random>

namespace seissol::unit_test {

TEST_CASE("Least squares without a negative entry are the closest ones" *
          doctest::test_suite("numerical")) {
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(20);
  std::uniform_real_distribution<double> entry(-1.0, 1.0);

  int unconstrainedOnes = 0;
  int entriesAtZero = 0;
  for (int trial = 0; trial < 400; ++trial) {
    const Eigen::Index columns = 1 + trial % 8;
    const Eigen::Index rows = columns + trial % 5;
    CAPTURE(rows);
    CAPTURE(columns);
    // the columns of every other problem are alike, as those of a fit are
    const double alike = trial % 2 == 0 ? 0.0 : 2.0;
    const Eigen::MatrixXd matrix =
        Eigen::MatrixXd::NullaryExpr(rows, columns, [&] { return alike + entry(generator); });
    const Eigen::VectorXd right =
        Eigen::VectorXd::NullaryExpr(rows, [&] { return alike + entry(generator); });

    const Eigen::VectorXd solution = numerical::solveNonNegative(matrix, right);
    REQUIRE(solution.size() == columns);

    // The error is convex, so it is the least one if no entry can reduce it, be it by growing or,
    // unless it is zero, by falling.
    const Eigen::VectorXd slopes = matrix.transpose() * (right - matrix * solution);
    const double tolerance = 1e-11 * matrix.norm() * right.norm();
    for (Eigen::Index j = 0; j < columns; ++j) {
      CAPTURE(j);
      CHECK(solution(j) >= 0);
      CHECK(slopes(j) <= tolerance);
      if (solution(j) > 0) {
        CHECK(slopes(j) >= -tolerance);
      } else {
        ++entriesAtZero;
      }
    }

    const Eigen::VectorXd unconstrained = matrix.completeOrthogonalDecomposition().solve(right);
    if (unconstrained.minCoeff() >= 0) {
      ++unconstrainedOnes;
      CHECK(solution == unconstrained);
    }
  }
  // both kinds have been there
  CHECK(unconstrainedOnes > 20);
  CHECK(entriesAtZero > 100);
}

TEST_CASE("Least squares without a negative entry vanish if every entry adds to the error" *
          doctest::test_suite("numerical")) {
  const Eigen::MatrixXd matrix = Eigen::MatrixXd::Identity(4, 3);
  const Eigen::VectorXd right = Eigen::VectorXd::Constant(4, -1.0);
  CHECK(numerical::solveNonNegative(matrix, right) == Eigen::VectorXd::Zero(3));
}

} // namespace seissol::unit_test
