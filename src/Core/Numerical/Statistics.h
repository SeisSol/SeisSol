// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_STATISTICS_H_
#define SEISSOL_SRC_CORE_NUMERICAL_STATISTICS_H_

#include <optional>
#include <vector>

namespace seissol::statistics {
/// The statistics of some samples, e.g. of the values of a quantity on the ranks (see
/// parallelSummary()). `std` is their standard deviation, with a division by their number.
struct Summary {
  explicit Summary(double value = 0.0);
  /// The statistics of `values`, which must not be empty.
  explicit Summary(const std::vector<double>& values);

  double mean{};
  double std{};
  double min{};
  double median{};
  double max{};
  double sum{};
};

/// The statistics of the values of all ranks, on rank 0; all zero on the other ranks. Collective.
auto parallelSummary(double value) -> Summary;

//! @brief The sums over samples (x, y) that a regression of y over x needs.
struct RegressionSums {
  double x{};
  double x2{};
  double xy{};
  double y{};
  double y2{};
  double n{};
};

//! @brief y = constant + slope * x by least squares, and the standard errors of the two.
struct Regression {
  double constant{};
  double slope{};
  double constantError{};
  double slopeError{};
};

/**
 * @brief The regression over the samples behind `sums`; none where they do not determine it: with
 * up to two samples (which leave no error to tell), or with the same x in all of them.
 */
auto regression(const RegressionSums& sums) -> std::optional<Regression>;
} // namespace seissol::statistics

#endif // SEISSOL_SRC_CORE_NUMERICAL_STATISTICS_H_
