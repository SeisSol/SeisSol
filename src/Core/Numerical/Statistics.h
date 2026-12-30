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

/**
 * @brief How a positive quantity, such as a length, is distributed over a weight, such as an area.
 *
 * The weight adds up in bins of the logarithm of the quantity, 64 of them per factor of two, so
 * that the quantiles over the samples of all ranks take a single sum of a fixed size. A quantile is
 * the (geometric) mean of the samples in its bin: at most 1.1 % off, and exact where they are all
 * the same. Values beyond 2^32 and below 2^-32 count as these.
 */
class Distribution {
  public:
  Distribution();

  //! @brief Adds a sample of the value @p value , which counts with @p weight .
  void add(double value, double weight);

  //! @brief Adds the samples of all other ranks, on every rank. Collective.
  void sumOverRanks();

  //! @brief The weight of all samples.
  [[nodiscard]] double weight() const;

  /**
   * @brief The value that a share @p share of the weight does not exceed: 0.5 gives the median.
   * Zero without samples.
   */
  [[nodiscard]] double quantile(double share) const;

  private:
  //! per bin, its weight, and then the sum of the logarithms of its samples times their weights
  std::vector<double> sums_;
};
} // namespace seissol::statistics

#endif // SEISSOL_SRC_CORE_NUMERICAL_STATISTICS_H_
