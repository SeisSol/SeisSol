// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Lukas Krenz
// SPDX-FileContributor: Carsten Uphoff

#include "Statistics.h"

#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>
#include <vector>

seissol::statistics::Summary::Summary(double value)
    : mean(value), min(value), median(value), max(value) {}

seissol::statistics::Summary::Summary(const std::vector<double>& values) {
  std::vector<double> sortedValues(values);
  std::ranges::sort(sortedValues);

  const auto n = sortedValues.size();

  if (n % 2 == 1) {
    median = sortedValues[n / 2];
  } else {
    // Median not uniq. defined, take mean of two candidates.
    median = 0.5 * (sortedValues[n / 2 - 1] + sortedValues[n / 2]);
  }
  min = sortedValues[0];
  max = sortedValues[n - 1];

  sum = 0.0;
  for (const auto num : sortedValues) {
    sum += num;
  }
  mean = sum / n;

  auto variance = 0.0;
  for (const auto num : sortedValues) {
    const auto diff = mean - num;
    variance += diff * diff;
  }

  variance /= n;

  std = std::sqrt(variance);
}

auto seissol::statistics::parallelSummary(double value) -> Summary {
  const auto collect = seissol::Mpi::mpi.collect(value);
  const int rank = seissol::Mpi::mpi.rank();
  if (rank == 0) {
    return Summary(collect);
  }
  return Summary();
}

auto seissol::statistics::regression(const RegressionSums& sums) -> std::optional<Regression> {
  const auto n = sums.n;
  if (n <= 2) {
    return {};
  }

  // the sums of the squared deviations from the means
  const auto xx = sums.x2 - sums.x * sums.x / n;
  const auto xy = sums.xy - sums.x * sums.y / n;
  const auto yy = sums.y2 - sums.y * sums.y / n;

  // the same x in all samples leaves the rounding of n additions here
  if (xx <= 2 * n * std::numeric_limits<double>::epsilon() * sums.x2) {
    return {};
  }

  // https://en.wikipedia.org/wiki/Simple_linear_regression
  Regression result;
  result.slope = xy / xx;
  result.constant = (sums.y - result.slope * sums.x) / n;
  const auto residual = std::max(yy - result.slope * xy, 0.0);
  result.slopeError = std::sqrt(residual / (n - 2) / xx);
  result.constantError = result.slopeError * std::sqrt(sums.x2 / n);
  return result;
}
