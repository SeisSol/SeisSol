// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Relaxation.h"

#include "Core/Numerical/LeastSquares.h"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <utility>
#include <vector>

namespace seissol::physics {

namespace {

/// The real and the imaginary part of M / M_U at the angular frequency `omega`.
std::pair<double, double> relaxed(const Relaxation& relaxation, double omega) {
  double real = 1;
  double imaginary = 0;
  for (std::size_t i = 0; i < relaxation.frequencies.size(); ++i) {
    const double ratio = omega / relaxation.frequencies[i];
    const double square1 = 1 + ratio * ratio;
    real = real - relaxation.coefficients[i] / square1;
    imaginary = imaginary + relaxation.coefficients[i] * (ratio / square1);
  }
  return {real, imaginary};
}

} // namespace

double QualityFactor::at(double omega) const {
  const double ratio = omega / (2 * std::numbers::pi * transition);
  return ratio > 1 ? quality * std::pow(ratio, exponent) : quality;
}

std::vector<double> FrequencyBand::frequencies(std::size_t count) const {
  const double middle = 2 * std::numbers::pi * central;
  if (count == 1) {
    return {middle};
  }
  std::vector<double> result(count);
  const double logLowest = std::log(middle / std::sqrt(ratio));
  const double logRatio = std::log(ratio);
  for (std::size_t i = 0; i < count; ++i) {
    result[i] =
        std::exp(logLowest + (static_cast<double>(i) / static_cast<double>(count - 1)) * logRatio);
  }
  return result;
}

Relaxation Relaxation::fit(std::size_t mechanisms,
                           const QualityFactor& quality,
                           const FrequencyBand& band) {
  // the relaxation frequencies are every other one of those of the fit
  const auto fitted = band.frequencies(2 * mechanisms - 1);
  Relaxation result{.frequencies = std::vector<double>(mechanisms),
                    .coefficients = std::vector<double>(mechanisms)};
  for (std::size_t j = 0; j < mechanisms; ++j) {
    result.frequencies[j] = fitted[2 * j];
  }
  if (std::isinf(quality.quality)) {
    return result;
  }

  // conversions are to silence NVHPC
  const auto rows = static_cast<std::int64_t>(fitted.size());
  const auto columns = static_cast<std::int64_t>(mechanisms);
  Eigen::MatrixXd matrix(rows, columns);
  Eigen::VectorXd inverse(rows);
  const double first = quality.at(fitted.front());
  for (std::size_t i = 0; i < fitted.size(); ++i) {
    const double target = quality.at(fitted[i]);
    // the weight makes the error a relative one; it is 1 for a constant quality factor
    const double weight = target / first;
    inverse(static_cast<std::int64_t>(i)) = 1 / target * weight;
    for (std::size_t j = 0; j < mechanisms; ++j) {
      const double wjsq = result.frequencies[j] * result.frequencies[j];
      const double wisq = fitted[i] * fitted[i];
      const double norm = wjsq + wisq;
      const double product = result.frequencies[j] * fitted[i];
      matrix(static_cast<std::int64_t>(i), static_cast<std::int64_t>(j)) =
          (product + wjsq / target) / norm * weight;
    }
  }
  Eigen::Map<Eigen::VectorXd>(result.coefficients.data(), columns) =
      numerical::solveNonNegative(matrix, inverse);
  return result;
}

double Relaxation::quality(double omega) const {
  const auto [real, imaginary] = relaxed(*this, omega);
  return real / imaginary;
}

double Relaxation::deviation(const QualityFactor& target, const std::vector<double>& omegas) const {
  double largest = 0;
  if (!std::isinf(target.quality)) {
    for (const auto omega : omegas) {
      largest = std::max(largest, std::abs(quality(omega) / target.at(omega) - 1));
    }
  }
  return largest;
}

double Relaxation::unrelaxedModulus(double modulus, double omega) const {
  const auto [real, imaginary] = relaxed(*this, omega);
  const double magnitude = std::sqrt(real * real + imaginary * imaginary);
  return modulus * (magnitude + real) / (2 * magnitude * magnitude);
}

} // namespace seissol::physics
