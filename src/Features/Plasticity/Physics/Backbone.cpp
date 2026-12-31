// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Backbone.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <vector>

namespace seissol::model::plasticity {

namespace {

/// Where the increasing function `function` is zero between `low` and `high`.
template <typename FunctionT>
double rootOf(const FunctionT& function, double low, double high) {
  // until the interval cannot be split any further
  while (true) {
    const double middle = low + (high - low) / 2;
    if (middle <= low || middle >= high) {
      return high;
    }
    (function(middle) < 0 ? low : high) = middle;
  }
}

/**
 * The integral of sqrt(-F'' / F) from zero to the strain `strain`, where F is the curve with the
 * exponent a = `exponent`. A straight line between two points of the curve lies below it by at most
 * the share h^2 / 8 of the stress, where h is what the integral grows by between them.
 *
 * With u = strain^(a/2), it is the integral of 2 / sqrt(a) sqrt((1 + a) + (1 - a) u^2) / (1 + u^2)
 * over u.
 */
double bendingUpTo(double strain, double exponent) {
  const double u = std::pow(strain, exponent / 2);
  const double rest = 1 - exponent;
  const double root = std::sqrt(1 + exponent + rest * u * u);
  const double twice = std::sqrt(2 * exponent);
  return 2 / std::sqrt(exponent) *
         (std::sqrt(rest) * std::asinh(u * std::sqrt(rest / (1 + exponent))) +
          twice * std::atan(u * twice / root));
}

} // namespace

double Backbone::curve(double strain, double exponent) {
  return strain / (1 + std::pow(strain, exponent));
}

Backbone Backbone::sample(std::size_t count, double exponent) {
  assert(count >= 2 && exponent > 0 && exponent <= 1);

  // The strains x_1 < ... < x_N at which the elements yield, for the deviation d: up to x_1, the
  // elements follow the tangent of the curve, which is off from it by x^a, so that x_1^a = d. There
  // and at the others, their stress lies above the curve by d, and so by as much below it between
  // them if the bending h between two of them is such that h^2 / 8 = 2 d.
  const auto first = [&](double deviation) { return std::pow(deviation, 1 / exponent); };
  const auto step = [](double deviation) { return 4 * std::sqrt(deviation); };
  const double whole = bendingUpTo(LargestStrain, exponent);
  const auto intervals = static_cast<double>(count - 1);
  const double deviation = rootOf(
      [&](double d) { return bendingUpTo(first(d), exponent) + intervals * step(d) - whole; },
      0,
      1);

  std::vector<double> strains(count);
  strains.front() = first(deviation);
  strains.back() = LargestStrain;
  const double start = bendingUpTo(strains.front(), exponent);
  for (std::size_t i = 1; i + 1 < count; ++i) {
    const double bending = start + static_cast<double>(i) * step(deviation);
    // (by the logarithm, as the strains span orders of magnitude)
    strains[i] = std::exp(rootOf(
        [&](double logarithm) { return bendingUpTo(std::exp(logarithm), exponent) - bending; },
        std::log(strains.front()),
        std::log(LargestStrain)));
  }

  // the stiffness of the elements that have not yielded yet, in front of each of the strains
  std::vector<double> stiffness(count + 1);
  stiffness[0] = 1;
  const auto stress = [&](std::size_t i) { return (1 + deviation) * curve(strains[i], exponent); };
  for (std::size_t i = 1; i < count; ++i) {
    stiffness[i] = (stress(i) - stress(i - 1)) / (strains[i] - strains[i - 1]);
  }

  Backbone backbone{.shares = {}, .strengths = {}, .deviation = deviation};
  for (std::size_t i = 0; i < count; ++i) {
    backbone.shares.push_back(stiffness[i] - stiffness[i + 1]);
    backbone.strengths.push_back(backbone.shares[i] * strains[i]);
  }
  return backbone;
}

double Backbone::stressAt(double strain) const {
  double stress = 0;
  for (std::size_t i = 0; i < shares.size(); ++i) {
    stress += std::min(shares[i] * strain, strengths[i]);
  }
  return stress;
}

std::vector<double> Backbone::stressesUnder(double stress) const {
  // the elements that have yielded bear their strengths, and the others the rest by their shares
  std::vector<double> stresses = strengths;
  double rest = stress;
  double stiffness = 1;
  for (std::size_t i = 0; i < shares.size(); ++i) {
    if (rest * shares[i] <= strengths[i] * stiffness) {
      for (std::size_t j = i; j < shares.size(); ++j) {
        stresses[j] = shares[j] * (rest / stiffness);
      }
      break;
    }
    rest -= strengths[i];
    stiffness -= shares[i];
  }
  return stresses;
}

} // namespace seissol::model::plasticity
