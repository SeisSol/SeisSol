// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Damping.h"

#include "Features/Equilibrium/EquilibriumParameters.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <optional>

namespace seissol::equilibrium {

namespace {

using std::numbers::pi;

/**
 * The speed of the slowest wave along a block that stands on rollers, with the wave number
 * `waveNumber`. Rollers are a plane of symmetry, so that it is the slowest symmetric wave of a
 * plate twice as thick (the mode S0 of Rayleigh and Lamb): long waves stretch the plate as a whole,
 * short ones run along its surface. The transition is a fit to the exact dispersion, within about
 * 1 % of it for the Poisson's ratio 0.25, and within 5 % for those from 0.18 to 0.33.
 */
double plateWaveSpeed(const Block& block, double waveNumber) {
  const double shear = std::sqrt(block.mu / block.density);
  const double poisson = block.lambda / (2 * (block.lambda + block.mu));
  const double longWaves = shear * std::sqrt(2 / (1 - poisson));
  const double shortWaves = shear * (0.862 + 1.14 * poisson) / (1 + poisson);
  const double thickness = waveNumber * block.extents[2] / 1.9;
  return shortWaves + (longWaves - shortWaves) / (1 + std::pow(thickness, 4));
}

} // namespace

double slowestFrequency(const Block& block, initializer::parameters::EquilibriumSides sides) {
  const auto [width, length, depth] = block.extents;
  const double longest = std::max(width, length);
  const double pressure = std::sqrt((block.lambda + 2 * block.mu) / block.density);
  // up and down between the bottom and the free surface: a quarter of a wave
  const double vertical = pi * pressure / (2 * depth);
  if (block.mu <= 0) {
    // (along a fluid with a free surface, nothing is slower)
    return vertical;
  }
  const double shear = std::sqrt(block.mu / block.density);
  if (sides == initializer::parameters::EquilibriumSides::Fixed) {
    // sideways, as a quarter of a wave over the depth, and half of one between the sides
    return std::min(vertical, pi * shear * std::hypot(1 / (2 * depth), 1 / longest));
  }
  // half of a wave between the sides: along the longer extent, or around the vertical axis
  const double stretching = pi / longest * plateWaveSpeed(block, pi / longest);
  const double shearing = pi * shear * std::hypot(1 / width, 1 / length);
  return std::min({vertical, stretching, shearing});
}

double criticalDamping(double frequency) { return 2 * frequency; }

std::optional<double> frequencyOfCreep(double factor, double interval, double damping) {
  // of the two rates in x ~ exp(-rate t) that solve x'' + damping x' + frequency^2 x = 0, the
  // slower one lasts
  const double rate = -std::log(factor) / interval;
  const bool creeps = rate > 0 && rate < damping / 2;
  return creeps ? std::optional(std::sqrt(rate * (damping - rate))) : std::nullopt;
}

} // namespace seissol::equilibrium
