// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Resolution.h"

#include "Core/Geometry/CellToVertexArray.h"
#include "Core/Parallel/MPI.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <limits>
#include <mpi.h>
#include <numeric>
#include <vector>

namespace seissol::initializer {

double largestWaveNumber(std::size_t order) {
  // in cells of the length h with the degree p, a wave of the wave number k decays along x as
  // exp(-k x (p! / (2p + 1)!)^2 (k h)^(2p + 1) / 2)
  const auto degree = static_cast<double>(order) - 1;
  constexpr double Loss = 0.05;
  constexpr double Wavelengths = 50;
  constexpr double EdgeToLength = 1.37;
  const double factorials = std::lgamma(2 * degree + 2) - std::lgamma(degree + 1);
  return EdgeToLength *
         std::exp((std::log(Loss / (Wavelengths * M_PI)) + 2 * factorials) / (2 * degree + 1));
}

double resolvedFrequency(std::size_t order, double speed, double edge) {
  return speed * largestWaveNumber(order) / (2 * M_PI * edge);
}

double longestEdge(const CellToVertexArray& cells, std::size_t cell) {
  const auto vertices = cells.elementCoordinates(cell);
  double longest = 0;
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      longest = std::max(longest, (vertices[i] - vertices[j]).norm());
    }
  }
  return longest;
}

std::array<double, ResolvedShares.size()> resolvedByVolume(const std::vector<double>& frequencies,
                                                           const std::vector<double>& volumes) {
  assert(frequencies.size() == volumes.size());
  const auto& mpi = Mpi::mpi;
  double lowest = std::numeric_limits<double>::infinity();
  double highest = 0;
  for (const double frequency : frequencies) {
    lowest = std::min(lowest, frequency);
    highest = std::max(highest, frequency);
  }
  lowest = mpi.allreduce(lowest, MPI_MIN);
  highest = mpi.allreduce(highest, MPI_MAX);

  std::array<double, ResolvedShares.size()> result{};
  if (!(lowest > 0 && highest < std::numeric_limits<double>::infinity() && lowest <= highest)) {
    return result;
  }

  // the volume by the frequency, in steps of 1 %
  const double step = std::log(1.01);
  std::vector<double> histogram(static_cast<std::size_t>(std::log(highest / lowest) / step) + 1, 0);
  for (std::size_t cell = 0; cell < frequencies.size(); ++cell) {
    const auto bin = static_cast<std::size_t>(std::log(frequencies[cell] / lowest) / step);
    histogram[std::min(bin, histogram.size() - 1)] += volumes[cell];
  }
  mpi.allreduceContainer(histogram, MPI_SUM);

  const double volume = std::accumulate(histogram.begin(), histogram.end(), 0.0);
  for (std::size_t i = 0; i < ResolvedShares.size(); ++i) {
    // (up to rounding of the sums)
    const double left = (1 - ResolvedShares[i]) * volume * (1 + 1e-9);
    double below = 0;
    std::size_t bin = 0;
    while (bin + 1 < histogram.size() && below + histogram[bin] <= left) {
      below += histogram[bin];
      ++bin;
    }
    result[i] = lowest * std::exp(static_cast<double>(bin) * step);
  }
  return result;
}

} // namespace seissol::initializer
