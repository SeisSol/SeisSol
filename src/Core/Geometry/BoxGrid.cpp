// SPDX-FileCopyrightText: 2027 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BoxGrid.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numeric>
#include <optional>
#include <utils/logger.h>
#include <vector>

namespace seissol::geometry {

namespace {

/// How far apart two coordinates of a box may be to count as the same one, relative to its extent:
/// they may have been rounded.
constexpr double Tolerance = 1e-6;

/// How many cubes of about the size `size` fill the length `length`, one at least.
std::size_t evenCount(double length, double size) {
  return static_cast<std::size_t>(std::max(1.0, std::round(length / size)));
}

/// The sizes of the cubes that fill the length `length` from a mark to the end of a box, the one at
/// the mark first (see gridPlanes()).
std::vector<double> outwardSizes(double length, double size, double growth) {
  // the sizes of `count` cubes that grow by `factor`
  const auto grown = [&](std::size_t count, double factor) {
    std::vector<double> sizes(count, size);
    for (std::size_t i = 1; i < count; ++i) {
      sizes[i] = sizes[i - 1] * factor;
    }
    return sizes;
  };
  const auto lengthOf = [&](std::size_t count, double factor) {
    const auto sizes = grown(count, factor);
    return std::accumulate(sizes.begin(), sizes.end(), 0.0);
  };

  // as few cubes as the growth allows
  std::size_t count = 1;
  for (double last = size, sum = size; sum < length; ++count) {
    last *= growth;
    sum += last;
  }
  if (static_cast<double>(count) * size >= length) {
    const auto even = evenCount(length, size);
    return std::vector<double>(even, length / static_cast<double>(even));
  }

  // between 1 and the growth, there is a factor for these cubes to fill the length
  double lower = 1;
  double upper = growth;
  while (true) {
    const double middle = lower + (upper - lower) / 2;
    if (middle <= lower || middle >= upper) {
      return grown(count, upper);
    }
    (lengthOf(count, middle) < length ? lower : upper) = middle;
  }
}

} // namespace

std::vector<double> gridPlanes(const BoxAxis& axis) {
  const auto& marks = axis.marks;
  if (!(axis.lower < axis.upper) || !(axis.size > 0) || !(axis.growth >= 1)) {
    logError() << "The cubes of a box need an extent, a size above 0, and a growth of 1 at least;"
               << "got" << axis.upper - axis.lower << "," << axis.size << "and" << axis.growth
               << ".";
  }
  if (marks.empty()) {
    BoxAxis whole = axis;
    whole.marks = {axis.lower, axis.upper};
    return gridPlanes(whole);
  }
  if (std::ranges::adjacent_find(marks, std::ranges::greater_equal{}) != marks.end()) {
    logError() << "The marks along the axis of a box have to ascend, and they do not.";
  }
  // what is left of the box below the first mark and above the last one
  const auto restOf = [&](double length) {
    return std::abs(length) <= Tolerance * (axis.upper - axis.lower) ? 0 : length;
  };
  const double below = restOf(marks.front() - axis.lower);
  const double above = restOf(axis.upper - marks.back());
  for (const auto& rest : {below, above}) {
    if (rest < 0 || (rest > 0 && rest < axis.size / 2)) {
      logError() << "The box from" << axis.lower << "to" << axis.upper << "has to hold what lies"
                 << "from" << marks.front() << "to" << marks.back() << "in it, and to end there or"
                 << "at least half a cube (" << axis.size / 2 << ") farther outside.";
    }
  }

  std::vector<double> planes;
  if (below > 0) {
    // from the mark to the lower end of the box, whose coordinate shall be exact
    planes.push_back(marks.front());
    for (const auto& size : outwardSizes(below, axis.size, axis.growth)) {
      planes.push_back(planes.back() - size);
    }
    planes.back() = axis.lower;
    std::ranges::reverse(planes);
  } else {
    planes.push_back(marks.front());
  }
  for (std::size_t i = 1; i < marks.size(); ++i) {
    const double length = marks[i] - marks[i - 1];
    const auto count = evenCount(length, axis.size);
    for (std::size_t k = 1; k < count; ++k) {
      planes.push_back(marks[i - 1] + length * static_cast<double>(k) / static_cast<double>(count));
    }
    planes.push_back(marks[i]);
  }
  if (above > 0) {
    for (const auto& size : outwardSizes(above, axis.size, axis.growth)) {
      planes.push_back(planes.back() + size);
    }
    planes.back() = axis.upper;
  }
  return planes;
}

std::optional<std::size_t> planeAt(const std::vector<double>& planes, double coordinate) {
  const auto nearest = std::ranges::min_element(
      planes, {}, [&](double plane) { return std::abs(plane - coordinate); });
  if (nearest == planes.end() ||
      std::abs(*nearest - coordinate) > Tolerance * (planes.back() - planes.front())) {
    return {};
  }
  return static_cast<std::size_t>(nearest - planes.begin());
}

} // namespace seissol::geometry
