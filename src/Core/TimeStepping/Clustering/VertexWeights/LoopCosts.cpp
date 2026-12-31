// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "LoopCosts.h"

#include <algorithm>

namespace seissol::initializer {

void LoopCostFit::add(double elements, double time) {
  if (!(time > 0)) {
    return;
  }
  const double x = 1 / time;
  const double y = elements / time;
  sums_[0] += x;
  sums_[1] += y;
  sums_[2] += x * x;
  sums_[3] += x * y;
  sums_[4] += y * y;
}

LoopCost LoopCostFit::cost(double fixed) const {
  // the smallest sum of (fixed * x + perElement * y - 1)^2
  const auto& [x, y, xx, xy, yy] = sums_;
  if (!(yy > 0)) {
    return {};
  }

  // one minus the square of the cosine between x and y: about 0.01 for sizes of 1 and 1.2
  constexpr double LeastSpread{0.01};
  const double determinant = xx * yy - xy * xy;
  if (!(determinant > LeastSpread * xx * yy)) {
    const double part = std::min(fixed, x / xx);
    return {.fixed = part, .perElement = std::max((y - part * xy) / yy, 0.0)};
  }

  const LoopCost both{.fixed = (yy * x - xy * y) / determinant,
                      .perElement = (xx * y - xy * x) / determinant};
  // without a fixed part: mostly by the loops with the most elements per time
  const double most = y / yy;
  if (both.fixed < 0) {
    return {.fixed = 0, .perElement = most};
  }
  constexpr double LeastShare{0.1};
  const double least = LeastShare * most;
  if (both.perElement < least) {
    return {.fixed = (x - least * xy) / xx, .perElement = least};
  }
  return both;
}

void LoopTime::add(double loops, double time, double elements, const LoopCost& cost) {
  total_ += loops * time;
  fixed_ += loops * cost.fixed;
  expected_ += loops * cost.perElement * elements;
}

double LoopTime::ofElements() const {
  if (!(fixed_ > 0)) {
    return total_;
  }
  const double ratio = expected_ / fixed_;
  const double trust = ratio * ratio / (1 + ratio * ratio);
  const double own = std::max(total_ - fixed_, 0.0);
  return std::min(trust * own + (1 - trust) * expected_, total_);
}

} // namespace seissol::initializer
