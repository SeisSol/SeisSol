// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "TriangleTree.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <utility>
#include <vector>

namespace seissol::geometry {

double distanceFrom(const Triangle& triangle, const Eigen::Vector3d& point) {
  const Eigen::Vector3d normal = (triangle[1] - triangle[0]).cross(triangle[2] - triangle[0]);
  double distance = std::numeric_limits<double>::infinity();
  // whether the closest point of the plane of the triangle lies in it
  bool above = true;
  for (std::size_t i = 0; i < triangle.size(); ++i) {
    const Eigen::Vector3d edge = triangle[(i + 1) % triangle.size()] - triangle[i];
    const Eigen::Vector3d arm = point - triangle[i];
    const auto share = std::clamp(edge.dot(arm) / edge.squaredNorm(), 0.0, 1.0);
    distance = std::min(distance, (arm - share * edge).norm());
    above = above && normal.dot(edge.cross(arm)) >= 0;
  }
  if (above) {
    distance = std::min(distance, std::abs(normal.dot(point - triangle[0])) / normal.norm());
  }
  return distance;
}

TriangleTree::Node TriangleTree::nodeOf(std::size_t begin, std::size_t end) const {
  Node node{.box = {}, .begin = begin, .end = end, .halves = 0};
  for (std::size_t i = begin; i < end; ++i) {
    for (const auto& corner : triangles_[i]) {
      node.box.extend(corner);
    }
  }
  return node;
}

TriangleTree::TriangleTree(std::vector<Triangle> triangles) : triangles_(std::move(triangles)) {
  // so many that to look at them takes about as long as at two further boxes
  constexpr std::size_t LargestLeaf = 4;
  nodes_.push_back(nodeOf(0, triangles_.size()));
  for (std::size_t i = 0; i < nodes_.size(); ++i) {
    const auto begin = nodes_[i].begin;
    const auto end = nodes_[i].end;
    if (end - begin <= LargestLeaf) {
      continue;
    }
    // cut across the longest side of the box
    Eigen::Index axis = 0;
    nodes_[i].box.sizes().maxCoeff(&axis);
    const auto place = [&](const Triangle& triangle) {
      return triangle[0](axis) + triangle[1](axis) + triangle[2](axis);
    };
    const auto middle = begin + (end - begin) / 2;
    const auto at = [&](std::size_t index) {
      return triangles_.begin() + static_cast<std::ptrdiff_t>(index);
    };
    std::ranges::nth_element(at(begin), at(middle), at(end), {}, place);
    nodes_[i].halves = nodes_.size();
    nodes_.push_back(nodeOf(begin, middle));
    nodes_.push_back(nodeOf(middle, end));
  }
}

double TriangleTree::distance(const Eigen::Vector3d& point, double limit) const {
  // what rounding may make of a distance: a box that is farther away by less than that gets opened
  const auto margin = 1e-9 * limit;
  // the nodes still to look at; there are two of a level at most, and the levels halve the
  // triangles
  constexpr std::size_t Levels = std::numeric_limits<std::size_t>::digits;
  std::array<std::size_t, 2 * Levels> open{};
  std::size_t count = 1;
  auto closest = limit;
  while (count > 0) {
    const auto& node = nodes_[open[--count]];
    if (node.box.exteriorDistance(point) > closest + margin) {
      continue;
    }
    if (node.halves == 0) {
      for (std::size_t i = node.begin; i < node.end; ++i) {
        closest = std::min(closest, distanceFrom(triangles_[i], point));
      }
    } else {
      // the nearer half last, as it is looked at first then: the other one may be too far away
      // after
      const std::size_t nearer = nodes_[node.halves].box.squaredExteriorDistance(point) <=
                                         nodes_[node.halves + 1].box.squaredExteriorDistance(point)
                                     ? 0
                                     : 1;
      open[count++] = node.halves + 1 - nearer;
      open[count++] = node.halves + nearer;
    }
  }
  return closest;
}

} // namespace seissol::geometry
