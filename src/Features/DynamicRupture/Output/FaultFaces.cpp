// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FaultFaces.h"

#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Features/DynamicRupture/Output/Geometry.h"
#include "Features/DynamicRupture/Output/OutputAux.h"

#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::dr {

void FaultFaces::add(std::size_t number,
                     std::uint64_t id,
                     const ExtTriangle& triangle,
                     const CoordinateT& normal,
                     double offset) {
  Face face{.number = number, .id = id, .triangle = triangle, .normal = normal, .lo = {}, .hi = {}};
  double largest = 0;
  for (std::size_t vertex = 0; vertex < ExtTriangle::size(); ++vertex) {
    for (const auto coordinate : triangle.point(vertex)) {
      largest = std::max(largest, std::abs(coordinate));
    }
  }
  // with room for round-off
  const double margin = offset + 1e-9 * largest;
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    const auto [lo, hi] =
        std::minmax({triangle.point(0)[d], triangle.point(1)[d], triangle.point(2)[d]});
    face.lo[d] = lo - margin;
    face.hi[d] = hi + margin;
    extendReach(face.hi[d] - face.lo[d]);
  }
  faces_.push_back(face);
}

std::optional<double> FaultFaces::distanceToPlane(const Face& face, const CoordinateT& point) {
  if (isInsideFace(point, face.triangle, face.normal) > -1e-12) {
    // (the distance has the sign of the side of the face the point is on)
    return std::abs(getDistanceFromPointToFace(point, face.triangle, face.normal));
  }
  return {};
}

std::optional<double> FaultFaces::distanceToCurved(const Face& face,
                                                   const CoordinateT& point) const {
  const auto curved = curved_(face.number);
  if (curved == nullptr) {
    return distanceToPlane(face, point);
  }
  using geometry::FaceTransform;
  // from the foot in the plane through the vertices
  const FaceTransform::VectorT given(point.data());
  const auto vertices = curved->vertices();
  FaceTransform::JacobianT edges;
  edges << vertices[1] - vertices[0], vertices[2] - vertices[0];
  const FaceTransform::FaceVectorT start =
      (edges.transpose() * edges).ldlt().solve(edges.transpose() * (given - vertices[0]));
  const auto foot = closestPointOnFace(*curved, given, start);

  constexpr double RoundOff = 1e-9;
  if (foot.allFinite() && foot.minCoeff() >= -RoundOff && foot.sum() <= 1 + RoundOff) {
    return (curved->refToSpace(foot) - given).norm();
  }
  return {};
}

std::optional<FaultFaces::Closest> FaultFaces::closest(const CoordinateT& point) const {
  // No face is closer than the box around it is. So the faces are asked in the order of the
  // distances of their boxes, up to those that are farther away than the closest face so far.
  using Box = std::pair<double, std::size_t>;
  std::vector<Box> boxes;
  boxes.reserve(faces_.size());
  for (std::size_t i = 0; i < faces_.size(); ++i) {
    double squared = 0;
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      const double outside =
          std::max({faces_[i].lo[d] - point[d], point[d] - faces_[i].hi[d], 0.0});
      squared += outside * outside;
    }
    boxes.emplace_back(std::sqrt(squared), i);
  }

  const auto search = [&](double reach, const auto& distanceTo) -> std::optional<Closest> {
    auto left = boxes;
    std::ranges::make_heap(left, std::greater<Box>());
    std::optional<std::size_t> found;
    while (!left.empty() && left.front().first <= reach) {
      const auto index = left.front().second;
      std::ranges::pop_heap(left, std::greater<Box>());
      left.pop_back();
      const std::optional<double> distance = distanceTo(faces_[index]);
      if (distance.has_value() &&
          (distance.value() < reach ||
           (distance.value() == reach &&
            (!found.has_value() || faces_[index].id < faces_[found.value()].id)))) {
        reach = distance.value();
        found = index;
      }
    }
    if (!found.has_value()) {
      return {};
    }
    const auto& face = faces_[found.value()];
    return Closest{.face = face.number, .distance = reach, .id = face.id};
  };

  if (curved_) {
    auto found = search(reach_, [&](const Face& face) { return distanceToCurved(face, point); });
    if (found.has_value()) {
      found->byShape = true;
      return found;
    }
  }
  return search(std::numeric_limits<double>::infinity(),
                [&](const Face& face) { return distanceToPlane(face, point); });
}

} // namespace seissol::dr
