// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_TRIANGLETREE_H_
#define SEISSOL_SRC_CORE_GEOMETRY_TRIANGLETREE_H_

#include <Eigen/Dense>
#include <array>
#include <cstddef>
#include <vector>

namespace seissol::geometry {

/// A triangle in space, by its corners.
using Triangle = std::array<Eigen::Vector3d, 3>;

/// The distance of `point` from the closest point of `triangle`.
double distanceFrom(const Triangle& triangle, const Eigen::Vector3d& point);

/// Triangles, sorted into boxes within boxes, to find how far a point is from the closest of them
/// without a look at all of them.
class TriangleTree {
  public:
  explicit TriangleTree(std::vector<Triangle> triangles);

  /// The distance of `point` from the closest of the triangles, or `limit` if that is farther away.
  /// It does not depend on the order of the triangles, bit by bit.
  [[nodiscard]] double distance(const Eigen::Vector3d& point, double limit) const;

  private:
  /// A box around the triangles from the place `begin` up to the place `end`.
  struct Node {
    Eigen::AlignedBox3d box;
    std::size_t begin{};
    std::size_t end{};
    /// the place of the first of the two nodes with one half of the triangles each, the second one
    /// comes right after it; zero for a node without them
    std::size_t halves{};
  };

  [[nodiscard]] Node nodeOf(std::size_t begin, std::size_t end) const;

  std::vector<Triangle> triangles_;
  /// the one with all triangles first
  std::vector<Node> nodes_;
};

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_TRIANGLETREE_H_
