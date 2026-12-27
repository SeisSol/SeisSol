// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_POINTMAPPER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_POINTMAPPER_H_

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <vector>

namespace seissol::initializer {

//! The tolerance the off-fault receivers are located with (see findUniqueMeshIds).
constexpr double ReceiverTolerance = 1e-3;
//! The tolerance the point sources are located with (see findUniqueMeshIds).
constexpr double SourceTolerance = 0;

/**
 * @brief The planes of the faces of a cell, by which findUniqueMeshIds decides whether a point lies
 * in the cell.
 *
 * Each face, as MeshTools numbers them, has the plane through its first vertex with its normal,
 * which is not normalized: it is twice as long as the face is large. The value of the plane
 * equation at a point is below zero on the side of the cell, zero on the plane, and above zero
 * beyond it, up to round-off.
 */
class CellPlanes {
  public:
  //! A point with a fourth coordinate of one, at which the plane equations are evaluated.
  using Point = std::array<double, Cell::Dim + 1>;

  //! How a point lies to the cell.
  struct Fit {
    //! the largest value of the plane equations at the point, i.e. that of the face whose side the
    //! point is the farthest out on; the tolerance of findUniqueMeshIds applies to it
    double value{-std::numeric_limits<double>::infinity()};
    //! the largest distance of the point from the planes, positive beyond them
    double distance{-std::numeric_limits<double>::infinity()};
  };

  //! @brief The planes of the cell with the @p vertices , in the order of the vertices of the cells
  //! of a MeshReader.
  explicit CellPlanes(const std::array<const CoordinateT*, Cell::NumVertices>& vertices);

  static Point homogeneous(const Eigen::Vector3d& point) {
    return {point(0), point(1), point(2), 1.0};
  }

  [[nodiscard]] Fit fit(const Point& point) const {
    double maxValue = -std::numeric_limits<double>::infinity();
    double maxDistance = -std::numeric_limits<double>::infinity();

#pragma omp simd reduction(max : maxValue, maxDistance)
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      double resultFace = 0;
      for (std::size_t dim = 0; dim < Cell::Dim + 1; ++dim) {
        resultFace += equations_[dim][face] * point[dim];
      }
      maxValue = std::max(maxValue, resultFace);
      maxDistance = std::max(maxDistance, resultFace / normLengths_[face]);
    }
    return {.value = maxValue, .distance = maxDistance};
  }

  //! @brief The length of the shortest of the normals, by which a value of a plane equation is the
  //! farthest from the plane.
  [[nodiscard]] double shortestNormal() const { return *std::ranges::min_element(normLengths_); }

  /**
   * @brief What findUniqueMeshIds ranks the cell by for a point it takes the cell for: zero where
   * the point lies in the cell up to round-off, and else the value by which it misses the cell.
   */
  [[nodiscard]] double key(const Fit& fit) const { return onFace(fit.distance) ? 0.0 : fit.value; }

  //! @brief Whether a point at the distance @p distance beyond a plane is on it as far as round-off
  //! can tell.
  [[nodiscard]] bool onFace(double distance) const { return distance <= onFace_; }

  private:
  // the coefficients of the plane equations, by dimension (the constant last) and face
  std::array<std::array<double, Cell::NumFaces>, Cell::Dim + 1> equations_{};
  std::array<double, Cell::NumFaces> normLengths_{};
  // the distance from a plane within which a point is on the plane as far as round-off can tell
  double onFace_{0};
};

/**
 * @brief The shape of a cell, by which findUniqueMeshIds decides whether a point lies in the cell.
 *
 * In a straight-sided cell, that is what its CellPlanes tell. A curved cell has no planes. But its
 * map gives a point its reference coordinates, and with them, the point has a place in the
 * straight-sided cell through the same vertices: that place is what the planes are asked about. So
 * a curved cell holds the points that it consists of, and takes a point outside within the same
 * tolerance as a straight-sided one.
 *
 * An instance must not be shared between threads.
 */
class CellShape {
  public:
  using Corners = std::array<const CoordinateT*, Cell::NumVertices>;

  //! @brief A straight-sided cell with the vertices @p corners (cf. CellPlanes).
  explicit CellShape(const Corners& corners) : planes_(corners) {}

  //! @brief A cell with the vertices @p corners and the nodes @p nodes on the lattice of the order
  //! @p order (see geometry::MeshReader::cellNodes).
  CellShape(const Corners& corners, std::size_t order, const std::vector<CoordinateT>& nodes);

  //! @brief The shape that the mesh @p mesh gives the cell of the local id @p id .
  [[nodiscard]] static CellShape ofMeshCell(std::size_t id, const geometry::MeshReader& mesh);

  /**
   * @brief What findUniqueMeshIds ranks the cell by for the point @p point (cf. CellPlanes::key),
   * or none if the point is not in the cell, by more than the tolerance @p tolerance .
   */
  [[nodiscard]] std::optional<double> key(const CellPlanes::Point& point, double tolerance) {
    const auto fit = planes_.fit(point);
    if (curved_.has_value()) {
      return mayHold(fit, tolerance) ? keyInCurved(*curved_, point, tolerance) : std::nullopt;
    }
    return fit.value <= tolerance ? std::optional<double>(planes_.key(fit)) : std::nullopt;
  }

  //! @brief A bound of how far a point of the cell lies from its place in the straight-sided cell
  //! through the vertices; zero for a straight-sided cell.
  [[nodiscard]] double offset() const { return curved_.has_value() ? curved_->offset : 0.0; }

  private:
  /// What a curved cell has besides its planes: its order and nodes, the bound offset(), and the
  /// straight-sided cell through its vertices.
  struct Curved {
    std::size_t order;
    std::vector<geometry::CellTransform::VectorEigenT> nodes;
    double offset;
    geometry::AffineTransform straight;
    //! the map of the cell, once a point has come close to it
    std::optional<geometry::IsoparametricTransform> map;
  };

  //! @brief Whether a curved cell may hold a point that its planes give the fit @p fit : hardly
  //! any cell of a mesh is as close to a point, and to find its reference coordinates takes long.
  [[nodiscard]] bool mayHold(const CellPlanes::Fit& fit, double tolerance) const;

  [[nodiscard]] std::optional<double>
      keyInCurved(Curved& cell, const CellPlanes::Point& point, double tolerance) const;

  CellPlanes planes_;
  std::optional<Curved> curved_;
};

/** Finds the tetrahedrons that contain the points, which have to be the same on every rank.
 *  Returns for each point whether this rank takes it; meshIds has the local id of its cell then,
 * and nothing of use otherwise. No two ranks take the same point. Collective.
 *  The tolerance parameter exists to mitigate numerical errors. Making it too large should have no
 * effect on finding the right cell; but might let points outside the mesh as a whole be found to be
 * inside. However, having it too small could make some points not being assigned to cells properly.
 *  A point is taken for a cell where the CellPlanes of the cell fit it with a value of at most the
 * tolerance; for a curved cell, see CellShape.
 */
std::vector<bool> findUniqueMeshIds(const Eigen::Vector3d* points,
                                    const seissol::geometry::MeshReader& mesh,
                                    std::size_t numPoints,
                                    std::size_t* meshIds,
                                    double tolerance = 0);

/**
 * @brief Decides which rank takes each of several points that more than one of them may have: the
 * one that ranks it by the smallest key, and of several ones with that key, the one with the
 * smallest id. Collective.
 *
 * @param keys what this rank ranks each point by; infinity where it does not have the point
 * @param ids what this rank takes each point for (e.g. a cell), by a number that no other rank has
 * @return for each point, whether this rank takes it
 */
std::vector<bool> assignPoints(const std::vector<double>& keys,
                               const std::vector<std::uint64_t>& ids);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_GEOMETRY_POINTMAPPER_H_
