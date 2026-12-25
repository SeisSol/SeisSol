// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTFACES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTFACES_H_

#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Features/DynamicRupture/Output/Geometry.h"

#include <array>
#include <cstddef>
#include <functional>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace seissol::dr {

/**
 * @brief The faces of the fault, of which an on-fault receiver takes the closest one that holds it.
 *
 * A plane face holds the points whose projection along its normal lies in it, however far they are.
 * A curved face holds those that are no farther from it than faces are large and have the foot of a
 * perpendicular in it. A point on the face is its own foot, whereas the plane triangle through the
 * vertices of the face may miss it: the point then lies over the triangle of another face, or over
 * none, on the outer side of an edge at which they meet at an angle. Where no curved face holds a
 * point, the triangles decide.
 */
class FaultFaces {
  public:
  //! @brief Gives the curved face of a number (see add), or none where that one is plane.
  using CurvedFace = std::function<std::unique_ptr<geometry::FaceTransform>(std::size_t)>;

  //! @brief The face that holds a point, by its number, and how far the point is from it.
  struct Closest {
    std::size_t face{0};
    double distance{0};
  };

  //! @brief No faces yet; those to come are plane, or as @p curved gives them.
  explicit FaultFaces(CurvedFace curved = {}) : curved_(std::move(curved)) {}

  /**
   * @brief Adds a face.
   *
   * @param number what identifies the face
   * @param triangle the plane one through its vertices
   * @param normal the normal of that one, as isInsideFace takes it
   * @param offset how far a point of the face lies from its place in the plane one, at most
   */
  void add(std::size_t number,
           const ExtTriangle& triangle,
           const CoordinateT& normal,
           double offset = 0);

  /**
   * @brief The closest of the faces that hold @p point , of several ones the first that was added;
   * or none if no face holds it.
   */
  [[nodiscard]] std::optional<Closest> closest(const CoordinateT& point) const;

  private:
  struct Face {
    std::size_t number{0};
    ExtTriangle triangle;
    CoordinateT normal{};
    //! the corners of a box around the face
    std::array<double, 3> lo{};
    std::array<double, 3> hi{};
  };

  [[nodiscard]] static std::optional<double> distanceToPlane(const Face& face,
                                                             const CoordinateT& point);
  [[nodiscard]] std::optional<double> distanceToCurved(const Face& face,
                                                       const CoordinateT& point) const;

  std::vector<Face> faces_;
  CurvedFace curved_;
  //! the largest extent of the boxes
  double extent_{0};
};

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FAULTFACES_H_
