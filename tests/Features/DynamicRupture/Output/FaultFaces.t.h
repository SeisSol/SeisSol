// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshDefinition.h"
#include "Features/DynamicRupture/Output/FaultFaces.h"
#include "Features/DynamicRupture/Output/Geometry.h"
#include "Features/DynamicRupture/Output/OutputAux.h"

#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <optional>
#include <random>
#include <vector>

namespace seissol::unit_test {

namespace {

/// A piece of a surface in triangles, each a face of a cell below, with the middles of its edges on
/// the surface
class SurfacePiece {
  public:
  using Vector = geometry::CellTransform::VectorEigenT;
  static constexpr std::size_t Squares = 4;

  static Vector surface(double u, double v) {
    return {u + 0.02 * std::sin(6 * v),
            v + 0.02 * std::sin(5 * u + 1),
            0.08 * std::sin(4 * u + 0.3) * std::cos(5 * v)};
  }

  SurfacePiece() {
    using Parameters = Eigen::Vector2d;
    const auto at = [](const Parameters& p) { return surface(p(0), p(1)); };
    constexpr double Step = 1.0 / Squares;
    for (std::size_t i = 0; i < Squares; ++i) {
      for (std::size_t j = 0; j < Squares; ++j) {
        const Parameters corner(Step * i, Step * j);
        const Parameters right = corner + Parameters(Step, 0);
        const Parameters up = corner + Parameters(0, Step);
        const Parameters across = corner + Parameters(Step, Step);
        for (const auto& [a, b, c] : {std::array<Parameters, 3>{corner, right, up},
                                      std::array<Parameters, 3>{across, up, right}}) {
          const std::array<Vector, Cell::NumVertices> vertices{
              at(a), at(b), at(c), at((a + b + c) / 3) - Vector(0, 0, 0.3)};
          const auto middle = [&](std::size_t k, std::size_t l) -> Vector {
            return 0.5 * (vertices[k] + vertices[l]);
          };
          cells_.push_back(geometry::IsoparametricTransform::fromEdgeMidpoints(vertices,
                                                                               {at((a + b) / 2),
                                                                                at((a + c) / 2),
                                                                                middle(0, 3),
                                                                                at((b + c) / 2),
                                                                                middle(1, 3),
                                                                                middle(2, 3)}));
        }
      }
    }
  }

  [[nodiscard]] std::size_t size() const { return cells_.size(); }

  [[nodiscard]] std::unique_ptr<geometry::FaceTransform> face(std::size_t index) const {
    return std::make_unique<geometry::IsoparametricFaceTransform>(cells_[index],
                                                                  geometry::ReferenceFaceMap(0));
  }

  /// the triangle through the vertices of a face
  [[nodiscard]] dr::ExtTriangle triangle(std::size_t index) const {
    return dr::toExtTriangle(*face(index));
  }

  [[nodiscard]] CoordinateT normal(std::size_t index) const {
    const auto vertices = face(index)->vertices();
    const Vector normal = (vertices[1] - vertices[0]).cross(vertices[2] - vertices[0]).normalized();
    return {normal(0), normal(1), normal(2)};
  }

  void addTo(dr::FaultFaces& faces, double offset) const {
    for (std::size_t i = 0; i < size(); ++i) {
      faces.add(Shift + i, triangle(i), normal(i), offset);
    }
  }

  // the numbers of the faces need not start at zero
  static constexpr std::size_t Shift = 5;

  private:
  std::vector<geometry::IsoparametricTransform> cells_;
};

CoordinateT toCoordinate(const SurfacePiece::Vector& point) {
  return {point(0), point(1), point(2)};
}

} // namespace

TEST_CASE("The faces of the fault: a receiver on a curved one is on that one" *
          doctest::test_suite("dynamicrupture")) {
  const SurfacePiece piece;
  dr::FaultFaces curved(
      [&](std::size_t number) { return piece.face(number - SurfacePiece::Shift); });
  piece.addTo(curved, 0.05);
  dr::FaultFaces plane;
  piece.addTo(plane, 0);

  // points inside, and next to each of the edges
  std::vector<geometry::FaceTransform::FaceVectorT> places;
  constexpr std::size_t Order = 12;
  constexpr double Next = 1e-3;
  for (std::size_t i = 1; i < Order; ++i) {
    const double along = static_cast<double>(i) / Order;
    for (std::size_t j = 1; i + j < Order; ++j) {
      places.emplace_back(along, static_cast<double>(j) / Order);
    }
    places.emplace_back(along * (1 - Next), Next);
    places.emplace_back(Next, along * (1 - Next));
    places.emplace_back(along * (1 - Next), (1 - along) * (1 - Next));
  }

  std::size_t otherwise = 0;
  std::size_t missed = 0;
  for (std::size_t index = 0; index < piece.size(); ++index) {
    const auto face = piece.face(index);
    for (const auto& chi : places) {
      const auto point = face->refToSpace(chi);
      CAPTURE(index);
      CAPTURE(chi);
      const auto found = curved.closest(toCoordinate(point));
      REQUIRE(found.has_value());
      CHECK(found->face == SurfacePiece::Shift + index);
      CHECK(found->distance < 1e-12);

      // and one off the face, whose foot is the same
      constexpr double Off = 1e-4;
      const auto next = curved.closest(toCoordinate(point + Off * face->normal(chi).normalized()));
      REQUIRE(next.has_value());
      CHECK(next->face == SurfacePiece::Shift + index);
      CHECK(next->distance == doctest::Approx(Off));

      // what the triangles through the vertices make of the point
      const auto foundPlane = plane.closest(toCoordinate(point));
      missed += foundPlane.has_value() ? 0 : 1;
      otherwise += foundPlane.has_value() && foundPlane->face != found->face ? 1 : 0;
    }
  }
  CHECK(otherwise > 50);
  CHECK(missed > 50);

  // far from the surface, the triangles decide, on a curved fault as well
  std::size_t held = 0;
  for (std::size_t i = 0; i <= Order; ++i) {
    for (std::size_t j = 0; j <= Order; ++j) {
      const CoordinateT above{static_cast<double>(i) / Order, static_cast<double>(j) / Order, 0.7};
      const auto found = curved.closest(above);
      const auto foundPlane = plane.closest(above);
      REQUIRE(found.has_value() == foundPlane.has_value());
      if (found.has_value()) {
        ++held;
        CHECK(found->face == foundPlane->face);
        CHECK(found->distance == foundPlane->distance);
      }
    }
  }
  CHECK(held > 0);
  // and beside it, there is none
  CHECK_FALSE(curved.closest({3, 0.5, 0}).has_value());
}

TEST_CASE("The faces of the fault: a receiver takes the closest triangle that is over or under it" *
          doctest::test_suite("dynamicrupture")) {
  const SurfacePiece piece;
  dr::FaultFaces plane;
  piece.addTo(plane, 0);
  // a curved fault may have plane faces, here all of them
  dr::FaultFaces none([](std::size_t) { return std::unique_ptr<geometry::FaceTransform>(); });
  piece.addTo(none, 0);

  std::mt19937 generator(7);
  std::uniform_real_distribution<double> across(-0.1, 1.1);
  std::uniform_real_distribution<double> height(-0.6, 0.6);
  std::size_t held = 0;
  for (std::size_t i = 0; i < 2000; ++i) {
    const CoordinateT point{across(generator), across(generator), height(generator)};
    std::optional<std::size_t> face;
    double distance = std::numeric_limits<double>::infinity();
    for (std::size_t index = 0; index < piece.size(); ++index) {
      const auto triangle = piece.triangle(index);
      const auto normal = piece.normal(index);
      if (dr::isInsideFace(point, triangle, normal) > -1e-12) {
        const auto here = std::abs(dr::getDistanceFromPointToFace(point, triangle, normal));
        if (here < distance) {
          distance = here;
          face = SurfacePiece::Shift + index;
        }
      }
    }
    held += face.has_value() ? 1 : 0;
    for (const auto* faces : {&plane, &none}) {
      const auto found = faces->closest(point);
      REQUIRE(found.has_value() == face.has_value());
      if (face.has_value()) {
        CHECK(found->face == face.value());
        CHECK(found->distance == distance);
      }
    }
  }
  CHECK(held > 1000);
  CHECK(held < 2000);
}

} // namespace seissol::unit_test
