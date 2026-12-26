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
#include <cstdint>
#include <limits>
#include <memory>
#include <random>
#include <tuple>
#include <vector>

namespace seissol::unit_test {

namespace faultfacestest {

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
      addTo(faces, i, offset);
    }
  }
  void addTo(dr::FaultFaces& faces, std::size_t index, double offset) const {
    faces.add(Shift + index, id(index), triangle(index), normal(index), offset);
  }

  /// what the faces are known by on all ranks: in another order than their numbers
  [[nodiscard]] std::uint64_t id(std::size_t index) const { return (5 * index + 3) % size(); }

  // the numbers of the faces need not start at zero
  static constexpr std::size_t Shift = 5;

  private:
  std::vector<geometry::IsoparametricTransform> cells_;
};

inline CoordinateT toCoordinate(const SurfacePiece::Vector& point) {
  return {point(0), point(1), point(2)};
}

/// what `closest` gives where no face holds the point
inline constexpr dr::FaultFaces::Closest None{.face = std::numeric_limits<std::size_t>::max(),
                                              .distance = std::numeric_limits<double>::infinity()};

inline dr::FaultFaces::Closest closest(const dr::FaultFaces& faces, const CoordinateT& point) {
  return faces.closest(point).value_or(None);
}

} // namespace faultfacestest

TEST_CASE("The faces of the fault: a receiver on a curved one is on that one" *
          doctest::test_suite("dynamicrupture")) {
  using namespace faultfacestest;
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
      const auto found = closest(curved, toCoordinate(point));
      CHECK(found.face == SurfacePiece::Shift + index);
      CHECK(found.distance < 1e-12);

      // and one off the face, whose foot is the same
      constexpr double Off = 1e-4;
      const auto next = closest(curved, toCoordinate(point + Off * face->normal(chi).normalized()));
      CHECK(next.face == SurfacePiece::Shift + index);
      CHECK(next.distance == doctest::Approx(Off));

      // what the triangles through the vertices make of the point
      const auto foundPlane = closest(plane, toCoordinate(point));
      missed += foundPlane.face == None.face ? 1 : 0;
      otherwise += foundPlane.face != None.face && foundPlane.face != found.face ? 1 : 0;
    }
  }
  CHECK(otherwise > 50);
  CHECK(missed > 50);

  // far from the surface, the triangles decide, on a curved fault as well
  std::size_t held = 0;
  for (std::size_t i = 0; i <= Order; ++i) {
    for (std::size_t j = 0; j <= Order; ++j) {
      const CoordinateT above{static_cast<double>(i) / Order, static_cast<double>(j) / Order, 0.7};
      const auto found = closest(curved, above);
      const auto foundPlane = closest(plane, above);
      held += found.face != None.face ? 1 : 0;
      CHECK(found.face == foundPlane.face);
      CHECK(found.distance == foundPlane.distance);
    }
  }
  CHECK(held > 0);
  // and beside it, there is none
  CHECK_FALSE(curved.closest({3, 0.5, 0}).has_value());
}

TEST_CASE("The faces of the fault: a receiver takes the closest triangle that is over or under it" *
          doctest::test_suite("dynamicrupture")) {
  using namespace faultfacestest;
  const SurfacePiece piece;
  dr::FaultFaces plane;
  piece.addTo(plane, 0);
  // a curved fault may have plane faces, here all of them
  dr::FaultFaces none([](std::size_t) { return std::unique_ptr<geometry::FaceTransform>(); });
  piece.addTo(none, 0);

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 generator(7);
  std::uniform_real_distribution<double> across(-0.1, 1.1);
  std::uniform_real_distribution<double> height(-0.6, 0.6);
  std::size_t held = 0;
  for (std::size_t i = 0; i < 2000; ++i) {
    const CoordinateT point{across(generator), across(generator), height(generator)};
    auto expected = None;
    for (std::size_t index = 0; index < piece.size(); ++index) {
      const auto triangle = piece.triangle(index);
      const auto normal = piece.normal(index);
      if (dr::isInsideFace(point, triangle, normal) > -1e-12) {
        const auto here = std::abs(dr::getDistanceFromPointToFace(point, triangle, normal));
        if (here < expected.distance) {
          expected.distance = here;
          expected.face = SurfacePiece::Shift + index;
        }
      }
    }
    held += expected.face != None.face ? 1 : 0;
    for (const auto* faces : {&plane, &none}) {
      const auto found = closest(*faces, point);
      CHECK(found.face == expected.face);
      CHECK(found.distance == expected.distance);
    }
  }
  CHECK(held > 1000);
  CHECK(held < 2000);
}

TEST_CASE("The faces of the fault: several ranks agree on the one that one rank finds" *
          doctest::test_suite("dynamicrupture")) {
  using namespace faultfacestest;
  const SurfacePiece piece;
  constexpr std::size_t Ranks = 3;
  for (const bool curved : {false, true}) {
    CAPTURE(curved);
    const auto noFaces = [&] {
      return curved ? dr::FaultFaces([&](std::size_t number) {
        return piece.face(number - SurfacePiece::Shift);
      })
                    : dr::FaultFaces();
    };
    const double offset = curved ? 0.05 : 0;
    auto all = noFaces();
    piece.addTo(all, offset);
    std::vector<dr::FaultFaces> ranks;
    for (std::size_t rank = 0; rank < Ranks; ++rank) {
      ranks.push_back(noFaces());
      // (in the other order, which must not matter)
      for (std::size_t index = piece.size(); index > 0; --index) {
        if ((index - 1) % Ranks == rank) {
          piece.addTo(ranks.back(), index - 1, offset);
        }
      }
    }
    // (as the ranks of a run do, see PickPointBuilder)
    for (auto& rank : ranks) {
      CHECK(rank.reach() <= all.reach());
      rank.extendReach(all.reach());
    }

    // the vertices, which several faces share; then points on the surface, close to it and far away
    std::vector<CoordinateT> points;
    for (std::size_t i = 0; i <= SurfacePiece::Squares; ++i) {
      for (std::size_t j = 0; j <= SurfacePiece::Squares; ++j) {
        constexpr double Step = 1.0 / SurfacePiece::Squares;
        points.push_back(toCoordinate(SurfacePiece::surface(Step * i, Step * j)));
      }
    }
    const auto shared = points.size();
    // NOLINTNEXTLINE(bugprone-random-generator-seed)
    std::mt19937 generator(11);
    std::uniform_real_distribution<double> within(0, 1);
    for (const double height : {0.0, 0.05, 0.2, 0.6}) {
      for (std::size_t i = 0; i < 100; ++i) {
        const double u = within(generator);
        const double v = within(generator);
        points.push_back(
            toCoordinate(SurfacePiece::surface(u, v) + SurfacePiece::Vector(0, 0, height)));
      }
    }

    std::size_t held = 0;
    for (std::size_t i = 0; i < points.size(); ++i) {
      CAPTURE(i);
      const auto expected = closest(all, points[i]);
      auto found = None;
      const auto order = [](const dr::FaultFaces::Closest& face) {
        return std::tuple(!face.byShape, face.distance, face.id);
      };
      for (const auto& rank : ranks) {
        const auto here = closest(rank, points[i]);
        if (order(here) < order(found)) {
          found = here;
        }
      }
      CHECK(found.face == expected.face);
      CHECK(found.distance == expected.distance);
      CHECK(found.byShape == expected.byShape);
      if (expected.face != None.face) {
        ++held;
        CHECK(expected.id == piece.id(expected.face - SurfacePiece::Shift));
      }
      if (curved && i < shared) {
        CHECK(expected.byShape);
      }
    }
    CHECK(held > points.size() / 2);
  }
}

} // namespace seissol::unit_test
