// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/PointMapper.h"
#include "MockReader.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <random>
#include <vector>

namespace seissol::unit_test {

TEST_CASE("Point mapper" * doctest::test_suite("initializer")) {
  // We do all tests in double precision
  std::array<Eigen::Vector3d, 4> vertices;

  vertices = {{Eigen::Vector3d(0.0, 0.0, 0.0),
               Eigen::Vector3d(1.0, 0.0, 0.0),
               Eigen::Vector3d(0.0, 1.0, 0.0),
               Eigen::Vector3d(0.0, 0.0, 1.0)}};

  const seissol::MockReader mockReader(vertices);

  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937 rnggen(321);
  std::uniform_real_distribution<> rngdist(0.0, 1.0);

  const std::array<Eigen::Vector3d, 3> points{
      Eigen::Vector3d(rngdist(rnggen), rngdist(rnggen), rngdist(rnggen)),
      Eigen::Vector3d(rngdist(rnggen), rngdist(rnggen), rngdist(rnggen)),
      0.25 * (vertices[0] + vertices[1] + vertices[2] + vertices[3])};
  std::array<std::size_t, 3> meshId{std::numeric_limits<std::size_t>::max(),
                                    std::numeric_limits<std::size_t>::max(),
                                    std::numeric_limits<std::size_t>::max()};
  const auto contained =
      seissol::initializer::findUniqueMeshIds(points.data(), mockReader, 3, meshId.data());

  std::vector<bool> expectedContained{false, true, true};
  std::array<std::size_t, 3> expectedMeshId = {std::numeric_limits<std::size_t>::max(), 0, 0};

  CHECK(contained == expectedContained);
  CHECK(meshId == expectedMeshId);
}

TEST_CASE("Point mapper: a point on a shared face goes to the cell with the smaller global id" *
          doctest::test_suite("initializer")) {
  // two cells meeting in the face z = 0, both positively oriented
  const std::array<std::array<double, 3>, 5> coordinates{
      {{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, 0.0, -1.0}}};
  std::vector<Vertex> vertices(coordinates.size());
  for (std::size_t i = 0; i < coordinates.size(); ++i) {
    vertices[i].coords = coordinates[i];
  }
  const std::array<std::array<std::size_t, 4>, 2> cells{{{0, 1, 2, 3}, {0, 2, 1, 4}}};

  const std::array<Eigen::Vector3d, 2> points{Eigen::Vector3d(0.2, 0.2, 0.0),
                                              Eigen::Vector3d(0.1, 0.1, 0.1)};

  // the same two cells, in either order and with either of them holding the smaller global id
  for (const bool swapped : {false, true}) {
    for (const bool upperFirst : {false, true}) {
      std::vector<Element> elements(2);
      for (std::size_t local = 0; local < 2; ++local) {
        const auto cell = upperFirst ? local : 1 - local;
        elements[local].vertices = cells[cell];
        elements[local].localId = local;
        elements[local].globalId = (cell == 0) == swapped ? 3 : 7;
      }
      const seissol::MockReader mockReader(vertices, elements);

      std::array<std::size_t, 2> meshId{std::numeric_limits<std::size_t>::max(),
                                        std::numeric_limits<std::size_t>::max()};
      const auto contained =
          seissol::initializer::findUniqueMeshIds(points.data(), mockReader, 2, meshId.data());

      REQUIRE(contained == std::vector<bool>{true, true});
      // on the shared face, both cells hold the point, and the smaller global id decides
      CHECK(elements[meshId[0]].globalId == 3);
      // inside the upper cell, only that one holds it
      const auto upper = upperFirst ? 0U : 1U;
      CHECK(meshId[1] == upper);
    }
  }
}

TEST_CASE("Point mapper: the cells of a curved mesh hold the points that they consist of" *
          doctest::test_suite("initializer")) {
  using geometry::IsoparametricTransform;
  using Vector = geometry::CellTransform::VectorEigenT;

  // two cells meeting in a face, as above; the middles of their edges are moved
  const std::array<Vector, 5> positions{
      Vector(0, 0, 0), Vector(1, 0, 0), Vector(0, 1, 0), Vector(0, 0, 1), Vector(0, 0, -1)};
  const std::array<std::array<std::size_t, 4>, 2> cells{{{0, 1, 2, 3}, {0, 2, 1, 4}}};
  const auto middle = [&](std::size_t a, std::size_t b) -> Vector {
    const Vector x = 0.5 * (positions[a] + positions[b]);
    return x + 0.05 * Vector(std::sin(5 * x(1) + 1), std::cos(4 * x(2)), std::sin(6 * x(0) + 1));
  };

  std::vector<Vertex> vertices(positions.size());
  for (std::size_t i = 0; i < positions.size(); ++i) {
    std::copy_n(positions[i].data(), Cell::Dim, vertices[i].coords.begin());
  }
  std::vector<Element> elements(cells.size());
  std::vector<IsoparametricTransform> maps;
  std::vector<CoordinateT> nodes;
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    const auto& ids = cells[cell];
    elements[cell].vertices = ids;
    elements[cell].localId = cell;
    elements[cell].globalId = 7 - cell;
    maps.push_back(IsoparametricTransform::fromEdgeMidpoints(
        {positions[ids[0]], positions[ids[1]], positions[ids[2]], positions[ids[3]]},
        {middle(ids[0], ids[1]),
         middle(ids[0], ids[2]),
         middle(ids[0], ids[3]),
         middle(ids[1], ids[2]),
         middle(ids[1], ids[3]),
         middle(ids[2], ids[3])}));
    for (const auto& node : maps.back().nodes()) {
      nodes.push_back({node(0), node(1), node(2)});
    }
  }
  const seissol::MockReader straight(vertices, elements);
  seissol::MockReader curved(vertices, elements);
  curved.setCurvedGeometry(2, nodes);

  const auto find = [](const seissol::MockReader& mesh,
                       const std::vector<Eigen::Vector3d>& points) {
    std::vector<std::size_t> ids(points.size());
    const auto contained =
        seissol::initializer::findUniqueMeshIds(points.data(), mesh, points.size(), ids.data());
    std::vector<std::optional<std::size_t>> found(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
      if (contained[i]) {
        found[i] = ids[i];
      }
    }
    return found;
  };

  // in the reference cell: points inside, up to close to its faces
  std::vector<Vector> inside;
  for (const auto& point : IsoparametricTransform::latticeNodes(7)) {
    inside.emplace_back(Vector::Constant(0.25) + (1 - 1e-6) * (point - Vector::Constant(0.25)));
  }
  std::size_t otherwise = 0;
  for (std::size_t cell = 0; cell < cells.size(); ++cell) {
    std::vector<Eigen::Vector3d> points;
    points.reserve(inside.size());
    for (const auto& point : inside) {
      points.push_back(maps[cell].refToSpace(point));
    }
    const auto found = find(curved, points);
    const auto foundStraight = find(straight, points);
    for (std::size_t i = 0; i < points.size(); ++i) {
      CAPTURE(points[i]);
      CHECK(found[i] == cell);
      otherwise += foundStraight[i] == cell ? 0 : 1;
    }
  }
  // the straight-sided cells hold other points
  CHECK(otherwise > 20);

  // on the common face, both cells hold a point, and the smaller global id decides
  const auto onFace = find(curved, {maps[0].refToSpace(Vector(0.2, 0.3, 0))});
  CHECK(onFace[0] == 1U);
  // beyond an outer face
  const auto beyond = find(curved,
                           {maps[0].refToSpace(Vector(-1e-6, 0.3, 0.3)),
                            maps[1].refToSpace(Vector(0.4, 0.3, 0.3 + 1e-6)),
                            Vector(3, -2, 5)});
  CHECK_FALSE(beyond[0].has_value());
  CHECK_FALSE(beyond[1].has_value());
  CHECK_FALSE(beyond[2].has_value());
}

TEST_CASE("Point mapper: a rank takes the points that it has the best key for" *
          doctest::test_suite("initializer")) {
  constexpr auto None = std::numeric_limits<double>::infinity();
  // (on several ranks, all of them have the same keys and ids here)
  const auto assigned = seissol::initializer::assignPoints({0.0, None, 1e300}, {4, 0, 7});
  CHECK(assigned == std::vector<bool>{true, false, true});
}

} // namespace seissol::unit_test
