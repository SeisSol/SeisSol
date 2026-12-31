// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Numerical/BasisFunction.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/DataTypes.h"
#include "Features/DynamicRupture/Output/Geometry.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "TestConfigs.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/FaceTraces.h"

#include <Eigen/Core>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <numeric>
#include <random>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::unit_test {
using namespace seissol::dr;

TEST_CASE("ExtTriangle construction" * doctest::test_suite("dynamicrupture")) {
  ExtTriangle tri(
      CoordinateT{0.0, 0.0, 0.0}, CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 1.0, 0.0});
  CHECK(tri.point(0)[0] == doctest::Approx(0.0));
  CHECK(tri.point(1)[0] == doctest::Approx(1.0));
  CHECK(tri.point(2)[1] == doctest::Approx(1.0));
  CHECK(ExtTriangle::size() == 3);
}

TEST_CASE("getReferenceTriangle" * doctest::test_suite("dynamicrupture")) {
  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    auto tri = getReferenceTriangle(side);
    for (int v = 0; v < 3; ++v) {
      for (int d = 0; d < 3; ++d) {
        CHECK(tri.point(v)[d] >= -1e-15);
        CHECK(tri.point(v)[d] <= 1.0 + 1e-15);
      }
    }
  }
  SUBCASE("Side 0 in z=0 plane") {
    auto tri = getReferenceTriangle(0);
    CHECK(tri.point(0)[2] == doctest::Approx(0.0));
    CHECK(tri.point(1)[2] == doctest::Approx(0.0));
    CHECK(tri.point(2)[2] == doctest::Approx(0.0));
  }
  SUBCASE("Side 3 oblique") {
    auto tri = getReferenceTriangle(3);
    CHECK(tri.point(0)[0] == doctest::Approx(1.0));
    CHECK(tri.point(1)[1] == doctest::Approx(1.0));
    CHECK(tri.point(2)[2] == doctest::Approx(1.0));
  }
}

TEST_CASE("getMidPointTriangle" * doctest::test_suite("dynamicrupture")) {
  ExtTriangle tri(
      CoordinateT{0.0, 0.0, 0.0}, CoordinateT{3.0, 0.0, 0.0}, CoordinateT{0.0, 6.0, 0.0});
  auto mid = getMidPointTriangle(tri);
  CHECK(mid[0] == doctest::Approx(1.0));
  CHECK(mid[1] == doctest::Approx(2.0));
  CHECK(mid[2] == doctest::Approx(0.0));
}

TEST_CASE("getMidPoint" * doctest::test_suite("dynamicrupture")) {
  const CoordinateT a{2.0, 4.0, 6.0};
  const CoordinateT b{8.0, 10.0, 12.0};
  auto mid = getMidPoint(a, b);
  CHECK(mid[0] == doctest::Approx(5.0));
  CHECK(mid[1] == doctest::Approx(7.0));
  CHECK(mid[2] == doctest::Approx(9.0));
}

TEST_CASE("computeTriangleArea" * doctest::test_suite("dynamicrupture")) {
  SUBCASE("Unit right triangle") {
    ExtTriangle tri(
        CoordinateT{0.0, 0.0, 0.0}, CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 1.0, 0.0});
    CHECK(computeTriangleArea(tri) == doctest::Approx(0.5));
  }
  SUBCASE("Equilateral triangle side=2") {
    ExtTriangle tri(CoordinateT{0.0, 0.0, 0.0},
                    CoordinateT{2.0, 0.0, 0.0},
                    CoordinateT{1.0, std::numbers::sqrt3, 0.0});
    CHECK(computeTriangleArea(tri) == doctest::Approx(std::sqrt(3.0)));
  }
  SUBCASE("3D triangle") {
    ExtTriangle tri(
        CoordinateT{0.0, 0.0, 0.0}, CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 0.0, 1.0});
    CHECK(computeTriangleArea(tri) == doctest::Approx(0.5));
  }
  SUBCASE("Degenerate") {
    ExtTriangle tri(
        CoordinateT{0.0, 0.0, 0.0}, CoordinateT{1.0, 0.0, 0.0}, CoordinateT{2.0, 0.0, 0.0});
    CHECK(computeTriangleArea(tri) == doctest::Approx(0.0).epsilon(1e-15));
  }
}

TEST_CASE("getDistanceFromPointToFace" * doctest::test_suite("dynamicrupture")) {
  ExtTriangle face(
      CoordinateT{0.0, 0.0, 0.0}, CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 1.0, 0.0});
  const CoordinateT normal{0.0, 0.0, 1.0};
  SUBCASE("Above") {
    const CoordinateT pt{0.5, 0.5, 3.0};
    CHECK(getDistanceFromPointToFace(pt, face, normal) == doctest::Approx(-3.0));
  }
  SUBCASE("On") {
    const CoordinateT pt{0.25, 0.25, 0.0};
    CHECK(getDistanceFromPointToFace(pt, face, normal) == doctest::Approx(0.0));
  }
  SUBCASE("Below") {
    const CoordinateT pt{0.5, 0.5, -2.0};
    CHECK(getDistanceFromPointToFace(pt, face, normal) == doctest::Approx(2.0));
  }
}

TEST_CASE("projectPointToFace" * doctest::test_suite("dynamicrupture")) {
  ExtTriangle face(
      CoordinateT{0.0, 0.0, 0.0}, CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 1.0, 0.0});
  const CoordinateT normal{0.0, 0.0, 1.0};
  CoordinateT pt{0.3, 0.3, 5.0};
  projectPointToFace(pt, face, normal);
  CHECK(pt[0] == doctest::Approx(0.3));
  CHECK(pt[1] == doctest::Approx(0.3));
  CHECK(pt[2] == doctest::Approx(0.0).epsilon(1e-12));
}

TEST_CASE("getNearestFacePoint" * doctest::test_suite("dynamicrupture")) {
  double facePoints[][2] = {{0.0, 0.0}, {1.0, 0.0}, {0.5, 0.5}, {0.0, 1.0}};
  SUBCASE("Exact match") {
    double target[2] = {1.0, 0.0};
    auto [idx, dist] = getNearestFacePoint(target, facePoints, 4);
    CHECK(idx == 1);
    CHECK(dist == doctest::Approx(0.0));
  }
  SUBCASE("Nearest to center") {
    double target[2] = {0.4, 0.4};
    auto [idx, dist] = getNearestFacePoint(target, facePoints, 4);
    CHECK(idx == 2);
  }
  SUBCASE("Nearest to origin") {
    double target[2] = {0.01, 0.01};
    auto [idx, dist] = getNearestFacePoint(target, facePoints, 4);
    CHECK(idx == 0);
  }
}

TEST_CASE("getClosestInternalStroudGp" * doctest::test_suite("dynamicrupture")) {
  SUBCASE("Interior stays") { CHECK(getClosestInternalStroudGp(15, 4) == 15); }
  SUBCASE("Edge moves inward") {
    CHECK(getClosestInternalStroudGp(3, 4) == 9);
    CHECK(getClosestInternalStroudGp(12, 4) == 13);
    CHECK(getClosestInternalStroudGp(17, 4) == 16);
    CHECK(getClosestInternalStroudGp(32, 4) == 26);
  }
  SUBCASE("Corner moves inward in both directions") {
    CHECK(getClosestInternalStroudGp(0, 4) == 7);
    CHECK(getClosestInternalStroudGp(5, 4) == 10);
    CHECK(getClosestInternalStroudGp(30, 4) == 25);
    CHECK(getClosestInternalStroudGp(35, 4) == 28);
  }
  SUBCASE("Order 2 has a single point inside") {
    for (int index = 0; index < 9; ++index) {
      CHECK(getClosestInternalStroudGp(index, 1) == 4);
    }
  }
}

TEST_CASE("getElementVertexId ranges" * doctest::test_suite("dynamicrupture")) {
  for (int side = 0; side < 4; ++side) {
    std::array<bool, 4> used = {false, false, false, false};
    for (int fv = 0; fv < 3; ++fv) {
      int vid = getElementVertexId(side, fv);
      CHECK(vid >= 0);
      CHECK(vid <= 3);
      used[vid] = true;
    }
    int count = 0;
    for (const bool u : used) {
      if (u) {
        ++count;
      }
    }
    CHECK(count == 3);
  }
}

//! A fault output of @p cellCount cells, emitted the way the refiner emits it: the receivers of a
//! cell lie consecutively, point-major and simulation-minor.
inline Receivers makeFaultOutput(std::size_t cellCount,
                                 std::size_t pointsPerCell,
                                 std::size_t simulationCount,
                                 const std::vector<int>& tags,
                                 const std::vector<std::size_t>& elements,
                                 const std::vector<int>& sides) {
  Receivers points(cellCount * pointsPerCell * simulationCount);
  for (std::size_t cell = 0; cell < cellCount; ++cell) {
    for (std::size_t point = 0; point < pointsPerCell; ++point) {
      for (std::size_t sim = 0; sim < simulationCount; ++sim) {
        auto& receiver = points[(cell * pointsPerCell + point) * simulationCount + sim];
        receiver.faultTag = tags[cell];
        receiver.elementGlobalIndex = elements[cell];
        receiver.localFaceSideId = static_cast<std::int8_t>(sides[cell]);
        receiver.simIndex = static_cast<int>(sim);
      }
    }
  }
  return points;
}

TEST_CASE("fault output cell properties" * doctest::test_suite("dynamicrupture")) {
  // Two faces of the same element. The tags repeat across faces and are chosen so that no tag
  // coincides with a face identifier: a cell property read from the wrong field cannot pass.
  const std::vector<int> tags{101, 101};
  const std::vector<std::size_t> elements{7, 7};
  const std::vector<int> sides{2, 3};

  // the receivers in the order the refiner emitted them
  const auto inOrder = [](const auto& points) {
    std::vector<std::size_t> order(points.size());
    std::iota(order.begin(), order.end(), 0);
    return order;
  };

  SUBCASE("Order zero, one simulation") {
    const auto points = makeFaultOutput(2, 1, 1, tags, elements, sides);
    const auto order = inOrder(points);

    CHECK(faultTagOfCell(points, order, 0, 1, 1) == 101);
    CHECK(faultTagOfCell(points, order, 1, 1, 1) == 101);

    CHECK(globalFaceIdOfCell(points, order, 0, 1, 1) == 7 * Cell::NumFaces + 2);
    CHECK(globalFaceIdOfCell(points, order, 1, 1, 1) == 7 * Cell::NumFaces + 3);
  }

  SUBCASE("Higher order") {
    const std::size_t pointsPerCell = 3;
    const auto points = makeFaultOutput(2, pointsPerCell, 1, tags, elements, sides);
    const auto order = inOrder(points);

    CHECK(firstReceiverOfCell(1, pointsPerCell, 1) == pointsPerCell);
    CHECK(faultTagOfCell(points, order, 1, pointsPerCell, 1) == 101);
    CHECK(globalFaceIdOfCell(points, order, 1, pointsPerCell, 1) == 7 * Cell::NumFaces + 3);
  }

  SUBCASE("Fused simulations") {
    const std::size_t pointsPerCell = 3;
    const std::size_t simulationCount = 4;
    const auto points = makeFaultOutput(2, pointsPerCell, simulationCount, tags, elements, sides);
    const auto order = inOrder(points);

    CHECK(firstReceiverOfCell(1, pointsPerCell, simulationCount) ==
          pointsPerCell * simulationCount);
    CHECK(faultTagOfCell(points, order, 1, pointsPerCell, simulationCount) == 101);
    CHECK(globalFaceIdOfCell(points, order, 1, pointsPerCell, simulationCount) ==
          7 * Cell::NumFaces + 3);
  }

  SUBCASE("The receivers in another order") {
    // e.g. after the topology moved the copies of a face apart
    const auto points = makeFaultOutput(2, 1, 1, tags, elements, sides);
    const std::vector<std::size_t> order{1, 0};

    CHECK(globalFaceIdOfCell(points, order, 0, 1, 1) == 7 * Cell::NumFaces + 3);
    CHECK(globalFaceIdOfCell(points, order, 1, 1, 1) == 7 * Cell::NumFaces + 2);
  }

  SUBCASE("The tag is not the face identifier") {
    const auto points = makeFaultOutput(2, 1, 1, tags, elements, sides);
    const auto order = inOrder(points);

    // Two cells that share a tag but not a face: a field that told them apart would not be the
    // tag, and one that did not would not be the identifier.
    CHECK(faultTagOfCell(points, order, 0, 1, 1) == faultTagOfCell(points, order, 1, 1, 1));
    CHECK(globalFaceIdOfCell(points, order, 0, 1, 1) != globalFaceIdOfCell(points, order, 1, 1, 1));

    for (std::size_t cell = 0; cell < 2; ++cell) {
      CHECK(static_cast<std::size_t>(faultTagOfCell(points, order, cell, 1, 1)) !=
            globalFaceIdOfCell(points, order, cell, 1, 1));
    }
  }
}

TEST_CASE("closestPointOnFace" * doctest::test_suite("dynamicrupture")) {
  using VectorT = geometry::CellTransform::VectorEigenT;
  using FaceVectorT = geometry::FaceTransform::FaceVectorT;
  const std::array<VectorT, Cell::NumVertices> vertices{VectorT(0.1, 0.2, -0.3),
                                                        VectorT(2.1, 0.0, 0.4),
                                                        VectorT(-0.2, 1.7, 0.1),
                                                        VectorT(0.3, 0.1, 2.2)};
  constexpr std::size_t Side = 1;
  const std::vector<FaceVectorT> points{
      FaceVectorT(0.2, 0.3), FaceVectorT(0.6, 0.1), FaceVectorT(0.05, 0.85)};

  SUBCASE("A plane face projects orthogonally") {
    const geometry::AffineFaceTransform face{geometry::AffineTransform(vertices),
                                             geometry::ReferenceFaceMap(Side)};
    for (const auto& point : points) {
      const VectorT normal = face.normal(point).normalized();
      const VectorT off = face.refToSpace(point) + 0.3 * normal;
      const auto found = closestPointOnFace(face, off, FaceVectorT(1.0 / 3, 1.0 / 3));
      CHECK((found - point).norm() == AbsApprox(0.0).epsilon(1e-12));
    }
  }

  SUBCASE("A curved face gives the foot of the perpendicular") {
    // bend the cell: every edge midpoint moves off the straight edge
    constexpr std::array<std::array<std::size_t, 2>, 6> Edges{
        {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
    std::array<VectorT, 6> midpoints{};
    for (std::size_t edge = 0; edge < Edges.size(); ++edge) {
      midpoints[edge] = 0.5 * (vertices[Edges[edge][0]] + vertices[Edges[edge][1]]) +
                        0.05 * VectorT(1.0 + edge, -0.5 * edge, 0.3);
    }
    const geometry::IsoparametricFaceTransform face(
        geometry::IsoparametricTransform::fromEdgeMidpoints(vertices, midpoints),
        geometry::ReferenceFaceMap(Side));
    for (const auto& point : points) {
      // a point off the face along its normal, closer than the face curves away
      const VectorT normal = face.normal(point).normalized();
      const VectorT off = face.refToSpace(point) + 0.02 * normal;
      const auto found = closestPointOnFace(face, off, FaceVectorT(1.0 / 3, 1.0 / 3));
      CHECK((found - point).norm() == AbsApprox(0.0).epsilon(1e-10));
      // and a point on the face is found where it is
      const auto onFace = closestPointOnFace(face, face.refToSpace(point), FaceVectorT(0.3, 0.3));
      CHECK((onFace - point).norm() == AbsApprox(0.0).epsilon(1e-12));
    }
  }
}

/// the directions of a fault with the given normal, whose tangents lie at the given angle from its
/// strike and its dip
inline FaultDirections faultAcross(const CoordinateT& direction, double angle) {
  const Eigen::Vector3d normal =
      Eigen::Vector3d(direction[0], direction[1], direction[2]).normalized();
  FaultDirections directions{};
  directions.faceNormal = {normal(0), normal(1), normal(2)};
  misc::computeStrikeAndDipVectors(directions.faceNormal, directions.strike, directions.dip);
  for (std::size_t d = 0; d < Cell::Dim; ++d) {
    directions.tangent1[d] =
        std::cos(angle) * directions.strike[d] + std::sin(angle) * directions.dip[d];
    directions.tangent2[d] =
        std::cos(angle) * directions.dip[d] - std::sin(angle) * directions.strike[d];
  }
  return directions;
}

/// the components of a stress of the medium, given in the coordinates of the mesh, along the normal
/// and the tangents of a fault
inline std::array<double, 6> stressAlong(const FaultDirections& directions,
                                         const Eigen::Matrix3d& stress) {
  const auto component = [&](const CoordinateT& row, const CoordinateT& column) {
    return Eigen::Vector3d(row.data()).dot(stress * Eigen::Vector3d(column.data()));
  };
  return {component(directions.faceNormal, directions.faceNormal),
          component(directions.tangent1, directions.tangent1),
          component(directions.tangent2, directions.tangent2),
          component(directions.faceNormal, directions.tangent1),
          component(directions.tangent1, directions.tangent2),
          component(directions.faceNormal, directions.tangent2)};
}

/// the same for a traction, given along the normal, the strike and the dip of the fault
inline std::array<double, 6> tractionAlong(const FaultDirections& directions,
                                           const std::array<double, 3>& traction) {
  const auto component = [&](const CoordinateT& tangent) {
    return traction[1] * MeshTools::dot(directions.strike, tangent) +
           traction[2] * MeshTools::dot(directions.dip, tangent);
  };
  return {
      traction[0], 0.0, 0.0, component(directions.tangent1), 0.0, component(directions.tangent2)};
}

TEST_CASE("What a point on a curved fault reads off a quadrature point" *
          doctest::test_suite("dynamicrupture")) {
  Eigen::Matrix3d stress;
  stress << -120.0, 11.0, -7.0, 11.0, -95.0, 23.0, -7.0, 23.0, -60.0;
  const std::array<double, 3> traction{-120.0, -50.0, 35.0};

  // a few degrees between the two, as within a face, and a lot
  const std::vector<std::pair<FaultDirections, FaultDirections>> pairs{
      {faultAcross({1.0, 0.2, 0.1}, 0.0), faultAcross({1.0, 0.24, 0.08}, 0.0)},
      {faultAcross({0.3, 1.0, -0.4}, 0.7), faultAcross({0.35, 1.0, -0.45}, 0.65)},
      {faultAcross({1.0, 0.0, 0.0}, -1.1), faultAcross({0.2, 0.7, 0.5}, 2.0)}};
  for (const auto& [there, own] : pairs) {
    const auto frame = quadraturePointFrame(there, own);
    const auto turnedStress = frame.turnStress(stressAlong(there, stress));
    const auto expectedStress = stressAlong(own, stress);
    const auto turnedTraction = frame.turnTraction(tractionAlong(there, traction));
    const auto expectedTraction = tractionAlong(own, traction);
    for (std::size_t component = 0; component < 6; ++component) {
      CAPTURE(component);
      CHECK(turnedStress[component] == AbsApprox(expectedStress[component]).epsilon(1e-11));
      CHECK(turnedTraction[component] == AbsApprox(expectedTraction[component]).epsilon(1e-11));
    }
    CHECK(frame.directions.tangent1 == there.tangent1);
    CHECK(frame.directions.tangent2 == there.tangent2);
  }

  // a pressure on the fault stays one where the fault bends, although a stress of the medium with
  // nothing but this component has a shear stress there
  const auto& [there, own] = pairs.front();
  const auto pressure = tractionAlong(there, {-120.0, 0.0, 0.0});
  const auto frame = quadraturePointFrame(there, own);
  const auto asTraction = frame.turnTraction(pressure);
  const auto asStress = frame.turnStress(pressure);
  CHECK(std::hypot(asTraction[3], asTraction[5]) == AbsApprox(0.0).epsilon(1e-11));
  CHECK(std::hypot(asStress[3], asStress[5]) > 4.0);
}

TEST_CASE_TEMPLATE("The stress of a point of the fault output" *
                       doctest::test_suite("dynamicrupture"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  constexpr auto NumPaddedPoints = misc::NumPaddedPoints<Cfg>;
  constexpr std::uint32_t SourceCount = 4;
  constexpr std::uint32_t Point = 2;
  constexpr double Tolerance = std::is_same_v<real, double> ? 1e-11 : 1e-4;

  // two nucleations as a traction, and one, as well as the initial state, as a stress
  const std::array<bool, SourceCount> isTraction{true, false, true, false};
  const std::array<double, SourceCount> riseTime{2.0, 0.0, 1.0, 0.0};
  const std::array<double, SourceCount> onset{0.0, 0.5, 5.0, 0.0};
  constexpr double Time = 1.0;
  const auto there = faultAcross({0.3, 1.0, -0.4}, 0.7);
  const auto own = faultAcross({0.35, 1.0, -0.45}, 0.65);

  alignas(Alignment) static real sources[SourceCount][6][NumPaddedPoints]{};
  alignas(Alignment) static real riseTimes[SourceCount][NumPaddedPoints]{};
  alignas(Alignment) static real onsets[SourceCount][NumPaddedPoints]{};
  std::array<double, 6> expected{};
  for (std::uint32_t source = 0; source < SourceCount; ++source) {
    const double level = 1.0 + source;
    Eigen::Matrix3d stress;
    stress << -30.0, level, 4.0, level, -20.0, 7.0 * level, 4.0, 7.0 * level, -10.0;
    const std::array<double, 3> traction{-10.0 * level, 3.0, 8.0 * level};
    const auto along = [&](const FaultDirections& directions) {
      return isTraction[source] ? tractionAlong(directions, traction)
                                : stressAlong(directions, stress);
    };
    const auto atQuadraturePoint = along(there);
    const auto atPoint = along(own);
    const auto fraction = stressSourceFraction<double>(Time, riseTime[source], onset[source]);
    for (std::size_t component = 0; component < 6; ++component) {
      sources[source][component][Point] = static_cast<real>(atQuadraturePoint[component]);
      expected[component] += fraction * atPoint[component];
    }
    riseTimes[source][Point] = static_cast<real>(riseTime[source]);
    onsets[source][Point] = static_cast<real>(onset[source]);
  }
  const auto stressAt = [&](const OutputPoint& point) {
    return stressAtOutputPoint<Cfg>(point,
                                    isTraction.data(),
                                    sources,
                                    riseTimes,
                                    onsets,
                                    SourceCount,
                                    Point,
                                    static_cast<real>(Time));
  };

  OutputPoint point{};
  const auto unturned = stressAt(point);
  const auto summed =
      stressAtTime<Cfg>(sources, riseTimes, onsets, SourceCount, Point, static_cast<real>(Time));
  point.quadraturePointFrame = quadraturePointFrame(there, own);
  const auto turned = stressAt(point);
  for (std::size_t component = 0; component < 6; ++component) {
    CAPTURE(component);
    CHECK(unturned[component] == static_cast<double>(summed[component]));
    CHECK(turned[component] == AbsApprox(expected[component]).epsilon(Tolerance));
  }
}

TEST_CASE_TEMPLATE("A face trace read at a point of a fault is the field there" *
                       doctest::test_suite("dynamicrupture"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using real = Real<Cfg>;
  // The fault output reads either side at a point from the trace it writes on the face, in its own
  // parametrisation of the face, with the face basis at the point in the reference face of that
  // side (getFaceBasisFunctions): the trace read there is its field at the point of its own cell
  // the face point maps to. The corrector and the fault read the trace of the other side through
  // the reflection of the face (init::traceReflection): reflected, the trace read at a point of
  // the face as the neighbour sees it is the field at the point of the cell it maps to.
  constexpr auto BasisDim = multisim::BasisDim<Cfg>;
  constexpr std::size_t Basis = tensor::I<Cfg>::Shape[BasisDim];
  constexpr std::size_t Quantities = tensor::I<Cfg>::Shape[BasisDim + 1];
  constexpr std::size_t Modes = tensor::faceTrace<Cfg>::Shape[BasisDim];
  constexpr double Tolerance = std::is_same_v<real, double> ? 1e-12 : 1e-5;

  // the reference cell itself, so that a point of a face is the point of the cell it maps to
  const geometry::AffineTransform reference(std::array<CoordinateT, Cell::NumVertices>{
      CoordinateT{0, 0, 0}, CoordinateT{1, 0, 0}, CoordinateT{0, 1, 0}, CoordinateT{0, 0, 1}});

  // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
  std::mt19937 rng(20261020);
  std::normal_distribution<double> gauss(0.0, 1.0);
  std::uniform_real_distribution<double> unit(0.0, 1.0);

  alignas(Alignment) std::array<real, tensor::I<Cfg>::size()> field{};
  for (auto& value : field) {
    value = static_cast<real>(gauss(rng));
  }
  const auto fieldView = init::I<Cfg>::view::create(field.data());

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    for (std::size_t side = 0; side < 2; ++side) {
      CAPTURE(face);
      CAPTURE(side);
      FaceTraceT<Cfg> trace{};
      kernel::faceTrace<Cfg> krnl{};
      krnl.bindGlobals(seissol::Pool<Cfg>::host());
      krnl.I = field.data();
      krnl.faceTrace = trace.data();
      krnl.execute(face);
      if (side == 1) {
        // the trace in the parametrisation of the neighbour
        const auto own = trace;
        reflectFaceTrace<Cfg>(own.data(), trace.data());
      }
      const auto traceView = init::faceTrace<Cfg>::view::create(trace.data());

      const geometry::ReferenceFaceMap plus(face);
      const geometry::ReferenceFaceMap map(
          face, side == 0 ? geometry::FaceOrientation::Local : geometry::FaceOrientation::Rotate0);
      for (std::size_t sample = 0; sample < 5; ++sample) {
        // a point of the reference triangle
        double chi = unit(rng);
        double tau = unit(rng);
        if (chi + tau > 1.0) {
          chi = 1.0 - chi;
          tau = 1.0 - tau;
        }
        const geometry::ReferenceFaceMap::FaceVectorT onFace(chi, tau);
        const auto onPlus = plus.faceToCell(onFace);
        const auto faceBasis = dr::getFaceBasisFunctions<Cfg>(
            CoordinateT{onPlus(0), onPlus(1), onPlus(2)}, reference, face);
        REQUIRE(faceBasis.size() == Modes);
        const auto inCell = map.faceToCell(onFace);
        const basis_function::SampledBasisFunctions<double> cellBasis(
            Cfg::ConvergenceOrder, inCell(0), inCell(1), inCell(2));
        REQUIRE(cellBasis.size() == Basis);

        for (std::size_t simulation = 0; simulation < Cfg::NumSimulations; ++simulation) {
          const auto fieldOfSim = multisim::simtensor<Cfg>(fieldView, simulation);
          const auto traceOfSim = multisim::simtensor<Cfg>(traceView, simulation);
          for (std::size_t quantity = 0; quantity < Quantities; ++quantity) {
            double expected = 0.0;
            double scale = 0.0;
            for (std::size_t mode = 0; mode < Basis; ++mode) {
              expected += cellBasis.data()[mode] * fieldOfSim(mode, quantity);
              scale += std::abs(cellBasis.data()[mode] * fieldOfSim(mode, quantity));
            }
            double read = 0.0;
            for (std::size_t mode = 0; mode < Modes; ++mode) {
              read += faceBasis[mode] * traceOfSim(mode, quantity);
            }
            REQUIRE(read == doctest::Approx(expected).epsilon(Tolerance).scale(scale));
          }
        }
      }
    }
  }
}

} // namespace seissol::unit_test
