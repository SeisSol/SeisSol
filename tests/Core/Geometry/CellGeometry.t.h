// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Common/Constants.h"
#include "Core/Geometry/CellGeometry.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/IsoparametricTransform.h"
#include "MockReader.h"
#include "TestHelper.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

namespace seissol::unit_test::cellgeometry {

using seissol::geometry::AffineFaceTransform;
using seissol::geometry::AffineTransform;
using seissol::geometry::IsoparametricTransform;
using VectorT = seissol::geometry::CellTransform::VectorEigenT;
using FaceVectorT = seissol::geometry::FaceTransform::FaceVectorT;

TEST_CASE("Cell geometry of a mesh" * doctest::test_suite("geometry")) {
  constexpr double Epsilon = 1e-12;
  const std::array<Eigen::Vector3d, Cell::NumVertices> vertices{Eigen::Vector3d(0.1, 0.2, -0.3),
                                                                Eigen::Vector3d(2.1, 0.0, 0.4),
                                                                Eigen::Vector3d(-0.2, 1.7, 0.1),
                                                                Eigen::Vector3d(0.3, 0.1, 2.2)};
  MockReader mesh(vertices);
  const std::vector<VectorT> points{
      VectorT(0.1, 0.2, 0.3), VectorT(0.25, 0.25, 0.25), VectorT(0.7, 0.1, 0.05)};

  SUBCASE("A straight-sided mesh gives the affine transforms") {
    REQUIRE(mesh.geometryOrder() == 1);
    const auto affine = AffineTransform::fromMeshCell(0, mesh);
    const auto transform = seissol::geometry::cellTransformOf(0, mesh);
    for (const auto& point : points) {
      REQUIRE((transform->refToSpace(point) - affine.refToSpace(point)).norm() ==
              AbsApprox(0.0).epsilon(Epsilon));
    }
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      const auto face = seissol::geometry::faceTransformOf(0, side, mesh);
      const auto expected = AffineFaceTransform::fromMeshCell(0, side, mesh);
      const auto center = FaceVectorT(Face::ReferenceBarycenter.data());
      REQUIRE((face->normal(center) - expected.normal(center)).norm() ==
              AbsApprox(0.0).epsilon(Epsilon));
    }
  }

  // bend the cell: every edge midpoint moves off the straight edge
  std::array<VectorT, Cell::NumVertices> corners{};
  for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
    corners[i] = vertices[i];
  }
  std::array<VectorT, 6> midpoints{};
  constexpr std::array<std::array<std::size_t, 2>, 6> Edges{
      {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
  for (std::size_t edge = 0; edge < Edges.size(); ++edge) {
    midpoints[edge] = 0.5 * (corners[Edges[edge][0]] + corners[Edges[edge][1]]) +
                      0.05 * VectorT(1.0 + edge, -0.5 * edge, 0.3);
  }
  const auto curved = IsoparametricTransform::fromEdgeMidpoints(corners, midpoints);
  std::vector<CoordinateT> nodes;
  for (const auto& node : curved.nodes()) {
    nodes.push_back({node(0), node(1), node(2)});
  }

  SUBCASE("A curved mesh gives the transform through its nodes") {
    mesh.setCurvedGeometry(2, nodes);
    REQUIRE(mesh.geometryOrder() == 2);
    REQUIRE(mesh.cellNodes(0).size() == nodes.size());
    const auto transform = seissol::geometry::cellTransformOf(0, mesh);
    for (const auto& point : points) {
      REQUIRE((transform->refToSpace(point) - curved.refToSpace(point)).norm() ==
              AbsApprox(0.0).epsilon(Epsilon));
      REQUIRE((transform->refToSpaceJacobian(point) - curved.refToSpaceJacobian(point)).norm() ==
              AbsApprox(0.0).epsilon(Epsilon));
    }
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      const auto face = seissol::geometry::faceTransformOf(0, side, mesh);
      const FaceVectorT point(0.2, 0.3);
      REQUIRE((face->refToSpace(point) - curved.refToSpace(face->refToCell(point))).norm() ==
              AbsApprox(0.0).epsilon(Epsilon));
    }
  }

  SUBCASE("Moving the mesh moves the nodes of its curved cells along") {
    mesh.setCurvedGeometry(2, nodes);
    const Eigen::Vector3d displacement(1.0, -2.0, 0.5);
    mesh.displaceMesh(displacement);
    Eigen::Matrix3d scaling;
    scaling << 2.0, 0.1, 0.0, 0.0, 1.5, 0.0, 0.2, 0.0, 0.5;
    mesh.scaleMesh(scaling);
    const auto transform = seissol::geometry::cellTransformOf(0, mesh);
    for (const auto& point : points) {
      const VectorT expected = scaling * (curved.refToSpace(point) + displacement);
      REQUIRE((transform->refToSpace(point) - expected).norm() == AbsApprox(0.0).epsilon(Epsilon));
    }
  }
}

TEST_CASE("Relative thickness of a cell" * doctest::test_suite("geometry")) {
  const std::array<VectorT, Cell::NumVertices> vertices{VectorT(0.1, 0.2, -0.3),
                                                        VectorT(2.1, 0.0, 0.4),
                                                        VectorT(-0.2, 1.7, 0.1),
                                                        VectorT(0.3, 0.1, 2.2)};

  SUBCASE("A straight-sided cell has the thickness one") {
    REQUIRE(seissol::geometry::relativeThickness(AffineTransform(vertices), vertices) == 1.0);
    REQUIRE(seissol::geometry::relativeThickness(IsoparametricTransform::fromVertices(vertices, 2),
                                                 vertices) == doctest::Approx(1.0));
  }

  SUBCASE("A cell whose edges bend inwards is thinner where they do") {
    // pull every edge midpoint towards the barycentre: the cell is squeezed near its edges
    constexpr std::array<std::array<std::size_t, 2>, 6> Edges{
        {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
    const VectorT center = 0.25 * (vertices[0] + vertices[1] + vertices[2] + vertices[3]);
    std::array<VectorT, 6> midpoints{};
    for (std::size_t edge = 0; edge < Edges.size(); ++edge) {
      const VectorT straight = 0.5 * (vertices[Edges[edge][0]] + vertices[Edges[edge][1]]);
      midpoints[edge] = straight + 0.15 * (center - straight);
    }
    const auto curved = IsoparametricTransform::fromEdgeMidpoints(vertices, midpoints);
    const double thickness = seissol::geometry::relativeThickness(curved, vertices);
    REQUIRE(thickness < 1.0);
    REQUIRE(thickness > 0.0);
    // and it is the smallest ratio of the smallest singular values on the lattice it looks at
    const double straight = Eigen::JacobiSVD<Eigen::Matrix3d>(AffineTransform(vertices).jacobian())
                                .singularValues()
                                .minCoeff();
    double expected = 1.0;
    for (const auto& point : IsoparametricTransform::latticeNodes(4)) {
      expected = std::min(expected,
                          Eigen::JacobiSVD<Eigen::Matrix3d>(curved.refToSpaceJacobian(point))
                                  .singularValues()
                                  .minCoeff() /
                              straight);
    }
    REQUIRE(thickness <= expected);
    REQUIRE(thickness == doctest::Approx(expected).epsilon(0.05));
  }
}

TEST_CASE("Frame of a fault at a point of its face" * doctest::test_suite("geometry")) {
  constexpr double Epsilon = 1e-12;
  const std::array<VectorT, Cell::NumVertices> vertices{VectorT(0.1, 0.2, -0.3),
                                                        VectorT(2.1, 0.0, 0.4),
                                                        VectorT(-0.2, 1.7, 0.1),
                                                        VectorT(0.3, 0.1, 2.2)};
  constexpr std::size_t Side = 1;
  const AffineFaceTransform plane{AffineTransform(vertices),
                                  seissol::geometry::ReferenceFaceMap(Side)};

  // the frame of the fault, as a mesh reader sets it up from the plane through the vertices
  const auto basis = plane.faceAlignedBasis();
  seissol::Fault fault{};
  const auto toCoordinate = [](const VectorT& vector) {
    const VectorT unit = vector.normalized();
    return CoordinateT{unit(0), unit(1), unit(2)};
  };
  fault.normal = toCoordinate(basis[0]);
  fault.tangent1 = toCoordinate(basis[1]);
  fault.tangent2 = toCoordinate(basis[2]);
  const VectorT straightNormal(fault.normal.data());
  const VectorT straightTangent1(fault.tangent1.data());

  const std::vector<FaceVectorT> points{
      FaceVectorT(0.2, 0.3), FaceVectorT(1.0 / 3, 1.0 / 3), FaceVectorT(0.05, 0.9)};

  SUBCASE("A plane face has the frame of the fault at every point") {
    for (const auto& point : points) {
      const auto frame = seissol::geometry::faultFrameAt(plane, fault, point);
      REQUIRE(frame.normal == straightNormal);
      REQUIRE(frame.tangent1 == straightTangent1);
      REQUIRE(frame.tangent2 == VectorT(fault.tangent2.data()));
      REQUIRE(frame.surfaceJacobian == plane.surfaceJacobian(point));
    }
  }

  SUBCASE("A curved face turns the frame along it") {
    constexpr std::array<std::array<std::size_t, 2>, 6> Edges{
        {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}};
    std::array<VectorT, 6> midpoints{};
    for (std::size_t edge = 0; edge < Edges.size(); ++edge) {
      midpoints[edge] = 0.5 * (vertices[Edges[edge][0]] + vertices[Edges[edge][1]]) +
                        0.05 * VectorT(1.0 + edge, -0.5 * edge, 0.3);
    }
    const seissol::geometry::IsoparametricFaceTransform face(
        IsoparametricTransform::fromEdgeMidpoints(vertices, midpoints),
        seissol::geometry::ReferenceFaceMap(Side));

    bool turns = false;
    for (const auto& point : points) {
      const auto frame = seissol::geometry::faultFrameAt(face, fault, point);
      const VectorT normal = face.normal(point);
      // the normal of the face there, with its norm as the surface Jacobian
      REQUIRE(frame.surfaceJacobian == doctest::Approx(normal.norm()));
      REQUIRE((frame.normal - normal.normalized()).norm() == AbsApprox(0.0).epsilon(Epsilon));
      // an orthonormal right-handed frame
      REQUIRE(frame.tangent1.norm() == doctest::Approx(1.0));
      REQUIRE(frame.normal.dot(frame.tangent1) == AbsApprox(0.0).epsilon(Epsilon));
      REQUIRE((frame.normal.cross(frame.tangent1) - frame.tangent2).norm() ==
              AbsApprox(0.0).epsilon(Epsilon));
      // whose first tangent is the one of the fault turned into the plane of the face there
      REQUIRE(frame.tangent1.dot(frame.normal.cross(straightTangent1)) ==
              AbsApprox(0.0).epsilon(Epsilon));
      REQUIRE(frame.tangent1.dot(straightTangent1) > 0.0);
      turns = turns || (frame.normal - straightNormal).norm() > 1e-3;
    }
    REQUIRE(turns);
  }
}

} // namespace seissol::unit_test::cellgeometry
