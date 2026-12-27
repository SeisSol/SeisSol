// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRupture/Misc.h"
#include "DynamicRupture/Output/OutputAux.h"
#include "Geometry/MeshReader.h"
#include "Geometry/MeshTools.h"
#include "Geometry/MockReader.h"
#include "Initializer/PointMapper.h"
#include "Numerical/BasisFunction.h"
#include "Numerical/Transformation.h"
#include "TestHelper.h"

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <utility>
#include <vector>

namespace seissol::unit_test {

using namespace seissol;
using namespace seissol::dr;

TEST_CASE("DR Geometry") {
  constexpr static int X{0};
  constexpr static int Y{1};
  constexpr static int Z{2};

  [[maybe_unused]] constexpr static int Xi{0};
  constexpr static int Eta{1};
  constexpr static int Zeta{2};

  SUBCASE("Projection") {

    // Given a reference triangle in the first octant
    // TargetPoint - intersection of a line (which starts from the origin and goes along [1,1,1]
    // vector) and the inclined face (4th face)
    ExtVrtxCoords targetPoint{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};

    // 4th face
    const ExtTriangle face(
        ExtVrtxCoords{1.0, 0.0, 0.0}, ExtVrtxCoords{0.0, 1.0, 0.0}, ExtVrtxCoords{0.0, 0.0, 1.0});

    constexpr double Epsilon = 1e-6;
    {
      ExtVrtxCoords testPoint{0.0, 0.0, 0.0};
      VrtxCoords normalDirection{1.0, 1.0, 1.0};

      projectPointToFace(testPoint, face, normalDirection);

      REQUIRE(testPoint[X] == AbsApprox(targetPoint[X]).epsilon(Epsilon));
      REQUIRE(testPoint[Y] == AbsApprox(targetPoint[Y]).epsilon(Epsilon));
      REQUIRE(testPoint[Z] == AbsApprox(targetPoint[Z]).epsilon(Epsilon));
    }
    {
      ExtVrtxCoords testPoint{1.0, 1.0, 1.0};
      VrtxCoords normalDirection{-1.0, -1.0, -1.0};

      projectPointToFace(testPoint, face, normalDirection);

      REQUIRE(testPoint[X] == AbsApprox(targetPoint[X]).epsilon(Epsilon));
      REQUIRE(testPoint[Y] == AbsApprox(targetPoint[Y]).epsilon(Epsilon));
      REQUIRE(testPoint[Z] == AbsApprox(targetPoint[Z]).epsilon(Epsilon));
    }
  }

  SUBCASE("MiddlePoint") {
    const ExtVrtxCoords point1{1.0, 2.0, 3.0};
    const ExtVrtxCoords point2{-3.0, -2.0, -1.0};

    auto testMiddle = getMidPoint(point1, point2);

    constexpr double Epsilon = 1e-6;
    REQUIRE(testMiddle[0] == AbsApprox(-1.0).epsilon(Epsilon));
    REQUIRE(testMiddle[1] == AbsApprox(0.0).epsilon(Epsilon));
    REQUIRE(testMiddle[2] == AbsApprox(1.0).epsilon(Epsilon));
  }

  SUBCASE("MidTrianglePoint") {
    const ExtVrtxCoords point1{0.5, 0.0, 2.0};
    const ExtVrtxCoords point2{-0.5, 0.0, 3.0};
    const ExtVrtxCoords point3{3.0, 1.0, -2.0};
    const ExtTriangle triangle(point1, point2, point3);

    auto testMiddle = getMidPointTriangle(triangle);

    constexpr double Epsilon = 1e-6;
    REQUIRE(testMiddle[X] == AbsApprox(1.0).epsilon(Epsilon));
    REQUIRE(testMiddle[Y] == AbsApprox(1 / 3.0).epsilon(Epsilon));
    REQUIRE(testMiddle[Z] == AbsApprox(1.0).epsilon(Epsilon));
  }

  SUBCASE("TriangleQuadraturePoints") {
    // Coordinates are taken from the Fortran implementation
    const double chiFortran[] = {
        0.94373743946307787,     0.94373743946307787,     0.94373743946307787,
        0.94373743946307787,     0.94373743946307787,     0.94373743946307787,
        0.94373743946307787,     0.81975930826310761,     0.81975930826310761,
        0.81975930826310761,     0.81975930826310761,     0.81975930826310761,
        0.81975930826310761,     0.81975930826310761,     0.64737528288683033,
        0.64737528288683033,     0.64737528288683033,     0.64737528288683033,
        0.64737528288683033,     0.64737528288683033,     0.64737528288683033,
        0.45284637366944464,     0.45284637366944464,     0.45284637366944464,
        0.45284637366944464,     0.45284637366944464,     0.45284637366944464,
        0.45284637366944464,     0.26578982278458946,     0.26578982278458946,
        0.26578982278458946,     0.26578982278458946,     0.26578982278458946,
        0.26578982278458946,     0.26578982278458946,     0.11467905316090421,
        0.11467905316090421,     0.11467905316090421,     0.11467905316090421,
        0.11467905316090421,     0.11467905316090421,     0.11467905316090421,
        2.2479386438712501E-002, 2.2479386438712501E-002, 2.2479386438712501E-002,
        2.2479386438712501E-002, 2.2479386438712501E-002, 2.2479386438712501E-002,
        2.2479386438712501E-002};

    const double tauFortran[] = {
        5.4830900955589179E-002, 4.8991501878361855E-002, 3.9548223967454631E-002,
        2.8131280268461067E-002, 1.6714336569467501E-002, 7.2710586585602805E-003,
        1.4316595813329493E-003, 0.17565427919525450,     0.15694739278690259,
        0.12669525127960912,     9.0120345868446194E-002, 5.3545440457283260E-002,
        2.3293298949989799E-002, 4.5864125416378871E-003, 0.34365181310645293,
        0.30705347083287471,     0.24786787440468791,     0.17631235855658484,
        0.10475684270848173,     4.5571246280294943E-002, 8.9729040067167108E-003,
        0.53323073117395925,     0.47644255178423012,     0.38460663631768571,
        0.27357681316527771,     0.16254699001286968,     7.0711074546325303E-002,
        1.3922895156596097E-002, 0.71552743286656784,     0.63932496020254781,
        0.51609290886511228,     0.36710508860770530,     0.21811726835029835,
        9.4885217012862830E-002, 1.8682744348842751E-002, 0.86279303122343209,
        0.77090701909233450,     0.62231208026329454,     0.44266047341954790,
        0.26300886657580119,     0.11441392774676130,     2.2527915615663658E-002,
        0.95264658118522672,     0.85119131654161828,     0.68712130747329714,
        0.48876030678064375,     0.29039930608799031,     0.12632929701966925,
        2.4874032376060777E-002};

    auto data = generateTriangleQuadrature();
    double (*testTrianglePoints)[2] = unsafe_reshape<2>(data.points.data());

    constexpr double Epsilon = 1e-6;
    for (unsigned i = 0; i < seissol::dr::TriangleQuadratureData::Size; ++i) {
      REQUIRE(testTrianglePoints[i][0] == AbsApprox(chiFortran[i]).epsilon(Epsilon));
      REQUIRE(testTrianglePoints[i][1] == AbsApprox(tauFortran[i]).epsilon(Epsilon));
    }
  }

  SUBCASE("StrikeAndDipVectors") {
    VrtxCoords testNormal{-1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0), 1.0 / std::sqrt(3.0)};
    VrtxCoords testStrike{0.0, 0.0, 0.0};
    VrtxCoords testDip{0.0, 0.0, 0.0};
    misc::computeStrikeAndDipVectors(testNormal, testStrike, testDip);

    // compute expected Strike results
    const Eigen::Vector3d e3(0.0, 0.0, -1.0);
    const Eigen::Vector3d normal(testNormal[0], testNormal[1], testNormal[2]);
    Eigen::Vector3d resultStrike = e3.cross(normal).normalized();

    constexpr double Epsilon = 1e-6;
    for (unsigned i = 0; i < 3; ++i) {
      REQUIRE(testStrike[i] == AbsApprox(resultStrike(i)).epsilon(Epsilon));
    }
    // compute expected Dip results
    Eigen::Vector3d resultDip = normal.cross(resultStrike);
    for (unsigned i = 0; i < 3; ++i) {
      REQUIRE(testDip[i] == AbsApprox(resultDip(i)).epsilon(Epsilon));
    }
  }

  SUBCASE("StrikeAndDipVectors of a horizontal fault") {
    // the limit of a fault that strikes along x and dips towards y
    for (const double side : {1.0, -1.0}) {
      VrtxCoords testNormal{0.0, 0.0, side};
      VrtxCoords testStrike{0.0, 0.0, 0.0};
      VrtxCoords testDip{0.0, 0.0, 0.0};
      misc::computeStrikeAndDipVectors(testNormal, testStrike, testDip);
      REQUIRE(testStrike[0] == side);
      REQUIRE(testStrike[1] == 0.0);
      REQUIRE(testStrike[2] == 0.0);
      REQUIRE(testDip[0] == 0.0);
      REQUIRE(testDip[1] == 1.0);
      REQUIRE(testDip[2] == 0.0);
    }
  }

  SUBCASE("XiEtaZeta2chiTau") {
    constexpr double Epsilon = 1e-6;
    double testChiTau[2] = {0.0, 0.0};
    {
      const unsigned face = 0;
      VrtxCoords xiEtaZeta{0.25, 0.1, 0.0};
      transformations::XiEtaZeta2chiTau(face, xiEtaZeta, testChiTau);
      REQUIRE(testChiTau[0] == AbsApprox(0.1).epsilon(Epsilon));
      REQUIRE(testChiTau[1] == AbsApprox(0.25).epsilon(Epsilon));
    }
    {
      const unsigned face = 1;
      VrtxCoords xiEtaZeta{0.1, 0.0, 0.25};
      transformations::XiEtaZeta2chiTau(face, xiEtaZeta, testChiTau);
      REQUIRE(testChiTau[0] == AbsApprox(0.1).epsilon(Epsilon));
      REQUIRE(testChiTau[1] == AbsApprox(0.25).epsilon(Epsilon));
    }
    {
      const unsigned face = 2;
      VrtxCoords xiEtaZeta{0.0, 0.1, 0.25};
      transformations::XiEtaZeta2chiTau(face, xiEtaZeta, testChiTau);
      REQUIRE(testChiTau[0] == AbsApprox(0.25).epsilon(Epsilon));
      REQUIRE(testChiTau[1] == AbsApprox(0.1).epsilon(Epsilon));
    }
    {
      const unsigned face = 3;
      VrtxCoords xiEtaZeta{
          1 / 3.0, 1 / 3.0, 1 / 3.0}; // center of the 4th face (triangle in 3D space)
      transformations::XiEtaZeta2chiTau(face, xiEtaZeta, testChiTau);
      REQUIRE(testChiTau[0] == AbsApprox(1 / 3.0).epsilon(Epsilon));
      REQUIRE(testChiTau[1] == AbsApprox(1 / 3.0).epsilon(Epsilon));
    }
    {
      const unsigned face = 3;
      ExtVrtxCoords xiEtaZeta{0.0, -0.15, 0.15};
      const ExtTriangle fourthFace(
          ExtVrtxCoords{1.0, 0.0, 0.0}, ExtVrtxCoords{0.0, 1.0, 0.0}, ExtVrtxCoords{0.0, 0.0, 1.0});
      VrtxCoords normalDirection{1.0, 1.0, 1.0};
      projectPointToFace(xiEtaZeta, fourthFace, normalDirection);

      transformations::XiEtaZeta2chiTau(face, xiEtaZeta.coords, testChiTau);
      REQUIRE(testChiTau[0] == AbsApprox(xiEtaZeta[Eta]).epsilon(Epsilon));
      REQUIRE(testChiTau[1] == AbsApprox(xiEtaZeta[Zeta]).epsilon(Epsilon));
    }
  }

  SUBCASE("BasisFunctions") {

    VrtxCoords point{0.25, 0.25, 0.0};

    // placing two elements in such a way that basis functions on both sides end up being the same
    const VrtxCoords plusElementCoords[4]{
        {2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, 2.0}};

    const VrtxCoords minusElementCoords[4]{
        {2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0}, {0.0, 0.0, -2.0}};

    const VrtxCoords* plusElementCoordsPtr[4]{
        &plusElementCoords[0], &plusElementCoords[1], &plusElementCoords[2], &plusElementCoords[3]};

    const VrtxCoords* minusElementCoordsPtr[4]{&minusElementCoords[0],
                                               &minusElementCoords[1],
                                               &minusElementCoords[2],
                                               &minusElementCoords[3]};

    auto basisFunctions =
        getPlusMinusBasisFunctions(point, plusElementCoordsPtr, minusElementCoordsPtr);

    constexpr double Epsilon = 1e-6;
    for (unsigned i = 0; i < basisFunctions.plusSide.size(); ++i) {
      REQUIRE(basisFunctions.plusSide[i] ==
              AbsApprox(basisFunctions.minusSide[i]).epsilon(Epsilon));
    }
  }

  SUBCASE("IsElementInside") {

    Eigen::Vector3d points[3] = {{0.25, 0.25, 0.25}, {0.5, 0.5, 0.5}, {0.75, 0.75, 0.1}};
    const unsigned numPoints = 3;
    short contained[3] = {0, 0, 0};
    std::size_t meshId[3] = {std::numeric_limits<std::size_t>::max(),
                             std::numeric_limits<std::size_t>::max(),
                             std::numeric_limits<std::size_t>::max()};

    std::vector<Vertex> vertices;
    vertices.push_back({{0.0, 0.0, 0.0}, {0}});
    vertices.push_back({{1.0, 0.0, 0.0}, {0, 1}});
    vertices.push_back({{0.0, 1.0, 0.0}, {0, 1}});
    vertices.push_back({{0.0, 0.0, 1.0}, {0}});
    vertices.push_back({{1.0, 1.0, 0.0}, {1}});
    vertices.push_back({{1.0, 1.0, 1.0}, {1}});

    std::vector<Element> elements;
    Element e1{};
    e1.localId = 0;
    e1.vertices[0] = 0;
    e1.vertices[1] = 1;
    e1.vertices[2] = 2;
    e1.vertices[3] = 3;
    elements.push_back(e1);

    Element e2{};
    e2.localId = 1;
    e2.vertices[0] = 1;
    e2.vertices[1] = 4;
    e2.vertices[2] = 2;
    e2.vertices[3] = 5;
    elements.push_back(e2);

    initializer::findMeshIds(points, vertices, elements, numPoints, contained, meshId);

    REQUIRE(contained[0] == 1);
    REQUIRE(contained[1] == 0);
    REQUIRE(contained[2] == 1);

    REQUIRE(meshId[0] == 0);
    REQUIRE(meshId[1] == std::numeric_limits<std::size_t>::max());
    REQUIRE(meshId[2] == 1);
  }
}

// The point that a receiver takes is the nearest one in space, whichever way the vertices of its
// cell are numbered. (The points of the Stroud rule themselves follow the numbering.)
TEST_CASE("A fault receiver takes the nearest point of the rule in space") {
  using seissol::dr::assignNearestGaussianPoints;
  // the face is that of the first three; it is stretched, so that the reference face is not similar
  const std::array<Eigen::Vector3d, 4> corners{Eigen::Vector3d(0, 0, 0),
                                               Eigen::Vector3d(4, 0, 0),
                                               Eigen::Vector3d(1, 1, 0),
                                               Eigen::Vector3d(1, 0.5, 2)};
  std::vector<Vertex> vertices(4);
  for (std::size_t i = 0; i < vertices.size(); ++i) {
    std::copy_n(corners[i].data(), 3, vertices[i].coords);
  }
  auto quadratureData = seissol::dr::generateTriangleQuadrature();
  const double (*rule)[2] = unsafe_reshape<2>(quadratureData.points.data());

  std::array<int, 4> numbering{0, 1, 2, 3};
  int numberings = 0;
  do {
    const auto corner = [&](int i) { return corners[numbering[i]]; };
    if ((corner(1) - corner(0)).cross(corner(2) - corner(0)).dot(corner(3) - corner(0)) < 0) {
      continue; // the cells of a mesh have a positive orientation
    }
    ++numberings;
    std::vector<Element> elements(1);
    std::copy(numbering.begin(), numbering.end(), elements[0].vertices);
    // the side without the last corner
    int side = -1;
    for (int candidate = 0; candidate < 4; ++candidate) {
      const auto* on = MeshTools::FACE2NODES[candidate];
      if (std::none_of(on, on + 3, [&](int node) { return numbering[node] == 3; })) {
        side = candidate;
      }
    }
    REQUIRE(side >= 0);

    seissol::dr::ReceiverPoints receivers;
    for (const auto& [a, b] : std::vector<std::pair<double, double>>{
             {0.2, 0.1}, {0.6, 0.3}, {0.05, 0.9}, {0.4, 0.4}, {0.8, 0.05}}) {
      const Eigen::Vector3d position =
          corners[0] + a * (corners[1] - corners[0]) + b * (corners[2] - corners[0]);
      const auto reference =
          transformations::tetrahedronGlobalToReference(vertices[numbering[0]].coords,
                                                        vertices[numbering[1]].coords,
                                                        vertices[numbering[2]].coords,
                                                        vertices[numbering[3]].coords,
                                                        position);
      seissol::dr::ReceiverPoint receiver{};
      receiver.elementIndex = 0;
      receiver.localFaceSideId = side;
      std::copy_n(position.data(), 3, receiver.global.coords);
      std::copy_n(reference.data(), 3, receiver.reference.coords);
      receivers.push_back(receiver);
    }
    assignNearestGaussianPoints(receivers, elements, vertices);

    for (const auto& receiver : receivers) {
      const auto distance = [&](std::size_t index) {
        double reference[3]{};
        transformations::chiTau2XiEtaZeta(side, rule[index], reference);
        double position[3]{};
        transformations::tetrahedronReferenceToGlobal(vertices[numbering[0]].coords,
                                                      vertices[numbering[1]].coords,
                                                      vertices[numbering[2]].coords,
                                                      vertices[numbering[3]].coords,
                                                      reference,
                                                      position);
        return std::hypot(position[0] - receiver.global.coords[0],
                          position[1] - receiver.global.coords[1],
                          position[2] - receiver.global.coords[2]);
      };
      REQUIRE(receiver.nearestGpIndex >= 0);
      const double taken = distance(receiver.nearestGpIndex);
      for (std::size_t index = 0; index < seissol::dr::TriangleQuadratureData::Size; ++index) {
        CHECK(taken <= distance(index) + 1e-5);
      }
    }
  } while (std::next_permutation(numbering.begin(), numbering.end()));
  CHECK(numberings == 12);
}

TEST_CASE("The closest point inside the Stroud rule") {
  using seissol::dr::getClosestInternalStroudGp;

  SUBCASE("Points inside stay") { CHECK(getClosestInternalStroudGp(14, 4) == 14); }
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
} // namespace seissol::unit_test
