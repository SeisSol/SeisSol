// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Geometry/MockReader.h"
#include "Core/Geometry/PointMapper.h"
#include "Core/Numerical/BasisFunction.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/OutputAux.h"
#include "TestHelper.h"

#include <Eigen/Dense>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>

namespace seissol::unit_test {

using namespace seissol;
using namespace seissol::dr;

TEST_CASE("DR Geometry" * doctest::test_suite("dynamicrupture")) {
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
    CoordinateT targetPoint{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0};

    // 4th face
    const ExtTriangle face(
        CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 1.0, 0.0}, CoordinateT{0.0, 0.0, 1.0});

    constexpr double Epsilon = 1e-6;
    {
      CoordinateT testPoint{0.0, 0.0, 0.0};
      const CoordinateT normalDirection{1.0, 1.0, 1.0};

      projectPointToFace(testPoint, face, normalDirection);

      CHECK(testPoint[X] == AbsApprox(targetPoint[X]).epsilon(Epsilon));
      CHECK(testPoint[Y] == AbsApprox(targetPoint[Y]).epsilon(Epsilon));
      CHECK(testPoint[Z] == AbsApprox(targetPoint[Z]).epsilon(Epsilon));
    }
    {
      CoordinateT testPoint{1.0, 1.0, 1.0};
      const CoordinateT normalDirection{-1.0, -1.0, -1.0};

      projectPointToFace(testPoint, face, normalDirection);

      CHECK(testPoint[X] == AbsApprox(targetPoint[X]).epsilon(Epsilon));
      CHECK(testPoint[Y] == AbsApprox(targetPoint[Y]).epsilon(Epsilon));
      CHECK(testPoint[Z] == AbsApprox(targetPoint[Z]).epsilon(Epsilon));
    }
  }

  SUBCASE("ClosestPoint") {
    double targetPoint[2] = {-0.25, -0.25};
    double facePoints[4][2] = {{1.0, 1.0}, {-1.0, 1.0}, {-1.0, -1.0}, {1.0, -1.0}};

    auto [testPointId, testDistance] = getNearestFacePoint(targetPoint, facePoints, 4);

    constexpr double Epsilon = 1e-6;
    CHECK(testPointId == 2);
    CHECK(testDistance == AbsApprox(std::sqrt(2 * 0.75 * 0.75)).epsilon(Epsilon));
  }

  SUBCASE("MiddlePoint") {
    const CoordinateT point1{1.0, 2.0, 3.0};
    const CoordinateT point2{-3.0, -2.0, -1.0};

    auto testMiddle = getMidPoint(point1, point2);

    constexpr double Epsilon = 1e-6;
    CHECK(testMiddle[0] == AbsApprox(-1.0).epsilon(Epsilon));
    CHECK(testMiddle[1] == AbsApprox(0.0).epsilon(Epsilon));
    CHECK(testMiddle[2] == AbsApprox(1.0).epsilon(Epsilon));
  }

  SUBCASE("MidTrianglePoint") {
    const CoordinateT point1{0.5, 0.0, 2.0};
    const CoordinateT point2{-0.5, 0.0, 3.0};
    const CoordinateT point3{3.0, 1.0, -2.0};
    const ExtTriangle triangle(point1, point2, point3);

    auto testMiddle = getMidPointTriangle(triangle);

    constexpr double Epsilon = 1e-6;
    CHECK(testMiddle[X] == AbsApprox(1.0).epsilon(Epsilon));
    CHECK(testMiddle[Y] == AbsApprox(1 / 3.0).epsilon(Epsilon));
    CHECK(testMiddle[Z] == AbsApprox(1.0).epsilon(Epsilon));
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

    // the reference is the Stroud rule with 7 x 7 points; it is checked in every configuration of
    // order 6, if the faults of the executable use that rule
    constexpr std::size_t ReferenceSize = 49;
    forEachConfig([&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (seissol::DRQuadRule == DRQuadRuleType::Stroud &&
                    TriangleQuadratureData<Cfg>::Size == ReferenceSize) {
        const auto config = configName(Cfg::Value);
        CAPTURE(config);
        auto data = generateTriangleQuadrature<Cfg>();
        double (*testTrianglePoints)[2] = unsafeReshape<2>(data.points.data());

        constexpr double Epsilon = 1e-6;
        for (unsigned i = 0; i < TriangleQuadratureData<Cfg>::Size; ++i) {
          CHECK(testTrianglePoints[i][0] == AbsApprox(chiFortran[i]).epsilon(Epsilon));
          CHECK(testTrianglePoints[i][1] == AbsApprox(tauFortran[i]).epsilon(Epsilon));
        }
      }
    });
  }

  SUBCASE("The quadrature of a fault face integrates the products of two face basis functions") {
    // exactly up to the degree of such a product, whichever rule the faults use: the monomials
    // x^a y^b on the reference triangle integrate to a! b! / (a + b + 2)!
    forEachConfig([&](auto cfg) {
      using Cfg = decltype(cfg);
      const auto config = configName(Cfg::Value);
      CAPTURE(config);
      const auto data = generateTriangleQuadrature<Cfg>();
      // the points and weights are stored in the precision of the configuration
      const double epsilon = Cfg::Precision == RealType::F64 ? 1e-12 : 1e-6;
      const auto factorial = [](std::size_t n) {
        double result = 1;
        for (std::size_t i = 2; i <= n; ++i) {
          result *= static_cast<double>(i);
        }
        return result;
      };
      const auto degree = 2 * (Cfg::ConvergenceOrder - 1);
      for (std::size_t total = 0; total <= degree; ++total) {
        for (std::size_t a = 0; a <= total; ++a) {
          const auto b = total - a;
          double integral = 0;
          for (std::size_t i = 0; i < TriangleQuadratureData<Cfg>::Size; ++i) {
            integral += data.weights[i] * std::pow(data.points[2 * i], static_cast<double>(a)) *
                        std::pow(data.points[2 * i + 1], static_cast<double>(b));
          }
          const auto exact = factorial(a) * factorial(b) / factorial(a + b + 2);
          CAPTURE(a);
          CAPTURE(b);
          CHECK(integral == AbsApprox(exact).epsilon(epsilon));
        }
      }
    });
  }

  SUBCASE("StrikeAndDipVectors") {
    const CoordinateT testNormal{
        -std::numbers::inv_sqrt3, std::numbers::inv_sqrt3, std::numbers::inv_sqrt3};
    CoordinateT testStrike{0.0, 0.0, 0.0};
    CoordinateT testDip{0.0, 0.0, 0.0};
    misc::computeStrikeAndDipVectors(testNormal, testStrike, testDip);

    // compute expected Strike results
    const Eigen::Vector3d e3(0.0, 0.0, -1.0);
    const Eigen::Vector3d normal(testNormal[0], testNormal[1], testNormal[2]);
    Eigen::Vector3d resultStrike = e3.cross(normal).normalized();

    constexpr double Epsilon = 1e-6;
    for (unsigned i = 0; i < 3; ++i) {
      CHECK(testStrike[i] == AbsApprox(resultStrike(i)).epsilon(Epsilon));
    }
    // compute expected Dip results
    Eigen::Vector3d resultDip = normal.cross(resultStrike);
    for (unsigned i = 0; i < 3; ++i) {
      CHECK(testDip[i] == AbsApprox(resultDip(i)).epsilon(Epsilon));
    }
  }

  SUBCASE("CellToFace") {
    constexpr double Epsilon = 1e-6;
    std::array<double, 2> testChiTau = {0.0, 0.0};
    const auto toArray = [](const geometry::ReferenceFaceMap::FaceVectorT& v) {
      return std::array<double, 2>{v(0), v(1)};
    };
    {
      const unsigned face = 0;
      const CoordinateT xiEtaZeta{0.25, 0.1, 0.0};
      testChiTau = toArray(geometry::ReferenceFaceMap(face).cellToFace(
          geometry::CellTransform::VectorEigenT(xiEtaZeta.data())));
      CHECK(testChiTau[0] == AbsApprox(0.1).epsilon(Epsilon));
      CHECK(testChiTau[1] == AbsApprox(0.25).epsilon(Epsilon));
    }
    {
      const unsigned face = 1;
      const CoordinateT xiEtaZeta{0.1, 0.0, 0.25};
      testChiTau = toArray(geometry::ReferenceFaceMap(face).cellToFace(
          geometry::CellTransform::VectorEigenT(xiEtaZeta.data())));
      CHECK(testChiTau[0] == AbsApprox(0.1).epsilon(Epsilon));
      CHECK(testChiTau[1] == AbsApprox(0.25).epsilon(Epsilon));
    }
    {
      const unsigned face = 2;
      const CoordinateT xiEtaZeta{0.0, 0.1, 0.25};
      testChiTau = toArray(geometry::ReferenceFaceMap(face).cellToFace(
          geometry::CellTransform::VectorEigenT(xiEtaZeta.data())));
      CHECK(testChiTau[0] == AbsApprox(0.25).epsilon(Epsilon));
      CHECK(testChiTau[1] == AbsApprox(0.1).epsilon(Epsilon));
    }
    {
      const unsigned face = 3;
      const CoordinateT xiEtaZeta{
          1 / 3.0, 1 / 3.0, 1 / 3.0}; // center of the 4th face (triangle in 3D space)
      testChiTau = toArray(geometry::ReferenceFaceMap(face).cellToFace(
          geometry::CellTransform::VectorEigenT(xiEtaZeta.data())));
      CHECK(testChiTau[0] == AbsApprox(1 / 3.0).epsilon(Epsilon));
      CHECK(testChiTau[1] == AbsApprox(1 / 3.0).epsilon(Epsilon));
    }
    {
      const unsigned face = 3;
      CoordinateT xiEtaZeta{0.0, -0.15, 0.15};
      const ExtTriangle fourthFace(
          CoordinateT{1.0, 0.0, 0.0}, CoordinateT{0.0, 1.0, 0.0}, CoordinateT{0.0, 0.0, 1.0});
      const CoordinateT normalDirection{1.0, 1.0, 1.0};
      projectPointToFace(xiEtaZeta, fourthFace, normalDirection);

      testChiTau = toArray(geometry::ReferenceFaceMap(face).cellToFace(
          geometry::CellTransform::VectorEigenT(xiEtaZeta.data())));
      CHECK(testChiTau[0] == AbsApprox(xiEtaZeta[Eta]).epsilon(Epsilon));
      CHECK(testChiTau[1] == AbsApprox(xiEtaZeta[Zeta]).epsilon(Epsilon));
    }
  }

  SUBCASE("BasisFunctions") {

    const CoordinateT point{0.25, 0.25, 0.0};

    // placing two elements in such a way that basis functions on both sides end up being the same
    const auto plusElementCoords = std::array<CoordinateT, 4>{CoordinateT{2.0, 0.0, 0.0},
                                                              CoordinateT{0.0, 2.0, 0.0},
                                                              CoordinateT{0.0, 0.0, 0.0},
                                                              CoordinateT{0.0, 0.0, 2.0}};

    const auto minusElementCoords = std::array<CoordinateT, 4>{CoordinateT{2.0, 0.0, 0.0},
                                                               CoordinateT{0.0, 2.0, 0.0},
                                                               CoordinateT{0.0, 0.0, 0.0},
                                                               CoordinateT{0.0, 0.0, -2.0}};

    const auto plusTransform = geometry::AffineTransform(plusElementCoords);

    const auto minusTransform = geometry::AffineTransform(minusElementCoords);

    forEachConfig([&](auto cfg) {
      using Cfg = decltype(cfg);
      const auto config = configName(Cfg::Value);
      CAPTURE(config);
      auto basisFunctions = getPlusMinusBasisFunctions<Cfg>(point, plusTransform, minusTransform);

      constexpr double Epsilon = 1e-6;
      for (unsigned i = 0; i < basisFunctions.plusSide.size(); ++i) {
        CHECK(basisFunctions.plusSide[i] ==
              AbsApprox(basisFunctions.minusSide[i]).epsilon(Epsilon));
      }
    });
  }

  SUBCASE("IsElementInside") {

    Eigen::Vector3d points[3] = {{0.25, 0.25, 0.25}, {0.5, 0.5, 0.5}, {0.75, 0.75, 0.1}};
    const unsigned numPoints = 3;
    std::size_t meshId[3] = {std::numeric_limits<std::size_t>::max(),
                             std::numeric_limits<std::size_t>::max(),
                             std::numeric_limits<std::size_t>::max()};

    std::vector<Vertex> vertices;
    vertices.push_back({.coords = {0.0, 0.0, 0.0}, .elements = {0}});
    vertices.push_back({.coords = {1.0, 0.0, 0.0}, .elements = {0, 1}});
    vertices.push_back({.coords = {0.0, 1.0, 0.0}, .elements = {0, 1}});
    vertices.push_back({.coords = {0.0, 0.0, 1.0}, .elements = {0}});
    vertices.push_back({.coords = {1.0, 1.0, 0.0}, .elements = {1}});
    vertices.push_back({.coords = {1.0, 1.0, 1.0}, .elements = {1}});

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

    const MockReader mesh(vertices, elements);

    const auto contained = initializer::findUniqueMeshIds(points, mesh, numPoints, meshId);

    CHECK(contained[0]);
    CHECK_FALSE(contained[1]);
    CHECK(contained[2]);

    CHECK(meshId[0] == 0);
    CHECK(meshId[1] == std::numeric_limits<std::size_t>::max());
    CHECK(meshId[2] == 1);
  }
}
} // namespace seissol::unit_test
