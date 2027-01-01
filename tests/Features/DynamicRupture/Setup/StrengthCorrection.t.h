// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTION_T_H_
#define SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTION_T_H_

// The normal stress that the strength leaves out, for the cells around one face.

#include <doctest.h>

#include "Core/Common/CompactOptional.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/BoxMesh.h"
#include "Core/Geometry/MeshTools.h"
#include "Core/Numerical/Quadrature.h"
#include "FaultedBox.h"
#include "Features/DynamicRupture/Setup/FacePatch.h"
#include "Features/DynamicRupture/Setup/StrengthCorrection.h"
#include "Features/DynamicRupture/Setup/WeakSymmetryMatrices.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryFields.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "GeneratedCode/init.h"
#include "TestConfigs.h"

#include <Eigen/Cholesky>
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/LU>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace strengthcorrectionmatrix {

template <typename Cfg>
struct IsCorrectable
    : std::bool_constant<LTSWeakSymmetry::Available<Cfg> &&
                         Cfg::ConvergenceOrder >= dr::StrengthCorrection::MinOrder> {};
/// The configurations built into the executable with such a correction.
using Configs = ConfigsWhere<IsCorrectable>;

/// Whether `Cfg` is the first one of `Cfgs` that has such a correction and the order of `Cfg`.
template <typename Cfg, typename... Cfgs>
constexpr bool isFirstOfItsOrder() {
  bool isFound = false;
  bool isFirst = false;
  const auto check = [&]<typename Other>(std::type_identity<Other>) {
    if (!isFound && IsCorrectable<Other>::value &&
        Other::ConvergenceOrder == Cfg::ConvergenceOrder) {
      isFound = true;
      isFirst = std::is_same_v<Cfg, Other>;
    }
  };
  (check(std::type_identity<Cfgs>()), ...);
  return isFirst;
}

/// One configuration of each order: the matrices depend on nothing else of it, and take long at
/// high orders if the code is not optimized.
template <typename Cfg>
struct HasOwnOrder : std::bool_constant<isFirstOfItsOrder<Cfg, SEISSOL_CONFIG_TYPES>()> {};
using Orders = ConfigsWhere<HasOwnOrder>;

constexpr double PoissonsRatio = 0.3;

template <typename Cfg>
dr::StrengthCorrection::Fields fieldsOf() {
  namespace init = weakSymmetryFields::init;
  return {.order = Cfg::ConvergenceOrder,
          .within = dr::weaksymmetry::tableOfSides<init::within<Cfg>>(),
          .above = dr::weaksymmetry::tableOfSides<init::above<Cfg>>()};
}

/// The corners of a side of a cell as columns.
inline Eigen::Matrix3d cornersOfSide(const dr::PatchCell& cell, std::size_t side) {
  Eigen::Matrix3d corners;
  for (Eigen::Index i = 0; i < corners.cols(); ++i) {
    corners.col(i) = cell.corners.col(MeshTools::FACE2NODES[side][i]);
  }
  return corners;
}

/// The outward normal of a side, as long as twice its area.
inline Eigen::Vector3d normalOf(const dr::PatchCell& cell, std::size_t side) {
  const auto corners = cornersOfSide(cell, side);
  return (corners.col(1) - corners.col(0)).cross(corners.col(2) - corners.col(0));
}

/// The cells of `patch` at the places `order`, in this order, and no others; the first one has its
/// side `side` at the face.
inline dr::FacePatch
    reordered(const dr::FacePatch& patch, const std::vector<std::size_t>& order, std::size_t side) {
  std::vector<OptionalSize> places(patch.cells.size());
  for (std::size_t i = 0; i < order.size(); ++i) {
    places[order[i]] = i;
  }
  dr::FacePatch result{.cells = {}, .side = side};
  for (const auto place : order) {
    auto cell = patch.cells[place];
    for (auto& neighbor : cell.neighbors) {
      if (neighbor.hasValue()) {
        neighbor = places[neighbor.value()];
      }
    }
    result.cells.push_back(cell);
  }
  return result;
}

/// The cells around a face of a plane fault, no two of which are alike; for the sake of time, only
/// those that have an edge in common with it. The size of the face is the unit of length.
inline dr::FacePatch somePatch() {
  const FaultedBox box(
      geometry::BoxMeshSpec{.cubes = {3, 2, 3},
                            .origin = {0, 0, 0},
                            .extent = {3, 2, 3},
                            .periodic = {false, false, false},
                            .group = {}},
      [](const Eigen::Vector3d& center) { return std::abs(center(1) - 1) < 1e-9; },
      [](const Eigen::Vector3d& vertex) {
        const Eigen::Array3d at = vertex.array() * Eigen::Array3d(1.7, 2.9, 2.3);
        Eigen::Vector3d moved =
            vertex + 0.12 * Eigen::Vector3d(std::sin(at.sum()), 0, std::cos(at(0) - 2 * at(1)));
        // (the fault stays plane)
        moved(1) += 0.12 * std::abs(vertex(1) - 1) * std::cos(at.sum() + 1);
        return moved;
      },
      {10, 20, 10});

  const dr::FacePatches patches(box);
  // the one in the middle of the fault
  std::size_t middle = 0;
  double nearest = std::numeric_limits<double>::max();
  for (std::size_t face = 0; face < box.getFault().size(); ++face) {
    const auto patch = patches.of(face);
    const Eigen::Vector3d center = cornersOfSide(patch.cells[0], patch.side).rowwise().mean();
    const double distance = (center - Eigen::Vector3d(1.5, 1, 1.5)).norm();
    if (distance < nearest) {
      nearest = distance;
      middle = face;
    }
  }

  auto patch = patches.of(middle);
  std::vector<std::size_t> ofFace;
  for (const auto node : MeshTools::FACE2NODES[patch.side]) {
    ofFace.push_back(patch.cells[0].vertices[node]);
  }
  std::vector<std::size_t> atEdges;
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    const auto common = std::ranges::count_if(patch.cells[place].vertices, [&](std::size_t vertex) {
      return std::ranges::find(ofFace, vertex) != ofFace.end();
    });
    if (common >= 2) {
      atEdges.push_back(place);
    }
  }
  patch = reordered(patch, atEdges, patch.side);
  const double size = std::sqrt(normalOf(patch.cells[0], patch.side).norm());
  for (auto& cell : patch.cells) {
    cell.corners /= size;
  }
  return patch;
}

/// The cells on the plus side of the fault, and their mirror images on the other side.
inline dr::FacePatch mirrored(const dr::FacePatch& patch) {
  const Eigen::Vector3d normal = normalOf(patch.cells[0], patch.side).normalized();
  const Eigen::Vector3d onFault = cornersOfSide(patch.cells[0], patch.side).col(0);
  std::vector<std::size_t> onPlusSide;
  for (std::size_t place = 0; place < patch.cells.size(); ++place) {
    if (normal.dot(patch.cells[place].corners.rowwise().mean() - onFault) < 0) {
      onPlusSide.push_back(place);
    }
  }
  auto result = reordered(patch, onPlusSide, patch.side);
  const auto count = result.cells.size();

  // An image has the corners 2 and 3, and hence the sides 0 and 1, in exchange for each other: so
  // all sides keep their outward normals and the order of their corners.
  constexpr std::array<std::int8_t, Cell::NumFaces> ImageOfSide{1, 0, 2, 3};
  constexpr std::array<std::size_t, Cell::NumVertices> ImageOfCorner{0, 1, 3, 2};
  const auto vertexCount = std::size_t{1} << 20;
  for (std::size_t place = 0; place < count; ++place) {
    auto& cell = result.cells[place];
    dr::PatchCell image;
    for (std::size_t i = 0; i < Cell::NumVertices; ++i) {
      const auto corner = ImageOfCorner[i];
      const Eigen::Vector3d position = cell.corners.col(corner);
      const double height = normal.dot(position - onFault);
      image.corners.col(i) = position - 2 * height * normal;
      image.vertices[i] = cell.vertices[corner] + (std::abs(height) < 1e-9 ? 0 : vertexCount);
    }
    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      const auto sideOfImage = ImageOfSide[side];
      image.onFault[sideOfImage] = cell.onFault[side];
      if (cell.onFault[side]) {
        cell.neighbors[side] = count + place;
        cell.neighborSides[side] = sideOfImage;
        image.neighbors[sideOfImage] = place;
        image.neighborSides[sideOfImage] = static_cast<std::int8_t>(side);
      } else if (cell.neighbors[side].hasValue()) {
        image.neighbors[sideOfImage] = count + cell.neighbors[side].value();
        image.neighborSides[sideOfImage] = ImageOfSide[cell.neighborSides[side]];
      }
    }
    if (cell.sideOfFields.has_value()) {
      image.sideOfFields = static_cast<std::uint8_t>(ImageOfSide[cell.sideOfFields.value()]);
    }
    result.cells.push_back(image);
  }
  return result;
}

/// The matrix of a patch, which has to have one.
inline Eigen::MatrixXd matrixOf(const dr::StrengthCorrection& correction,
                                const dr::FacePatch& patch) {
  const auto matrix = correction.matrix(patch, PoissonsRatio);
  REQUIRE(matrix.has_value());
  return matrix.value_or(Eigen::MatrixXd());
}

/// How much normal stress there is for the amplitudes of a cell whose fields have the energy one:
/// the norm of `matrix` in an orthonormal basis of the fields, whatever basis they have.
template <typename Cfg>
double sizeForUnitEnergy(const Eigen::MatrixXd& matrix, const dr::PatchCell& cell) {
  dr::Matrix6 compliance = Eigen::Vector<double, 6>(1, 1, 1, 2, 2, 2).asDiagonal();
  compliance.topLeftCorner<3, 3>().array() -= PoissonsRatio / (1 + PoissonsRatio);
  compliance /= 2;
  Eigen::Matrix3d jacobian = cell.corners.rightCols<3>();
  jacobian.colwise() -= cell.corners.col(0);
  const auto fields = fieldsOf<Cfg>();
  const Eigen::MatrixXd energy =
      std::abs(jacobian.determinant()) *
      dr::energyOfFields(fields.above[cell.sideOfFields.value()], jacobian, compliance, 1);
  return std::sqrt((matrix * energy.llt().solve(matrix.transpose())).trace());
}

/// sizeForUnitEnergy() for both cells at the face of somePatch(), by the order of the scheme, as an
/// independent program in Python gives it.
inline const std::map<std::size_t, std::array<double, 2>> Sizes{
    {3, {8.163637831e+00, 8.767406983e+00}},
    {4, {9.208005490e+00, 9.493903724e+00}},
    {5, {1.154557153e+01, 1.222659840e+01}},
    {6, {1.485588495e+01, 1.580958754e+01}},
    {7, {1.811266629e+01, 1.943177683e+01}},
    {8, {2.145600237e+01, 2.305795758e+01}},
};

} // namespace strengthcorrectionmatrix

TEST_CASE_TEMPLATE_DEFINE("The normal stress that the strength leaves out" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthCorrectionMatrix) {
  using namespace strengthcorrectionmatrix;
  const dr::StrengthCorrection correction(fieldsOf<Cfg>());
  const auto patch = somePatch();
  const auto minusCell = patch.cells[0].neighbors[patch.side].value();
  const std::size_t minusSide = static_cast<std::uint8_t>(patch.cells[0].neighborSides[patch.side]);

  // (only once for all subcases)
  static const auto Matrix = matrixOf(correction, patch);
  const auto& matrix = Matrix;
  constexpr auto Order = static_cast<Eigen::Index>(Cfg::ConvergenceOrder);
  const auto fieldCount = matrix.cols() / 2;
  REQUIRE(matrix.rows() == Order * (Order + 1) / 2);
  REQUIRE(matrix.cols() == 2 * weakSymmetryFields::tensor::solve<Cfg>::Shape[0]);
  const double size = matrix.norm();
  const auto differenceTo = [&](const Eigen::MatrixXd& other) {
    return (other - matrix).norm() / size;
  };
  constexpr double Tolerance = 1e-7;

  // the mean normal stress of the face stays
  CHECK(matrix.row(0).norm() == 0);

  const auto known = Sizes.find(Cfg::ConvergenceOrder);
  const double ofPlus = sizeForUnitEnergy<Cfg>(matrix.leftCols(fieldCount), patch.cells[0]);
  const double ofMinus =
      sizeForUnitEnergy<Cfg>(matrix.rightCols(fieldCount), patch.cells[minusCell]);
  CAPTURE(ofPlus);
  CAPTURE(ofMinus);
  if (known != Sizes.end()) {
    CHECK(ofPlus == doctest::Approx(known->second[0]).epsilon(Tolerance));
    CHECK(ofMinus == doctest::Approx(known->second[1]).epsilon(Tolerance));
  }

  SUBCASE("is the same for cells of another size, and turned") {
    auto turned = patch;
    const Eigen::Matrix3d turn =
        Eigen::AngleAxisd(0.8, Eigen::Vector3d(1, -2, 0.5).normalized()).toRotationMatrix();
    for (auto& cell : turned.cells) {
      cell.corners =
          ((750 * turn * cell.corners).colwise() + Eigen::Vector3d(3e3, -2e3, 1e3)).eval();
    }
    const auto other = matrixOf(correction, turned);
    CHECK(differenceTo(other) < Tolerance);
  }

  SUBCASE("is the same from the other side") {
    // also with the other cells in another order
    std::vector<std::size_t> order(patch.cells.size());
    std::iota(order.rbegin(), order.rend(), 0);
    std::erase(order, minusCell);
    order.insert(order.begin(), minusCell);
    const auto other = matrixOf(correction, reordered(patch, order, minusSide));

    // the cells change places, and the coordinates of the face, too
    for (const auto& [x, y] : {std::array{0.0, 0.0}, std::array{1.0, 0.0}, std::array{0.2, 0.7}}) {
      const Eigen::RowVectorXd here = correction.polynomialsAt(Eigen::Vector2d(x, y)) * matrix;
      const Eigen::RowVectorXd there = correction.polynomialsAt(Eigen::Vector2d(y, x)) * other;
      CHECK((here.head(fieldCount) - there.tail(fieldCount)).norm() < Tolerance * size);
      CHECK((here.tail(fieldCount) - there.head(fieldCount)).norm() < Tolerance * size);
    }
  }

  SUBCASE("is zero if the cells on both sides mirror each other") {
    // no slip has a normal stress then
    const auto other = matrixOf(correction, mirrored(patch));
    CHECK(other.norm() < Tolerance * size);
  }

  SUBCASE("has nothing for a cell without fields at the face") {
    auto without = patch;
    without.cells[minusCell].sideOfFields.reset();
    const auto other = matrixOf(correction, without);
    CHECK(other.leftCols(fieldCount).norm() > 0.1 * size);
    CHECK(other.rightCols(fieldCount).norm() == 0);
  }

  SUBCASE("does not exist for cells without a volume") {
    auto flat = patch;
    flat.cells[minusCell].corners.setZero();
    CHECK_FALSE(correction.matrix(flat, PoissonsRatio).has_value());
  }
}

TEST_CASE_TEMPLATE_DEFINE("The polynomials of the normal stress that the strength leaves out" *
                              doctest::test_suite("dynamicrupture"),
                          Cfg,
                          StrengthCorrectionPolynomials) {
  const dr::StrengthCorrection correction(strengthcorrectionmatrix::fieldsOf<Cfg>());
  const auto [points, weights] = quadrature::simplexRule<2>(Cfg::ConvergenceOrder + 1);
  constexpr auto Order = static_cast<Eigen::Index>(Cfg::ConvergenceOrder);
  constexpr Eigen::Index Count = Order * (Order + 1) / 2;
  Eigen::MatrixXd products = Eigen::MatrixXd::Zero(Count, Count);
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto values = correction.polynomialsAt(Eigen::Vector2d(points[i][0], points[i][1]));
    products += weights[i] * values.transpose() * values;
  }
  CHECK((products - Eigen::MatrixXd::Identity(Count, Count)).norm() < 1e-10);
}

TEST_CASE_TEMPLATE_APPLY(StrengthCorrectionMatrix, strengthcorrectionmatrix::Orders);
TEST_CASE_TEMPLATE_APPLY(StrengthCorrectionPolynomials, strengthcorrectionmatrix::Configs);

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTION_T_H_
