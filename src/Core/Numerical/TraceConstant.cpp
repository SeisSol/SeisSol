// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "TraceConstant.h"

#include "Core/Numerical/Functions.h"
#include "Core/Numerical/Quadrature.h"

#include <Eigen/Core>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <functional>
#include <map>
#include <mutex>

namespace seissol::numerical {

namespace {

/// The Dubiner functions at a point of the reference tetrahedron. They span the polynomials of the
/// order as the basis of the build does, and they are orthogonal, which that one need not be.
Eigen::VectorXd basisAt(std::size_t order, const std::array<double, 3>& point) {
  Eigen::VectorXd values(static_cast<Eigen::Index>(order * (order + 1) * (order + 2) / 6));
  Eigen::Index index = 0;
  for (unsigned degree = 0; degree < order; ++degree) {
    for (unsigned k = 0; k <= degree; ++k) {
      for (unsigned j = 0; j <= degree - k; ++j) {
        values(index++) = functions::dubinerP<3>({degree - j - k, j, k}, point);
      }
    }
  }
  return values;
}

/// The products of the basis functions, integrated over each face of a tetrahedron with the height
/// 1 above it and divided by its volume, for a basis that is orthonormal in the mean over it.
std::array<Eigen::MatrixXd, 4> faceMasses(std::size_t order) {
  const auto size = static_cast<Eigen::Index>(order * (order + 1) * (order + 2) / 6);

  // the basis is orthogonal, so only its norms are needed
  Eigen::VectorXd norms = Eigen::VectorXd::Zero(size);
  const auto [points, weights] = quadrature::simplexRule<3>(order);
  for (std::size_t i = 0; i < points.size(); ++i) {
    norms += 6 * weights[i] * basisAt(order, points[i]).cwiseAbs2();
  }
  const Eigen::VectorXd scale = norms.cwiseSqrt().cwiseInverse();

  std::array<Eigen::MatrixXd, 4> masses;
  const auto [facePoints, faceWeights] = quadrature::simplexRule<2>(order);
  for (std::size_t face = 0; face < masses.size(); ++face) {
    masses[face] = Eigen::MatrixXd::Zero(size, size);
    for (std::size_t i = 0; i < facePoints.size(); ++i) {
      // the barycentric coordinates of the cell; the one of the opposite vertex is zero
      const std::array<double, 3> onFace{
          1 - facePoints[i][0] - facePoints[i][1], facePoints[i][0], facePoints[i][1]};
      std::array<double, 4> barycentric{};
      for (std::size_t j = 0; j < onFace.size(); ++j) {
        barycentric[j < face ? j : j + 1] = onFace[j];
      }
      const Eigen::VectorXd values =
          basisAt(order, {barycentric[1], barycentric[2], barycentric[3]}).cwiseProduct(scale);
      // the face has 3 / height times the volume; the weights sum up to 1/2
      masses[face] += 3 * 2 * faceWeights[i] * values * values.transpose();
    }
  }
  return masses;
}

/// The trace constant of the tetrahedron with the inverse heights, from the products over its
/// faces.
double largestRatio(const std::array<Eigen::MatrixXd, 4>& masses,
                    const std::array<double, 4>& inverseHeights) {
  Eigen::MatrixXd boundaryMass = inverseHeights[0] * masses[0];
  for (std::size_t face = 1; face < masses.size(); ++face) {
    boundaryMass += inverseHeights[face] * masses[face];
  }
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(boundaryMass, Eigen::EigenvaluesOnly);
  return solver.eigenvalues().maxCoeff();
}

/// The steps of the grid along each coordinate.
constexpr std::size_t Steps = 8;

/// The place of a point of the grid, whose coordinates do not increase, among all of them.
std::size_t indexOf(const std::array<std::size_t, 3>& point) {
  const auto& [i, j, k] = point;
  return i * (i + 1) * (i + 2) / 6 + j * (j + 1) / 2 + k;
}

} // namespace

double TraceConstant::exact(std::size_t convergenceOrder,
                            const std::array<double, 4>& inverseHeights) {
  return largestRatio(faceMasses(convergenceOrder), inverseHeights);
}

TraceConstant::TraceConstant(std::size_t convergenceOrder) {
  const auto masses = faceMasses(convergenceOrder);
  for (std::size_t i = 0; i <= Steps; ++i) {
    for (std::size_t j = 0; j <= i; ++j) {
      for (std::size_t k = 0; k <= j; ++k) {
        const double d = static_cast<double>(k) / 4;
        const double c = static_cast<double>(j - k) / 3 + d;
        const double b = static_cast<double>(i - j) / 2 + c;
        const double a = static_cast<double>(Steps - i) + b;
        assert(values_.size() == indexOf({i, j, k}));
        values_.push_back(largestRatio(masses, {a, b, c, d}) / Steps);
      }
    }
  }
}

const TraceConstant& TraceConstant::ofOrder(std::size_t convergenceOrder) {
  static std::mutex mutex;
  static std::map<std::size_t, TraceConstant> constants;
  const std::scoped_lock lock(mutex);
  return constants.try_emplace(convergenceOrder, convergenceOrder).first->second;
}

double TraceConstant::operator()(std::array<double, 4> inverseHeights) const {
  std::ranges::sort(inverseHeights, std::greater<>());
  const auto& [a, b, c, d] = inverseHeights;
  const double size = a + b + c + d;

  // the point of the grid below the shape, and how far the shape is from it along each axis
  const std::array<double, 3> coordinates{2 * b + c + d, 3 * c + d, 4 * d};
  std::array<std::size_t, 3> point{};
  std::array<double, 3> distance{};
  double previous = Steps;
  for (std::size_t axis = 0; axis < point.size(); ++axis) {
    // the coordinates do not increase but for rounding
    previous = std::min(previous, coordinates[axis] * (Steps / size));
    point[axis] = static_cast<std::size_t>(previous);
    distance[axis] = previous - static_cast<double>(point[axis]);
  }

  // The shape lies in the simplex whose corners are found by one step along each axis, the one with
  // the largest distance first. Of two equal distances, the one of the larger coordinate comes
  // first, so that the coordinates of no corner increase.
  std::array<std::size_t, 3> axes{0, 1, 2};
  std::ranges::stable_sort(axes, std::greater<>(), [&](auto axis) { return distance[axis]; });
  double constant = (1 - distance[axes[0]]) * values_[indexOf(point)];
  for (std::size_t i = 0; i < axes.size(); ++i) {
    ++point[axes[i]];
    const double weight = distance[axes[i]] - (i + 1 < axes.size() ? distance[axes[i + 1]] : 0);
    // without a weight, the corner may lie outside of the grid
    if (weight > 0) {
      constant += weight * values_[indexOf(point)];
    }
  }
  return constant * size;
}

} // namespace seissol::numerical
