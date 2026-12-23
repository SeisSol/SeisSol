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
#include <cstddef>
#include <functional>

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

/// The products of the basis functions, integrated over the boundary of the tetrahedron with the
/// inverse heights and divided by its volume, for a basis that is orthonormal in the mean over it.
Eigen::MatrixXd boundaryMass(std::size_t order, const std::array<double, 4>& inverseHeights) {
  const auto size = static_cast<Eigen::Index>(order * (order + 1) * (order + 2) / 6);

  // the basis is orthogonal, so only its norms are needed
  Eigen::VectorXd norms = Eigen::VectorXd::Zero(size);
  const auto [points, weights] = quadrature::simplexRule<3>(order);
  for (std::size_t i = 0; i < points.size(); ++i) {
    norms += 6 * weights[i] * basisAt(order, points[i]).cwiseAbs2();
  }
  const Eigen::VectorXd scale = norms.cwiseSqrt().cwiseInverse();

  Eigen::MatrixXd mass = Eigen::MatrixXd::Zero(size, size);
  const auto [facePoints, faceWeights] = quadrature::simplexRule<2>(order);
  for (std::size_t face = 0; face < inverseHeights.size(); ++face) {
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
      mass += 3 * inverseHeights[face] * 2 * faceWeights[i] * values * values.transpose();
    }
  }
  return mass;
}

} // namespace

double TraceConstant::exact(std::size_t convergenceOrder,
                            const std::array<double, 4>& inverseHeights) {
  const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> solver(
      boundaryMass(convergenceOrder, inverseHeights), Eigen::EigenvaluesOnly);
  return solver.eigenvalues().maxCoeff();
}

TraceConstant::TraceConstant(std::size_t convergenceOrder)
    : regular_(exact(convergenceOrder, {1. / 4, 1. / 4, 1. / 4, 1. / 4})),
      wedge_(exact(convergenceOrder, {1. / 2, 1. / 4, 1. / 4, 0})),
      blade_(exact(convergenceOrder, {1. / 2, 1. / 2, 0, 0})),
      cap_(exact(convergenceOrder, {1. / 2, 1. / 6, 1. / 6, 1. / 6})),
      needle_(exact(convergenceOrder, {1. / 3, 1. / 3, 1. / 3, 0})) {}

double TraceConstant::operator()(std::array<double, 4> inverseHeights) const {
  std::ranges::sort(inverseHeights, std::greater<>());
  const auto& [a, b, c, d] = inverseHeights;

  // The inverse heights as a sum of the ones of the extreme shapes with weights that are not
  // negative: none of the inverse heights exceeds the sum of the others.
  const double excess = 3 * (a + d - b - c);
  const double cap = std::max(excess, 0.0);
  const double needle = std::max(-excess, 0.0);
  const double blade = 2 * (b - c);
  const double wedge = 4 * (c - d) - 4 * needle / 3;
  const double regular = 4 * d - 2 * cap / 3;
  return regular * regular_ + wedge * wedge_ + blade * blade_ + cap * cap_ + needle * needle_;
}

} // namespace seissol::numerical
