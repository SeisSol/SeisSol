// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Projection.h"

#include "Numerical/Functions.h"
#include "Numerical/Quadrature.h"

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <optional>
#include <utils/logger.h>
#include <vector>

namespace seissol::numerical {

DenseMatrix DenseMatrix::multiply(const DenseMatrix& other) const {
  assert(cols_ == other.rows());
  DenseMatrix result(rows_, other.cols());
  for (std::size_t i = 0; i < rows_; ++i) {
    for (std::size_t k = 0; k < cols_; ++k) {
      const auto factor = (*this)(i, k);
      for (std::size_t j = 0; j < other.cols(); ++j) {
        result(i, j) += factor * other(k, j);
      }
    }
  }
  return result;
}

namespace projection {

template <std::size_t Dim>
std::vector<std::array<unsigned, Dim>> modalIndices(std::size_t order) {
  std::vector<std::array<unsigned, Dim>> indices;
  indices.reserve(modalSize(Dim, order));

  std::array<unsigned, Dim> current{};
  const auto enumerate = [&](auto&& self, std::size_t dimension, std::size_t remaining) -> void {
    if (dimension == 0) {
      current[0] = static_cast<unsigned>(remaining);
      indices.push_back(current);
      return;
    }
    for (std::size_t value = 0; value <= remaining; ++value) {
      current[dimension] = static_cast<unsigned>(value);
      self(self, dimension - 1, remaining - value);
    }
  };

  for (std::size_t degree = 0; degree < order; ++degree) {
    enumerate(enumerate, Dim - 1, degree);
  }

  assert(indices.size() == modalSize(Dim, order));
  return indices;
}

template std::vector<std::array<unsigned, 1>> modalIndices<1>(std::size_t);
template std::vector<std::array<unsigned, 2>> modalIndices<2>(std::size_t);
template std::vector<std::array<unsigned, 3>> modalIndices<3>(std::size_t);

template <std::size_t From, std::size_t To>
DenseMatrix build(const std::vector<std::array<double, From>>& referenceTargetPoints,
                  std::size_t targetDegree,
                  const AffineMap<From, To>& map,
                  const Spec& spec) {
  const auto sourceIndices = modalIndices<To>(spec.order);
  const auto sourceCount = sourceIndices.size();
  const auto pointCount = referenceTargetPoints.size();

  const auto evaluate = [&](const std::array<double, To>& position, std::size_t basis) {
    if (spec.derivative.has_value()) {
      assert(spec.derivative.value() < To);
      return functions::gradDubinerP<To>(sourceIndices[basis], position)[spec.derivative.value()];
    }
    return functions::dubinerP<To>(sourceIndices[basis], position);
  };

  DenseMatrix matrix(pointCount, sourceCount);

  if (spec.target == Target::Interpolate) {
    for (std::size_t p = 0; p < pointCount; ++p) {
      const auto position = map(referenceTargetPoints[p]);
      for (std::size_t b = 0; b < sourceCount; ++b) {
        matrix(p, b) = evaluate(position, b);
      }
    }
  } else {
    // L2 projection onto the Lagrange space of the target points. With psi_i the modal basis of
    // the target space and V(p,i) = psi_i(x_p), the Lagrange mass matrix is
    //   M = |det A| V^-T diag(m_i) V^-1  ,  m_i = int psi_i^2 ,
    // and the right hand side is |det A| V^-T C with C(i,b) = int psi_i * phi_b(A .) ; hence
    //   P = M^-1 B = V diag(1/m_i) C ,
    // in particular the subcell volume cancels.
    const auto targetIndices = modalIndices<From>(targetDegree + 1);
    const auto targetCount = targetIndices.size();
    if (targetCount != pointCount) {
      logError() << "The target point set of size" << pointCount
                 << "is not unisolvent for a polynomial space of degree" << targetDegree
                 << "and dimension" << From << "(expected" << targetCount << "points).";
    }

    // exact for degree targetDegree + (order - 1); a rule with n points per dimension is exact
    // for degree 2n - 1
    const auto quadratureSize = (targetDegree + spec.order) / 2 + 1;
    const auto quadrature = seissol::quadrature::simplexRule<From>(quadratureSize);
    const auto& quadraturePoints = quadrature.first;
    const auto& quadratureWeights = quadrature.second;

    DenseMatrix coupling(targetCount, sourceCount);
    std::vector<double> mass(targetCount, 0.0);
    std::vector<double> targetValues(targetCount);
    for (std::size_t q = 0; q < quadraturePoints.size(); ++q) {
      const auto position = map(quadraturePoints[q]);
      for (std::size_t i = 0; i < targetCount; ++i) {
        targetValues[i] = functions::dubinerP<From>(targetIndices[i], quadraturePoints[q]);
        mass[i] += quadratureWeights[q] * targetValues[i] * targetValues[i];
      }
      for (std::size_t b = 0; b < sourceCount; ++b) {
        const auto sourceValue = evaluate(position, b);
        for (std::size_t i = 0; i < targetCount; ++i) {
          coupling(i, b) += quadratureWeights[q] * targetValues[i] * sourceValue;
        }
      }
    }
    for (std::size_t i = 0; i < targetCount; ++i) {
      for (std::size_t b = 0; b < sourceCount; ++b) {
        coupling(i, b) /= mass[i];
      }
    }

    DenseMatrix vandermonde(pointCount, targetCount);
    for (std::size_t p = 0; p < pointCount; ++p) {
      for (std::size_t i = 0; i < targetCount; ++i) {
        vandermonde(p, i) = functions::dubinerP<From>(targetIndices[i], referenceTargetPoints[p]);
      }
    }

    matrix = vandermonde.multiply(coupling);
  }

  if (spec.nodalToModal != nullptr) {
    matrix = matrix.multiply(*spec.nodalToModal);
  }

  return matrix;
}

template DenseMatrix build<2, 2>(const std::vector<std::array<double, 2>>&,
                                 std::size_t,
                                 const AffineMap<2, 2>&,
                                 const Spec&);
template DenseMatrix build<2, 3>(const std::vector<std::array<double, 2>>&,
                                 std::size_t,
                                 const AffineMap<2, 3>&,
                                 const Spec&);
template DenseMatrix build<3, 3>(const std::vector<std::array<double, 3>>&,
                                 std::size_t,
                                 const AffineMap<3, 3>&,
                                 const Spec&);

template <std::size_t From, std::size_t To, typename RealT>
Table<From, To, RealT>::Table(const std::vector<AffineMap<From, To>>& subcells,
                              const std::vector<std::array<double, From>>& referenceTargetPoints,
                              std::size_t targetDegree,
                              std::size_t leadingDimension,
                              const Spec& spec)
    : subcellCount_(subcells.size()), leadingDimension_(leadingDimension),
      subcellStride_(leadingDimension * (spec.nodalToModal != nullptr
                                             ? spec.nodalToModal->cols()
                                             : modalSize(To, spec.order))) {
  assert(leadingDimension >= referenceTargetPoints.size());

  if (subcellCount_ * subcellStride_ == 0) {
    return;
  }

  storage_.resize(subcellCount_ * subcellStride_);
  std::fill(storage_.begin(), storage_.end(), static_cast<RealT>(0));

  for (std::size_t subcell = 0; subcell < subcellCount_; ++subcell) {
    const auto matrix =
        build<From, To>(referenceTargetPoints, targetDegree, subcells[subcell], spec);
    auto* target = storage_.data() + subcell * subcellStride_;
    for (std::size_t p = 0; p < matrix.rows(); ++p) {
      for (std::size_t b = 0; b < matrix.cols(); ++b) {
        target[p + b * leadingDimension] = static_cast<RealT>(matrix(p, b));
      }
    }
  }
}

template class Table<2, 2, float>;
template class Table<2, 3, float>;
template class Table<3, 3, float>;
template class Table<2, 2, double>;
template class Table<2, 3, double>;
template class Table<3, 3, double>;

} // namespace projection

} // namespace seissol::numerical
