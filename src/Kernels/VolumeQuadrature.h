// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_KERNELS_VOLUMEQUADRATURE_H_
#define SEISSOL_SRC_KERNELS_VOLUMEQUADRATURE_H_

#include "Common/Constants.h"
#include "Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "Memory/MemoryAllocator.h"
#include "Numerical/Projection.h"
#include "Numerical/Quadrature.h"
#include "Solver/MultipleSimulations.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <utility>
#include <vector>

namespace seissol::kernels {

/**
 * The quadrature over a cell that the initial condition is projected with (projectIniCond), and
 * that the errors of an analysis are integrated with (evalAtQP): Stroud's conical product with one
 * point more per direction than the convergence order.
 *
 * Both happen once in a run. So the matrices between the basis and the points are computed when
 * they are needed, instead of being constants of the generated code: they have (order + 1)^3
 * entries for each basis function, that is 19 thousand each at the order 6, but 800 thousand at the
 * order 12.
 */
template <typename Cfg>
class VolumeQuadrature {
  public:
  static constexpr std::size_t PointsPerDirection = Cfg::ConvergenceOrder + 1;
  static constexpr std::size_t PointCount =
      PointsPerDirection * PointsPerDirection * PointsPerDirection;

  using RealArray = memory::MemkindArray<Real<Cfg>>;

  /// The points in the reference cell, and their weights, whose sum is its volume.
  static std::pair<std::vector<std::array<double, Cell::Dim>>, std::vector<double>> rule() {
    return quadrature::simplexRule<Cell::Dim>(PointsPerDirection);
  }

  /// From the values at the points to the coefficients of the basis: V3QuadTo3m.
  static const RealArray& projection() {
    static const RealArray Matrix = [] {
      const auto [points, weights] = rule();
      const auto basis = basisAt(points);
      // The basis is orthogonal, and the rule is exact for the product of two of its functions. So
      // a coefficient is the integral against its function over the integral of the square of it.
      numerical::DenseMatrix matrix(basis.cols(), basis.rows());
      for (std::size_t function = 0; function < basis.cols(); ++function) {
        double square = 0;
        for (std::size_t point = 0; point < basis.rows(); ++point) {
          matrix(function, point) = weights[point] * basis(point, function);
          square += matrix(function, point) * basis(point, function);
        }
        for (std::size_t point = 0; point < basis.rows(); ++point) {
          matrix(function, point) /= square;
        }
      }
      return inLayoutOf<tensor::V3QuadTo3m<Cfg>, init::V3QuadTo3m<Cfg>>(matrix);
    }();
    return Matrix;
  }

  /// From the coefficients of the basis to the values at the points: V3mTo3Quad.
  static const RealArray& evaluation() {
    static const RealArray Matrix =
        inLayoutOf<tensor::V3mTo3Quad<Cfg>, init::V3mTo3Quad<Cfg>>(basisAt(rule().first));
    return Matrix;
  }

  private:
  static numerical::DenseMatrix basisAt(const std::vector<std::array<double, Cell::Dim>>& points) {
    numerical::projection::Spec spec;
    spec.order = Cfg::ConvergenceOrder;
    return numerical::projection::build<Cell::Dim, Cell::Dim>(
        points, 0, numerical::AffineMap<Cell::Dim>::identity(), spec);
  }

  template <typename TensorT, typename InitT>
  static RealArray inLayoutOf(const numerical::DenseMatrix& matrix) {
    RealArray data(TensorT::size(), memory::Memkind::Standard);
    std::fill(data.begin(), data.end(), 0);
    auto view = InitT::view::create(data.data());
    for (std::size_t row = 0; row < matrix.rows(); ++row) {
      for (std::size_t column = 0; column < matrix.cols(); ++column) {
        // the matrices are transposed for fused simulations
        multisim::multisimTranspose<Cfg>(
            [&](std::size_t i, std::size_t j) {
              view(i, j) = static_cast<Real<Cfg>>(matrix(row, column));
            },
            row,
            column);
      }
    }
    return data;
  }
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_KERNELS_VOLUMEQUADRATURE_H_
