// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_TRACECONSTANT_H_
#define SEISSOL_SRC_CORE_NUMERICAL_TRACECONSTANT_H_

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::numerical {

/**
 * The trace constant of tetrahedra, for the polynomials of one convergence order: the largest ratio
 *
 *     (integral of w^2 over the boundary of the cell) / (integral of w^2 over the cell)
 *
 * that a polynomial w of the basis reaches. With the largest wave speed v, no more than v times
 * this constant of the energy in a cell can pass its boundary per unit of time.
 *
 * It depends on the four heights of the tetrahedron alone, as the largest eigenvalue of a matrix
 * that is linear in the inverse heights. So it is a convex function of them. The class computes it
 * for the points of a grid over all shapes and interpolates linearly in between. By the convexity,
 * the result is never too small; it is too large by 0.4 % on average, and by at most 1 % (orders 2
 * to 9).
 *
 * The grid: the constant scales with the inverse heights, so the ones with the sum 1 cover all
 * shapes. Sorted, a >= b >= c >= d, they lie in the region 1 >= 2b + c + d >= 3c + d >= 4d >= 0,
 * and each of these three coordinates is divided into the same number of steps. The corners of the
 * region are the regular tetrahedron (1, 1, 1), one with a vertex far above a small face (1, 1, 0),
 * a flat one of which two vertices coincide (1, 0, 0), which has the largest constant of all, and a
 * single face (0, 0, 0), which no tetrahedron reaches.
 */
class TraceConstant {
  public:
  explicit TraceConstant(std::size_t convergenceOrder);

  /// The constant of this order, computed when it is asked for the first time.
  [[nodiscard]] static const TraceConstant& ofOrder(std::size_t convergenceOrder);

  /// The constant for the tetrahedron with these inverse heights, in any order. It scales with
  /// them.
  [[nodiscard]] double operator()(std::array<double, 4> inverseHeights) const;

  /// The constant by the eigenvalue problem itself, without the interpolation.
  [[nodiscard]] static double exact(std::size_t convergenceOrder,
                                    const std::array<double, 4>& inverseHeights);

  private:
  // at the points of the grid, the last coordinate the fastest
  std::vector<double> values_;
};

} // namespace seissol::numerical

#endif // SEISSOL_SRC_CORE_NUMERICAL_TRACECONSTANT_H_
