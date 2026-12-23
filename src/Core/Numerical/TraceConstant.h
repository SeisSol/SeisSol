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
 * for the five extreme shapes (all of them except for the regular one flat or thin without bound)
 * and interpolates in between. By the convexity, the result is never too small; it is too large by
 * 4 % on average, and by at most 8 % (orders 2 to 9).
 */
class TraceConstant {
  public:
  explicit TraceConstant(std::size_t convergenceOrder);

  /// The constant for the tetrahedron with these inverse heights, in any order. It scales with
  /// them.
  [[nodiscard]] double operator()(std::array<double, 4> inverseHeights) const;

  /// The constant by the eigenvalue problem itself, without the interpolation.
  [[nodiscard]] static double exact(std::size_t convergenceOrder,
                                    const std::array<double, 4>& inverseHeights);

  private:
  // the constants for the inverse heights ...
  // 1/4, 1/4, 1/4, 1/4 (the regular tetrahedron; also flat ones with four such heights)
  double regular_;
  // 1/2, 1/4, 1/4, 0
  double wedge_;
  // 1/2, 1/2, 0, 0 (two vertices of a flat tetrahedron coincide); the largest one of all shapes
  double blade_;
  // 1/2, 1/6, 1/6, 1/6 (a vertex right above the middle of the opposite face)
  double cap_;
  // 1/3, 1/3, 1/3, 0 (a vertex far above a small face)
  double needle_;
};

} // namespace seissol::numerical

#endif // SEISSOL_SRC_CORE_NUMERICAL_TRACECONSTANT_H_
