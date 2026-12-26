// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_RESOLUTION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_RESOLUTION_H_

#include "Core/Geometry/CellToVertexArray.h"

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::initializer {

/// The largest product of a wave number and the longest edge of the cells at which the order
/// `order` resolves the wave: at which the wave loses 5 % of its amplitude over 50 wavelengths. In
/// one dimension, that follows from the dissipation of the scheme (M. Ainsworth, J. Comput. Phys.
/// 198(1), 2004); a tetrahedron with a longest edge of 1.37 times the length of the cell there
/// damps plane waves alike.
double largestWaveNumber(std::size_t order);

/// The speed of the slowest waves in a material: of the S waves, or of the P waves in one without
/// those.
template <typename MaterialT>
double slowestWaveSpeed(const MaterialT& material) {
  const double shear = material.getSWaveSpeed();
  return shear > 0 ? shear : material.getMaxWaveSpeed();
}

/// The highest frequency of waves with the speed `speed` that the order `order` resolves in cells
/// with the longest edge `edge` (see largestWaveNumber).
double resolvedFrequency(std::size_t order, double speed, double edge);

/// The length of the longest edge of the cell `cell`, between its vertices.
double longestEdge(const CellToVertexArray& cells, std::size_t cell);

/// The shares of the volume of the cells that resolvedByVolume tells about.
constexpr std::array<double, 4> ResolvedShares{1.0, 0.99, 0.9, 0.5};

/// The frequencies that each of the ResolvedShares of the volume of cells resolves, that is, of
/// the cells that resolve the highest ones; to 1 % from below. The cells of all ranks have the
/// entries of `frequencies` and `volumes`. Zero where there are no cells. Collective.
std::array<double, ResolvedShares.size()> resolvedByVolume(const std::vector<double>& frequencies,
                                                           const std::vector<double>& volumes);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_RESOLUTION_H_
