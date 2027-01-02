// SPDX-FileCopyrightText: 2027 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_BOXGRID_H_
#define SEISSOL_SRC_CORE_GEOMETRY_BOXGRID_H_

#include <cstddef>
#include <optional>
#include <vector>

namespace seissol::geometry {

/**
 * One axis of a box whose cubes have about a given size in a part of it, e.g. along a fault, and
 * grow from there to the ends of the box (see BoxMeshSpec::planes).
 */
struct BoxAxis {
  //! the ends of the box
  double lower{0};
  double upper{1};
  //! the coordinates that a grid plane has to lie at besides the ends, in ascending order. The part
  //! with the given size reaches from the first to the last one; without any, it is the whole axis.
  std::vector<double> marks;
  //! the size of the cubes, rounded for an integer number of them to fit
  double size{1};
  //! how many times as large as the one before it a cube is at most, from the marks outwards
  double growth{1};
};

/**
 * The coordinates of the grid planes along `axis`, in ascending order. Outwards, the first cube has
 * the size `axis.size`, and all others grow by the same factor, the largest one up to `axis.growth`
 * that lets them end with the box. Where there is no room for that, the cubes are evenly spaced.
 * The run ends if the box ends less than half a cube behind a mark.
 */
std::vector<double> gridPlanes(const BoxAxis& axis);

/// The one of the grid planes `planes` of a box at `coordinate`, if there is one (up to a millionth
/// of the extent of the box).
std::optional<std::size_t> planeAt(const std::vector<double>& planes, double coordinate);

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_BOXGRID_H_
