// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_KERNELS_LINEARCK_TIMEUNIT_H_
#define SEISSOL_SRC_KERNELS_LINEARCK_TIMEUNIT_H_

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>

namespace seissol::kernels {

/**
 * A copy of a matrix of the time derivatives of a cell, times the unit of time that these are
 * stored in (see numerical::MonomialBasis::unit).
 *
 * The kernels for the host take their matrices like this, since LIBXSMM and PSpaMM do not generate
 * GEMMs with alpha != 1; the ones for the device take the unit as a factor.
 */
template <typename RealT, std::size_t Size>
std::array<RealT, Size> inTimeUnit(const RealT (&matrix)[Size], double unit) {
  std::array<RealT, Size> scaled{};
  std::transform(std::begin(matrix),
                 std::end(matrix),
                 scaled.begin(),
                 [factor = static_cast<RealT>(unit)](RealT entry) { return entry * factor; });
  return scaled;
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_KERNELS_LINEARCK_TIMEUNIT_H_
