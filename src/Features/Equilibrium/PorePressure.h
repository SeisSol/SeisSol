// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_EQUILIBRIUM_POREPRESSURE_H_
#define SEISSOL_SRC_FEATURES_EQUILIBRIUM_POREPRESSURE_H_

#include <cstddef>
#include <vector>

namespace seissol::equilibrium {

/// The pressure in the pores of the rock in the cells of the mesh, as polynomials in the basis of
/// each cell.
struct PorePressure {
  /// one cell after the other, in the order of the mesh; empty if the pores hold no pressure
  std::vector<double> coefficients;
  /// the coefficients per cell; those that a cell of a lower order does not have are zero
  std::size_t functions{0};

  [[nodiscard]] bool given() const { return !coefficients.empty(); }

  /// The coefficients of the cell `cell` of the mesh.
  [[nodiscard]] const double* of(std::size_t cell) const { return &coefficients[cell * functions]; }
};

} // namespace seissol::equilibrium

#endif // SEISSOL_SRC_FEATURES_EQUILIBRIUM_POREPRESSURE_H_
