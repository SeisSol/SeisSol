// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_CELLSTRESSES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_CELLSTRESSES_H_

#include "Core/Common/Constants.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <mpi.h>
#include <string>
#include <vector>

namespace seissol::initializer {

/**
 * The initial stress of the rock in cells of the mesh, as polynomials: what the pre-run for the
 * equilibrium finds, and a run takes in place of an easi file. It is the same on both sides of a
 * face only up to the error of the discretization.
 */
struct CellStresses {
  /// s_xx, s_yy, s_zz, s_xy, s_yz and s_xz; a tension is positive
  static constexpr std::size_t Components = 6;

  /// the ids of the cells in the mesh file
  std::vector<std::size_t> ids;
  /// the corners of the cells, by which their reference coordinates go: (cell, corner, x y z)
  std::vector<double> corners;
  /// the coefficients of the orthogonal basis functions: (cell, component, function)
  std::vector<double> coefficients;
  /// those of the pressure in the pores: (cell, function); empty unless they are effective stresses
  std::vector<double> pressure;
  /// the order of the basis functions: their degree is lower by one
  std::size_t order{0};
  /// whether they are effective stresses, i.e. without the part that the pressure in the pores
  /// takes
  bool effective{false};

  /// the basis functions of a cell
  [[nodiscard]] std::size_t functions() const { return order * (order + 1) * (order + 2) / 6; }

  /// The stress at the point `place` in the cell at `cell` of the lists above.
  [[nodiscard]] std::array<double, Components> at(std::size_t cell,
                                                  const Eigen::Vector3d& place) const;
  /// The pressure in the pores there, by which an effective stress differs from the whole one; zero
  /// unless they are effective stresses.
  [[nodiscard]] double pressureAt(std::size_t cell, const Eigen::Vector3d& place) const;
};

/// How far the pre-run came, for the file of its stress.
struct RestState {
  /// whether the stress was at rest at the end
  bool atRest{false};
  /// the simulated time that took [s]
  double time{0};
  /// the stress that the rock still lacked to carry its weight [Pa]
  double remaining{0};
};

/**
 * Writes the stresses of the cells of all ranks, which together hold each cell of the mesh once, to
 * the HDF5 file `file`, in single precision if `single`. The rows of the file are the cells by
 * their ids, whatever ranks have them. Collective.
 */
void writeCellStresses(const std::string& file,
                       const CellStresses& stresses,
                       const RestState& rest,
                       bool single,
                       MPI_Comm comm);

/**
 * Reads the stresses of the cells with the ids `ids`, in this order, from a file that
 * writeCellStresses() wrote. `centers` are the centers of these cells, for telling whether the file
 * belongs to this mesh. Ends the program with a message if it does not, or if its stress was not at
 * rest. Collective.
 */
CellStresses readCellStresses(const std::string& file,
                              const std::vector<std::size_t>& ids,
                              const std::vector<Eigen::Vector3d>& centers,
                              MPI_Comm comm);

/// Reads them on this process alone, which may be one without MPI.
CellStresses readCellStresses(const std::string& file,
                              const std::vector<std::size_t>& ids,
                              const std::vector<Eigen::Vector3d>& centers);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_CELLSTRESSES_H_
