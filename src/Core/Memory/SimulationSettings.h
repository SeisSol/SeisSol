// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_CORE_MEMORY_SIMULATIONSETTINGS_H_
#define SEISSOL_SRC_CORE_MEMORY_SIMULATIONSETTINGS_H_

#include <cstddef>

namespace seissol {
/// How the cells hold the simulations of a run: some of them fused in each cell, and more of them
/// in copies of the cells (see copyCount()).
struct SimulationSettings {
  // whether the cells integrate their unknowns over time, for the outputs that need it
  bool integrate{false};

  // the number of simulations of the run; unlike the number of fused simulations, it is not fixed
  // by the build
  std::size_t simulationCount{1};

  // the number of simulations fused into a cell (the same for all configurations of a run)
  std::size_t fusedCount{1};

  // whether the material is sampled at points inside each cell, so that a cell has to keep those
  // samples rather than one material for itself
  bool materialNodal{false};

  // whether the points at which a cell evaluates its material have memory for internal variables of
  // their own, next to the polynomials of the cell
  bool internalAtPoints{false};

  // whether any cell of this rank is weight-adjusted, so that every cell has a flux buffer: the
  // cells that are and the ones that are not then share their clusters
  bool weightAdjusted{false};

  SimulationSettings(bool integrate, std::size_t simulationCount, std::size_t fusedCount)
      : integrate(integrate), simulationCount(simulationCount), fusedCount(fusedCount) {}

  /// the copies of every cell that hold the simulations: the copy c holds the simulations
  /// c * fusedCount to (c + 1) * fusedCount - 1. The fused simulations of the last copy past
  /// simulationCount only fill it up.
  [[nodiscard]] std::size_t copyCount() const {
    return (simulationCount + fusedCount - 1) / fusedCount;
  }
};
} // namespace seissol
#endif // SEISSOL_SRC_CORE_MEMORY_SIMULATIONSETTINGS_H_
