// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_STATECHECK_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_STATECHECK_H_

#include "Core/Geometry/MeshReader.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace seissol::writer {

/**
 * Looks for infinite values and NaNs in the unknowns of the cells, and says where they are. A run
 * that has any is lost, as they spread by one cell in each time step. In double precision, values
 * beyond 1e100 count as infinite: they are so soon after, and their squares even earlier.
 */
class StateCheck {
  public:
  /// For the cells `cells` of `mesh`, with the `simulationCount` fused simulations of the run.
  StateCheck(const LTS::Storage& cells,
             const geometry::MeshReader& mesh,
             std::size_t simulationCount);

  /**
   * Checks the unknowns at the time `time`, as the host holds them. `onHost` says whether they are
   * up to date there; if not, the cells of this rank count as finite.
   *
   * @return what is wrong and where, for the log of all ranks; nothing if all values are finite.
   * Collective.
   */
  [[nodiscard]] std::optional<std::string> check(double time, bool onHost);

  private:
  /// the cells of this rank that have any infinite values or NaNs, and the simulations they are in
  struct Broken {
    /// the positions of the cells in the mesh, each once
    std::vector<std::size_t> cells;
    /// for each simulation, one if there are any, else zero
    std::vector<int> simulations;
  };

  [[nodiscard]] bool finite() const;

  [[nodiscard]] Broken findBroken() const;

  [[nodiscard]] std::string describe(double time, const Broken& broken) const;

  const LTS::Storage* cells_;
  const geometry::MeshReader* mesh_;
  std::size_t simulationCount_;
  /// the last time at which all values of all ranks were known to be finite
  std::optional<double> lastFinite_;
};

} // namespace seissol::writer

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_STATECHECK_H_
