// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SUBSTEPS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SUBSTEPS_H_

#include "Core/Memory/LtsSetup.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <array>
#include <cassert>
#include <cstddef>

namespace seissol::kernels {

/// The steps that the neighbors with a smaller time step take within one of a cell of the
/// configuration `Cfg`, for the integrals over each of them that the cell leaves on its faces
/// (BufferType::SubstepIntegrals).
template <typename Cfg>
struct Substeps {
  /// how many there are in a whole step; zero without such neighbors, or if they take more than
  /// MaxSubsteps
  std::size_t count{0};

  /// what the integration over each of them takes; zero for one that a synchronization point cuts
  /// off
  std::array<TimeCoefficients<Cfg>, MaxSubsteps> coeffs{};

  Substeps() = default;

  /// Those within the step `params`.
  explicit Substeps(const seissol::solver::StepParams& params)
      : count(params.neighborSubstepCount) {
    const auto basis = timeBasis<Cfg>();
    for (std::size_t substep = 0; substep < count; ++substep) {
      const auto& part = params.neighborSubsteps[substep];
      coeffs[substep] = basis.integrate(part.start, part.end, params.timeStepSize);
    }
  }
};

/// Where the pointers for the step `substep` start in a table of `size` pointers, of which a step
/// takes `count`. If the cells of a batch read other data in each of their steps within one of a
/// neighbor (BufferType::SubstepIntegrals), the table has the pointers for all of these steps, one
/// step after the other; else, it has them once.
constexpr std::size_t startOfSubstep(std::size_t size, std::size_t count, std::size_t substep) {
  assert(size == count || (substep + 1) * count <= size);
  return size == count ? 0 : substep * count;
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SUBSTEPS_H_
