// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_

#include "Core/Common/Typedefs.h"
#include "Kernels/NonLinearCK/Solver.h"
#include "WavePropagation/Solver/LinearCK/Solver.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Solver.h"
#include "WavePropagation/Solver/STP/Solver.h"

namespace seissol::kernels {

/// Maps the configured solver onto its implementation. Which solvers a
/// material may be built with is checked when the build is configured; nothing
/// here restricts the choice.
template <SolverType Solver>
struct SolverSelector;

template <>
struct SolverSelector<SolverType::LinearCK> {
  using Type = solver::linearck::Solver;
};

template <>
struct SolverSelector<SolverType::LinearCKAnelastic> {
  using Type = solver::linearckanelastic::Solver;
};

template <>
struct SolverSelector<SolverType::NonLinearCK> {
  using Type = solver::nonlinearck::Solver;
};

template <>
struct SolverSelector<SolverType::STP> {
  using Type = solver::stp::Solver;
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_
