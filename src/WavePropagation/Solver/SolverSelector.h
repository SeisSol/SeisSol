// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_

// the solvers of SeisSol with the kind of solver each is (SolverSelector), as the build gathers
// them (src/configprint.cmake)
#include "SolverSelection.h" // IWYU pragma: export

namespace seissol::kernels {

/// The solver a configuration advances its cells with.
template <typename Cfg>
using SolverOf = SolverSelector<Cfg::Solver, Cfg>::Type;

/// The time basis the solver of the configuration `Cfg` expands in, and what its operations take:
/// the coefficients of an integration over an interval, an evaluation at a point or a derivative
/// there (TimeCoefficients), and what the predictor of a step takes (StepCoefficients). A solver
/// whose state is all it expands in time takes one coefficient per function of the basis for both
/// (see StateTimeBasis).
template <typename Cfg>
using TimeBasis = SolverOf<Cfg>::TimeBasis;
template <typename Cfg>
using TimeCoefficients = TimeBasis<Cfg>::Coefficients;
template <typename Cfg>
using StepCoefficients = TimeBasis<Cfg>::Step;

template <typename Cfg>
TimeBasis<Cfg> timeBasis() {
  return TimeBasis<Cfg>();
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_
