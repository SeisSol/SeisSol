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

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERSELECTOR_H_
