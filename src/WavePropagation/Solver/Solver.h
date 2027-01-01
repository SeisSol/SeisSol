// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVER_H_

#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Data.h"
#include "WavePropagation/Solver/LinearCK/Solver.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Solver.h"
#include "WavePropagation/Solver/NonLinearCK/Solver.h"
#include "WavePropagation/Solver/STP/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

// IWYU pragma: begin_exports

// the kernels of the solvers the configurations of the build advance their cells with
#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
#include "WavePropagation/Solver/LinearCKAnelastic/Local.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Neighbor.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Time.h"
#endif
#if defined(SEISSOL_KERNELS_LINEARCK) || defined(SEISSOL_KERNELS_STP)
#include "WavePropagation/Solver/LinearCK/Local.h"
#include "WavePropagation/Solver/LinearCK/Neighbor.h"
#endif
#ifdef SEISSOL_KERNELS_LINEARCK
#include "WavePropagation/Solver/LinearCK/Time.h"
#endif
#ifdef SEISSOL_KERNELS_STP
#include "WavePropagation/Solver/STP/Time.h"
#endif
#ifdef SEISSOL_KERNELS_NONLINEARCK
#include "WavePropagation/Solver/NonLinearCK/Local.h"
#include "WavePropagation/Solver/NonLinearCK/Neighbor.h"
#include "WavePropagation/Solver/NonLinearCK/Time.h"
#endif

// IWYU pragma: end_exports

namespace seissol::kernels {

// the kernels of the solver of a configuration `Cfg`

template <typename Cfg>
using Time = SolverOf<Cfg>::TimeKernelT;
template <typename Cfg>
using Spacetime = SolverOf<Cfg>::SpacetimeKernelT;
template <typename Cfg>
using Local = SolverOf<Cfg>::LocalKernelT;
template <typename Cfg>
using Neighbor = SolverOf<Cfg>::NeighborKernelT;

/// Whether a cell of the configuration `Cfg` transports more than its state (NonLinearCK: the
/// stress it evaluates, its internal variables and the bounds of its waves): what its predictor and
/// its time kernel reconstruct is then the transported tensor, wider than the state, from which a
/// reader that wants the state takes it with kernel::transportToState.
template <typename Cfg>
constexpr bool TransportsMoreThanState = SolverOf<Cfg>::IntegralsSize != tensor::Q<Cfg>::size();

/// Whether the corrector of a fault face of a cell of the configuration `Cfg` applies: the linear
/// solvers take the normal flux of the cell's own trace off there, as at every other face, unless
/// the fault takes that subtraction on itself (FaultSubtractsOwnTrace); NonLinearCK keeps its
/// volume term in the weak form, and a fault face supplies its whole flux through the fault.
template <typename Cfg>
constexpr bool CorrectsFaultFaces = [] {
  if constexpr (requires { SolverOf<Cfg>::CorrectsFaultFaces; }) {
    return SolverOf<Cfg>::CorrectsFaultFaces;
  } else {
    return true;
  }
}();

/// Whether the solver of the configuration `Cfg` writes the flux solvers of a face from a table of
/// its own (NonLinearCK: assembleTabulatedFaceFlux) rather than from the star matrices and the
/// Godunov state of the face; its flux is then not the flux of a state, and so is the lift of a
/// fault, which takes the flux of what the friction imposed (see setMatrixFaultFlux).
template <typename Cfg>
constexpr bool FluxSolverFromTable = [] {
  if constexpr (requires { SolverOf<Cfg>::FluxSolverFromTable; }) {
    return SolverOf<Cfg>::FluxSolverFromTable;
  } else {
    return false;
  }
}();

} // namespace seissol::kernels
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVER_H_
