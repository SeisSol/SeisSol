// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVER_H_

#include "Config.h"
#include "Core/Numerical/TimeBasis.h"
#include "Kernels/Precision.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Data.h"
#include "WavePropagation/Solver/LinearCK/Solver.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Solver.h"
#include "WavePropagation/Solver/STP/Solver.h"

// IWYU pragma: begin_exports

#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
#include "WavePropagation/Solver/LinearCKAnelastic/Local.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Neighbor.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Time.h"
#elif defined(SEISSOL_KERNELS_STP)
#include "WavePropagation/Solver/LinearCK/Local.h"
#include "WavePropagation/Solver/LinearCK/Neighbor.h"
#include "WavePropagation/Solver/STP/Time.h"
#else
#include "WavePropagation/Solver/LinearCK/Time.h"
#endif

// IWYU pragma: end_exports

namespace seissol::kernels {

// some typename shortcuts

using Solver = model::MaterialT::Solver;

using Time = Solver::TimeKernelT;
using Spacetime = Solver::SpacetimeKernelT;
using Local = Solver::LocalKernelT;
using Neighbor = Solver::NeighborKernelT;

inline Solver::TimeBasis<real> timeBasis() {
  return Solver::TimeBasis<real>(Config::ConvergenceOrder);
}

} // namespace seissol::kernels
#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVER_H_
