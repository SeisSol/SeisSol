// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SETUP_H_

// IWYU pragma: begin_exports

// Gather all Setup Headers here
#ifdef SEISSOL_KERNELS_LINEARCK
#include "WavePropagation/Solver/LinearCK/Setup.h"
#endif
#ifdef SEISSOL_KERNELS_LINEARCKANELASTIC
#include "WavePropagation/Solver/LinearCKAnelastic/Setup.h"
#endif
#ifdef SEISSOL_KERNELS_STP
#include "WavePropagation/Solver/STP/Setup.h"
#endif

// the setup of every material, as the build gathers it from the materials of SeisSol
// (src/configprint.cmake)
#include "MaterialSetup.h"

// IWYU pragma: end_exports

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SETUP_H_
