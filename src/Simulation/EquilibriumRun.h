// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_EQUILIBRIUMRUN_H_
#define SEISSOL_SRC_SIMULATION_EQUILIBRIUMRUN_H_

#include "Simulation/Parameters/SeisSolParameters.h"

#include <string>

namespace seissol {

/// The easi file that gives the stress of the rock from which the pre-run for the equilibrium
/// starts in the run with the parameters `parameters`: the one of the section equilibrium, or that
/// of the plasticity (of the first simulation); empty if the run has neither.
std::string stressModelFile(const initializer::parameters::SeisSolParameters& parameters);

/**
 * The parameters of the pre-run that looks for the initial stress in equilibrium for the run with
 * the parameters `parameters` (seissol --equilibrium; see docs/initial-stress.rst): on the same
 * mesh, with the same material, but without everything that moves, breaks or damps the rock, and
 * without the outputs. Its files start with the name of those of the run and `-equilibrium`. Ends
 * the program with a message if the pre-run cannot do that run.
 */
initializer::parameters::SeisSolParameters
    equilibriumRun(const initializer::parameters::SeisSolParameters& parameters);

} // namespace seissol

#endif // SEISSOL_SRC_SIMULATION_EQUILIBRIUMRUN_H_
