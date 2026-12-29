// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_INITPROCEDURE_FEATURES_H_
#define SEISSOL_SRC_SIMULATION_INITPROCEDURE_FEATURES_H_

#include "Core/Memory/SimulationSettings.h"

namespace seissol {
class SeisSol;
} // namespace seissol

namespace seissol::initializer::initprocedure {

/**
 * Makes the features of the run of `seissolInstance` (see solver::Feature) for the simulations of
 * `settings`, and adds them to its engine (see solver::Engine::addFeature()), in the order their
 * hooks run in. Each feature decides by its parameters whether it does anything in the run. A new
 * feature of SeisSol goes here.
 */
void makeFeatures(seissol::SeisSol& seissolInstance, const SimulationSettings& settings);

} // namespace seissol::initializer::initprocedure

#endif // SEISSOL_SRC_SIMULATION_INITPROCEDURE_FEATURES_H_
