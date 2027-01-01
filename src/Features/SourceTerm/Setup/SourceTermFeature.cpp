// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SourceTermFeature.h"

#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/SourceTerm/Setup/Manager.h"
#include "Features/SourceTerm/SourceParameters.h"

#include <utility>
#include <utils/logger.h>

namespace seissol::sourceterm {

SourceTermFeature::SourceTermFeature(initializer::parameters::SourceParameters parameters,
                                     const geometry::MeshReader& mesh,
                                     LTS::Backmap& backmap,
                                     const SimulationSettings& settings)
    : parameters_(std::move(parameters)), mesh_(mesh), backmap_(backmap), settings_(settings) {}

void SourceTermFeature::initSideConditions(solver::TimeManager& timeManager, LTS::Storage& cells) {
  logInfo() << "Reading source.";
  Manager::loadSources(parameters_.type,
                       parameters_.fileName.c_str(),
                       mesh_,
                       cells,
                       backmap_,
                       settings_,
                       timeManager);
}

} // namespace seissol::sourceterm
