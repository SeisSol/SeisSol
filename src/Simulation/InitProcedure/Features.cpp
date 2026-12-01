// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features.h"

#include "Core/Memory/SimulationSettings.h"
#include "Features/DynamicRupture/Solver/DynamicRuptureFeature.h"
#include "Features/Plasticity/Solver/PlasticityFeature.h"
#include "Features/SourceTerm/Setup/SourceTermFeature.h"
#include "Features/TimeMirror/Solver/TimeMirrorFeature.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/IntegrationFeature.h"

#include <memory>

namespace seissol::initializer::initprocedure {

void makeFeatures(seissol::SeisSol& seissolInstance, const SimulationSettings& settings) {
  const auto& parameters = seissolInstance.parameters();
  auto& memoryManager = seissolInstance.memoryManager();
  auto& features = seissolInstance.features();
  features.clear();

  // the plasticity before the time integral of the DOFs for the outputs, which integrates the DOFs
  // after the plasticity
  features.push_back(std::make_unique<kernels::PlasticityFeature>(
      seissolInstance, parameters.plasticity, memoryManager.globalDataStore()));
  features.push_back(std::make_unique<kernels::IntegrationFeature>(settings.integrate));
  features.push_back(std::make_unique<dr::DynamicRuptureFeature>(seissolInstance,
                                                                 memoryManager.drStorage(),
                                                                 memoryManager.drDescriptor(),
                                                                 settings.copyCount(),
                                                                 memoryManager.globalDataStore(),
                                                                 memoryManager.frictionLaw(),
                                                                 memoryManager.frictionLawDevice(),
                                                                 memoryManager.faultOutputManager(),
                                                                 parameters.timeStepping.endTime));
  features.push_back(std::make_unique<sourceterm::SourceTermFeature>(
      parameters.source, seissolInstance.meshReader(), memoryManager.backmap(), settings));
  features.push_back(std::make_unique<physics::TimeMirrorFeature>(seissolInstance,
                                                                  parameters.timeMirror,
                                                                  parameters.wavePropagation,
                                                                  seissolInstance.meshReader()));
}

} // namespace seissol::initializer::initprocedure
