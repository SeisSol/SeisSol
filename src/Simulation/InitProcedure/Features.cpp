// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Features.h"

#include "Core/Memory/SimulationSettings.h"
#include "Features/DynamicRupture/Output/FaultOutputParameters.h"
#include "Features/DynamicRupture/Setup/DynamicRuptureFeature.h"
#include "Features/Equilibrium/Setup/EquilibriumFeature.h"
#include "Features/Plasticity/Setup/PlasticityFeature.h"
#include "Features/SourceTerm/Setup/SourceTermFeature.h"
#include "Features/Sponge/Setup/SpongeFeature.h"
#include "Features/TimeMirror/Solver/TimeMirrorFeature.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "Simulation/SeisSol.h"
#include "WavePropagation/Output/IntegrationFeature.h"

#include <memory>
#include <variant>

namespace seissol::initializer::initprocedure {

namespace {

/// The outputs of the faults that the output parameters `output` of a run name.
dr::FaultOutputs faultOutputs(const parameters::OutputParameters& output) {
  dr::FaultOutputs outputs;
  // the whole surface of the faults, which a run has at most once, and their receivers
  if (const auto* elementwise =
          output.singleOutputOf<parameters::ElementwiseFaultParameters>("fault");
      elementwise != nullptr) {
    outputs.elementwise = *elementwise;
  }
  for (const auto& entry : output.outputs) {
    if (const auto* settings = std::get_if<parameters::PickpointParameters>(&entry.settings)) {
      outputs.pickpoints.emplace_back(entry.name, *settings);
    }
  }
  outputs.writer = {.backend = output.xdmfWriterBackend, .compress = output.hdfcompress};
  // the energy output stops the run once the faults are at rest, if it says so
  if (output.energy.has_value()) {
    const auto& energy = output.energy.value();
    outputs.stop = {.maxTimePostRupture = energy.terminatorMaxTimePostRupture,
                    .momentRateThreshold = energy.terminatorMomentRateThreshold,
                    .interval = energy.interval};
  }
  return outputs;
}

} // namespace

void makeFeatures(seissol::SeisSol& seissolInstance, const SimulationSettings& settings) {
  const auto& parameters = seissolInstance.parameters();
  auto& engine = seissolInstance.engine();

  // the plasticity before the time integral of the DOFs for the outputs, which integrates the DOFs
  // after the plasticity
  engine.addFeature(
      std::make_unique<kernels::PlasticityFeature>(seissolInstance,
                                                   parameters.plasticity,
                                                   parameters.model.plasticityFileNames,
                                                   parameters.model.initialStressFile,
                                                   engine.globalDataStore(),
                                                   engine.ltsStorage(),
                                                   seissolInstance.meshReader()));
  // the sponge after the plasticity, which limits the stresses of the waves as the medium has them;
  // and before that time integral as well
  engine.addFeature(std::make_unique<kernels::SpongeFeature>(
      seissolInstance, parameters.sponge, engine.globalDataStore()));
  engine.addFeature(std::make_unique<kernels::IntegrationFeature>(settings.integrate));
  engine.addFeature(std::make_unique<dr::DynamicRuptureFeature>(seissolInstance,
                                                                parameters.drParameters,
                                                                seissolInstance.meshReader(),
                                                                parameters.model.initialStressFile,
                                                                faultOutputs(parameters.output),
                                                                engine.dofSync(),
                                                                settings.copyCount(),
                                                                engine.globalDataStore(),
                                                                parameters.timeStepping.endTime));
  engine.addFeature(std::make_unique<sourceterm::SourceTermFeature>(
      parameters.source, seissolInstance.meshReader(), engine.backmap(), settings));
  engine.addFeature(std::make_unique<physics::TimeMirrorFeature>(seissolInstance,
                                                                 parameters.timeMirror,
                                                                 parameters.wavePropagation,
                                                                 seissolInstance.meshReader()));
  if (parameters.equilibrium.balancing) {
    engine.addFeature(std::make_unique<equilibrium::EquilibriumFeature>(
        seissolInstance,
        equilibrium::EquilibriumFeature::Settings{
            .parameters = parameters.equilibrium,
            .gravitationalAcceleration = parameters.wavePropagation.gravitationalAcceleration,
            .file = seissolInstance.outputPrefix() + ".h5",
            .stop = [&seissolInstance] { seissolInstance.simulator().abort(); }},
        engine.globalDataStore(),
        seissolInstance.meshReader()));
  }
}

} // namespace seissol::initializer::initprocedure
