// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SeisSolParameters.h"

#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Setup/ReadParameters.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Features/InitialConditions/Setup/ReadParameters.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/Plasticity/Setup/ReadParameters.h"
#include "Features/SourceTerm/Setup/ReadParameters.h"
#include "Features/SourceTerm/SourceParameters.h"
#include "Features/Sponge/Setup/ReadParameters.h"
#include "Features/Sponge/SpongeParameters.h"
#include "Features/TimeMirror/ITMParameters.h"
#include "Features/TimeMirror/Setup/ReadParameters.h"
#include "Simulation/Parameters/CubeGeneratorParameters.h"
#include "Simulation/Parameters/FluxParameters.h"
#include "Simulation/Parameters/LtsParameters.h"
#include "Simulation/Parameters/MeshParameters.h"
#include "Simulation/Parameters/ModelParameters.h"
#include "Simulation/Parameters/OutputParameters.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <cmath>
#include <utils/logger.h>

namespace seissol::initializer::parameters {

SeisSolParameters readSeisSolParameters(ParameterReader* parameterReader) {
  logInfo() << "Reading SeisSol parameter file...";

  // the configuration the cells of the run compute in, the ones of the mesh groups with their own,
  // and the number of simulations; the parameters that depend on them, e.g. on the material or on
  // the number of simulations, are read for them
  const RunConfigs runConfigs = readRunConfigs(parameterReader);

  const CubeGeneratorParameters cubeGeneratorParameters =
      readCubeGeneratorParameters(parameterReader);
  const DRParameters drParameters = readDRParameters(parameterReader, runConfigs);
  const InitializationParameters initializationParameters =
      readInitializationParameters(parameterReader, runConfigs);
  const MeshParameters meshParameters = readMeshParameters(parameterReader);
  const ModelParameters modelParameters = readModelParameters(parameterReader, runConfigs);
  WavePropagationParameters wavePropagationParameters =
      readWavePropagationParameters(parameterReader, runConfigs);
  // the face map may give the flux of regular faces by their tags and mesh groups
  wavePropagationParameters.fluxRules = readFaceFluxRules(meshParameters.faceMapFile);
  const PlasticityParameters plasticityParameters = readPlasticityParameters(parameterReader);
  const ITMParameters timeMirrorParameters = readITMParameters(parameterReader);
  const OutputParameters outputParameters = readOutputParameters(
      parameterReader, runConfigs.configs(), drParameters.isDynamicRuptureEnabled);
  const SourceParameters sourceParameters = readSourceParameters(parameterReader);
  const SpongeParameters spongeParameters =
      readSpongeParameters(parameterReader, meshParameters.absorbingLayers);
  const TimeSteppingParameters timeSteppingParameters =
      readTimeSteppingParameters(parameterReader, runConfigs.configs());

  // the time mirror rescales the material of a cell, not the samples of it inside the cell
  if (AnyNodalMaterial && timeMirrorParameters.itmEnabled) {
    logError() << "The instantaneous time mirror rescales the material of a cell, not its samples, "
                  "so it cannot be combined with a material that varies inside a cell "
                  "(MATERIAL_NODAL=ON).";
  }

  // (see physics::Ocean)
  const bool ocean = initializationParameters.type == InitializationType::Ocean0 ||
                     initializationParameters.type == InitializationType::Ocean1 ||
                     initializationParameters.type == InitializationType::Ocean2;
  if (ocean && std::abs(wavePropagationParameters.gravitationalAcceleration - 9.81e-3) > 10e-15) {
    logError() << "Ocean scenario only supports g=9.81e-3 currently!";
  }

  parameterReader->warnDeprecated({"boundaries",
                                   "rffile",
                                   "inflowbound",
                                   "inflowboundpwfile",
                                   "inflowbounduin",
                                   "source110",
                                   "source15",
                                   "source1618",
                                   "source17",
                                   "source19",
                                   "spongelayer",
                                   "sponges",
                                   "analysis",
                                   "analysisfields",
                                   "debugging"});

  logInfo() << "SeisSol parameter file read successfully.";

  return SeisSolParameters{.cubeGenerator = cubeGeneratorParameters,
                           .drParameters = drParameters,
                           .initialization = initializationParameters,
                           .mesh = meshParameters,
                           .model = modelParameters,
                           .output = outputParameters,
                           .plasticity = plasticityParameters,
                           .runConfigs = runConfigs,
                           .source = sourceParameters,
                           .sponge = spongeParameters,
                           .timeMirror = timeMirrorParameters,
                           .timeStepping = timeSteppingParameters,
                           .wavePropagation = wavePropagationParameters};
}
} // namespace seissol::initializer::parameters
