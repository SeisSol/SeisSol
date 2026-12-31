// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_PARAMETERS_SEISSOLPARAMETERS_H_
#define SEISSOL_SRC_SIMULATION_PARAMETERS_SEISSOLPARAMETERS_H_

#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/MeshParameters.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "CubeGeneratorParameters.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/Equilibrium/EquilibriumParameters.h"
#include "Features/InitialConditions/InitializationParameters.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/SourceTerm/SourceParameters.h"
#include "Features/Sponge/SpongeParameters.h"
#include "Features/TimeMirror/ITMParameters.h"
#include "ModelParameters.h"
#include "OutputParameters.h"
#include "WavePropagation/WavePropagationParameters.h"

namespace seissol::initializer::parameters {

/// All parameters of a run, in the groups of the parts of SeisSol they belong to;
/// readSeisSolParameters() reads them from the parameter file.
struct SeisSolParameters {
  CubeGeneratorParameters cubeGenerator;
  DRParameters drParameters;
  EquilibriumParameters equilibrium;
  InitializationParameters initialization;
  MeshParameters mesh;
  ModelParameters model;
  OutputParameters output;
  PlasticityParameters plasticity;
  RunConfigs runConfigs;
  SourceParameters source;
  SpongeParameters sponge;
  ITMParameters timeMirror;
  TimeSteppingParameters timeStepping;
  WavePropagationParameters wavePropagation;
};

SeisSolParameters readSeisSolParameters(ParameterReader* parameterReader);
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_SIMULATION_PARAMETERS_SEISSOLPARAMETERS_H_
