// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_INITIALIZER_PARAMETERS_SEISSOLPARAMETERS_H_
#define SEISSOL_SRC_INITIALIZER_PARAMETERS_SEISSOLPARAMETERS_H_

#include "CubeGeneratorParameters.h"
#include "DRParameters.h"
#include "DatafieldParameters.h"
#include "Expr/Program.h"
#include "InitializationParameters.h"
#include "LtsParameters.h"
#include "MeshParameters.h"
#include "ModelParameters.h"
#include "OutputParameters.h"
#include "ParameterReader.h"
#include "ScriptParameters.h"
#include "SourceParameters.h"

namespace seissol::initializer::parameters {

struct SeisSolParameters {
  CubeGeneratorParameters cubeGenerator;
  DatafieldParameters datafield;
  DRParameters drParameters;
  InitializationParameters initialization;
  MeshParameters mesh;
  ModelParameters model;
  OutputParameters output;
  ScriptParameters scripts;
  SourceParameters source;
  TimeSteppingParameters timeStepping;
};

SeisSolParameters readSeisSolParameters(ParameterReader* parameterReader);

/// How the scripts of a run compute (&scripts), and what it gives every script: g, as an input. The
/// run and its check set them before they read a script (expr::setScriptSettings()).
expr::ScriptSettings scriptSettingsOf(const SeisSolParameters& parameters);
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_INITIALIZER_PARAMETERS_SEISSOLPARAMETERS_H_
