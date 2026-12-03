// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_PARAMETERS_MODELPARAMETERS_H_
#define SEISSOL_SRC_SIMULATION_PARAMETERS_MODELPARAMETERS_H_

#include "Core/Data/ParameterReader.h"

#include <string>

namespace seissol::initializer::parameters {

enum class ReflectionType { BothWaves = 1, BothWavesVelocity, Pwave, Swave };

struct ITMParameters {
  bool itmEnabled{false};
  double itmStartingTime{0.0};
  double itmDuration{0.0};
  double itmVelocityScalingFactor{1.0};
  ReflectionType itmReflectionType{ReflectionType::BothWaves};
};

enum class NumericalFlux { Godunov, Rusanov };

std::string fluxToString(NumericalFlux flux);

struct ModelParameters {
  bool hasBoundaryFile{false};
  bool plasticity{false};
  bool plasticityPointwise{true};
  std::unordered_set<int> plasticityDisabledGroups;
  bool useCellHomogenizedMaterial{true};
  // sample the material at the nodal points of the volume basis, in addition to
  // the single material obtained per cell
  bool materialNodal{false};
  double freqCentral{};
  double freqRatio{1.0};
  double gravitationalAcceleration{};
  double tv{};
  std::string boundaryFileName;
  std::string materialFileName;
  std::vector<std::string> plasticityFileNames;
  ITMParameters itmParameters;
  NumericalFlux flux{NumericalFlux::Godunov};
  NumericalFlux fluxNearFault{NumericalFlux::Godunov};
  // a cell whose impedances spread by more than this ratio over the points its material is
  // sampled at is weight-adjusted (see WeightAdjustable); zero where no cell is
  double weightAdjustedRatio{0.0};
  // and where its impedances, less their projection onto the polynomials of one degree below the
  // cell's, still spread by more than this ratio (see ImpedanceJump); one or less where every cell
  // whose impedances spread as much is
  double weightAdjustedJumpRatio{2.0};
};

ModelParameters readModelParameters(ParameterReader* baseReader);
ITMParameters readITMParameters(ParameterReader* baseReader);
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_SIMULATION_PARAMETERS_MODELPARAMETERS_H_
