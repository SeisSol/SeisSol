// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_READPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_READPARAMETERS_H_

#include "Core/Common/InputAux.h"
#include "Core/Data/ParameterReader.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <Eigen/Dense>

namespace seissol::initializer::parameters {

enum class InitializationType : int {
  Zero,
  Planarwave,
  SuperimposedPlanarwave,
  Travelling,
  AcousticTravellingWithITM,
  Scholte,
  Snell,
  Ocean0,
  Ocean1,
  Ocean2,
  PressureInjection,
  Easi
};

struct InitializationParameters {
  InitializationType type{InitializationType::Zero};
  Eigen::Vector3d origin;
  Eigen::Vector3d kVec;
  Eigen::Vector<double, seissol::model::MaterialT::NumQuantities> ampField;
  double magnitude{};
  double width{};
  double k{};
  std::string filename;
  bool hasTime{false};
  bool avoidIC{false};
};

InitializationParameters readInitializationParameters(ParameterReader* baseReader);
} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_INITIALCONDITIONS_SETUP_READPARAMETERS_H_
