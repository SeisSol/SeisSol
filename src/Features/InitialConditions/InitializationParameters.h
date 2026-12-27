// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_INITIALCONDITIONS_INITIALIZATIONPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_INITIALCONDITIONS_INITIALIZATIONPARAMETERS_H_

#include <Eigen/Dense>
#include <limits>
#include <string>
#include <vector>

namespace seissol::initializer::parameters {

/// The initial conditions by their names in the parameter file (`cictype`): a field that is known
/// in closed form (see Scenarios.h), or the one of an easi file (Easi).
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
  OceanSphere,
  PressureInjection,
  Easi
};

/// The initial condition of a run (section `inicondition`): its type, and the settings of all types
/// that have some.
struct InitializationParameters {
  InitializationType type{InitializationType::Zero};
  /// a point of the front of the travelling wave, or the center of the pressure injection [m]
  Eigen::Vector3d origin{Eigen::Vector3d::Zero()};
  /// the wave vector of the travelling and the planar wave [rad/m]; if it is zero, the planar wave
  /// takes (pi, pi, pi)
  Eigen::Vector3d kVec{Eigen::Vector3d::Zero()};
  /// the amplitudes of the modes of the travelling wave (see Planarwave): as many as quantities of
  /// the material of the configuration of the run
  std::vector<double> ampField;
  /// the pressure injection: magnitude * exp(-width * r^2), at the distance r from `origin`
  double magnitude{0.0};
  double width{std::numeric_limits<double>::infinity()};
  double radius{0.0};
  /// the wave number of the acoustic travelling wave with ITM [rad/m]
  double k{0.0};
  /// the easi file of every simulation of the run, the one of the first if not given
  std::vector<std::string> filenames;
  /// whether the easi files take the time `t` besides the coordinates
  bool hasTime{true};
  /// whether the cells start from zero, and the initial condition only serves the analytical
  /// boundaries and the analysis; without effect on an easi file
  bool avoidIC{false};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_INITIALCONDITIONS_INITIALIZATIONPARAMETERS_H_
