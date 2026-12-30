// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_DRPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_DRPARAMETERS_H_

#include "Core/Geometry/FaultOrientation.h"
#include "Features/DynamicRupture/Typedefs.h"

#include <Eigen/Dense>
#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace seissol::initializer::parameters {

/// Where the outputs on the faults take the slip rate from (parameter `sliprateoutputtype`): the
/// difference of the velocities on both sides of the fault, or the friction law.
enum class SlipRateOutputType : int {
  VelocityDifference = 0,
  TractionsAndFailure = 1,
};

/// What a friction law does with the increments of its state variable before it adds them. Only
/// linear slip weakening (FL 2, 16) and fast velocity weakening (FL 103) resample them.
enum class StateResampling : int {
  /// adds them as they are, each point for itself
  None = 0,
  /// projects them onto the polynomials of the face
  Full = 1,
};

/// How a friction law integrates the slip rate over a time step, whose friction it solves at a few
/// time points, those of a Gauss quadrature. All laws have the first rule, and only linear slip
/// weakening (FL 2, 16, 1058) without thermal pressurization has the second one, too.
enum class FrictionTimeRule : int {
  /// The slip rate of a time point holds from the time point before to it (for the last one, to the
  /// end of the step), and the strength at a time point takes the slip that the points before
  /// leave.
  /// Of first order in the distance of the points.
  Box = 0,
  /// The slip rate is the polynomial through its values at the time points, and the strength at a
  /// time point takes the slip there. Of the order of the scheme.
  Collocation = 1,
};

/// The parameters of the faults of a run, as readDRParameters() takes them from the parameter file,
/// most from its section `dynamicrupture`; in SI units. The initial pressure is that of thermal
/// pressurization, negative like a compression. The friction solvers take what they need from
/// FrictionLawParameters, in the reals of their configuration.
struct DRParameters {
  bool isDynamicRuptureEnabled{true};
  bool isThermalPressureOn{false};
  bool isNonlinearDampingOn{false};
  /// the regularization after Prakash and Clifton (see dr::friction_law::prakash_clifton), with
  /// vStar and prakashLength
  bool isPrakashCliftonOn{false};
  /// whether the slip opens pores in the shear zone (see dr::friction_law::dilatancy), with
  /// dilatancyStorage and dilatancyReferenceSlipRate
  bool isDilatancyOn{false};
  /// whether the shear zone flows where that takes less traction than its friction (see
  /// dr::friction_law::viscous_flow), with flowReferenceSlipRate
  bool isViscousFlowOn{false};
  /// whether the roughness of the faults drags on their slip (see dr::friction_law::drag)
  bool isRoughnessDragOn{false};
  /// whether the faults open where they are pulled apart (see dr::friction_law::opening)
  bool isOpeningOn{false};
  bool isFrictionEnergyRequired{false};
  bool isCheckAbortCriteraEnabled{false};
  bool energiesFromAcrossFaultVelocities{false};
  RefPointMethod refPointMethod{RefPointMethod::Point};
  SlipRateOutputType slipRateOutputType{SlipRateOutputType::TractionsAndFailure};
  seissol::dr::misc::FrictionLawType frictionLawType{seissol::dr::misc::FrictionLawType::NoFault};
  double healingThreshold{-1.0};
  /// where the strength takes the normal stress of the waves from, and the exponent of the further
  /// weight that the points have if it is a fit over the face
  seissol::dr::misc::StrengthNormalStress strengthNormalStress{
      seissol::dr::misc::StrengthNormalStress::Point};
  std::uint32_t strengthNormalStressWeightExponent{0};
  /// which pore pressure the strength takes where a fault holds back the pore fluid
  seissol::dr::misc::StrengthPorePressure strengthPorePressure{
      seissol::dr::misc::StrengthPorePressure::Mean};
  std::array<double, seissol::dr::MaxNucleations> t0{};
  std::array<double, seissol::dr::MaxNucleations> s0{};
  StateResampling stateResampling{StateResampling::Full};
  FrictionTimeRule frictionTimeRule{FrictionTimeRule::Box};
  /// with FrictionTimeRule::Collocation: how often a step runs over its time points, at least once;
  /// what this leaves of the error falls with one order more in the length of the step each time
  std::uint32_t frictionTimeSweeps{2};
  double tpProxyExponent{1.0 / 3.0};
  double rsF0{0.0};
  double rsB{0.0};
  double rsSr0{0.0};
  double rsInitialSlipRate1{0.0};
  double rsInitialSlipRate2{0.0};
  double muW{0.0};
  /// The exponent with which the friction of fast velocity weakening falls to muW while the slip
  /// rate grows: 1, or 1/2 for a fault whose contacts melt (see
  /// dr::friction_law::rs::FlashHeatingCurve).
  double weakeningExponent{1.0};
  double thermalDiffusivity{0.0};
  double heatCapacity{0.0};
  double undrainedTPResponse{0.0};
  double initialTemperature{0.0};
  /// The temperature (K) at which the contacts weaken by flashes of heat; the slip rate where the
  /// fault weakens falls as the shear zone warms up towards it (see
  /// dr::friction_law::rs::FlashTemperature). Infinite if the slip rate stays.
  double weakeningTemperature{std::numeric_limits<double>::infinity()};
  double initialPressure{0.0};
  /// The storage of the shear zone, i.e. how much its porosity grows per unit of pressure (1/Pa),
  /// and the slip rate (m/s) in whose steady state its porosity starts.
  double dilatancyStorage{0.0};
  double dilatancyReferenceSlipRate{0.0};
  /// the slip rate (m/s) at which the shear zone flows under the flow stress of the fault files
  double flowReferenceSlipRate{1.0};
  /// The slip rate (m/s) and the slip (m) of the regularization after Prakash and Clifton: the
  /// strength forgets the past over the slip prakashLength, or at rest within the time
  /// prakashLength / vStar.
  double vStar{0.0};
  double prakashLength{0.0};
  /// the exponent of the nonlinear radiation damping (see dr::friction_law::nrd::Damping); not to
  /// be confused with etaDamp, which scales the impedance of the fault in the normal direction
  double dampingExponent{1.0};
  // the fault file of every simulation of the run; those without one of their own take the first
  std::vector<std::optional<std::string>> faultFileNames;
  Eigen::Vector3d referencePoint{Eigen::Vector3d::Zero()};
  double terminatorSlipRateThreshold{std::numeric_limits<double>::max()};
  double etaDamp{1.0};
  double etaDampEnd{std::numeric_limits<double>::infinity()};
  std::uint32_t nucleationCount{1};
  std::uint32_t rsMaxNumberSlipRateUpdates{60};
  std::uint32_t rsNumberStateVariableUpdates{10};
  double rsSlipRateTolerance{1e-8};
  double rsStateTolerance{1e-8};
  /// points on the logarithmic wavenumber grid the thermal pressurization is integrated on
  std::uint32_t tpGridPoints{seissol::dr::misc::DefaultTpGridPoints};
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_DRPARAMETERS_H_
