// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ReadParameters.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/FaultOrientation.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"

#include <Eigen/Core>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer::parameters {

DRParameters readDRParameters(ParameterReader* baseReader, const RunConfigs& runConfigs) {
  using seissol::dr::misc::FrictionLawType;
  constexpr auto MaxNucleations = seissol::dr::MaxNucleations;

  const DRParameters defaults{};
  auto* reader = baseReader->readSubNode("dynamicrupture");

  const double xref = reader->readWithDefault("xref", defaults.referencePoint.x());
  const double yref = reader->readWithDefault("yref", defaults.referencePoint.y());
  const double zref = reader->readWithDefault("zref", defaults.referencePoint.z());
  const Eigen::Vector3d referencePoint = {xref, yref, zref};

  const auto refPointMethod = reader->readWithDefaultEnum<RefPointMethod>(
      "refpointmethod", defaults.refPointMethod, {RefPointMethod::Point, RefPointMethod::Normal});

  auto frictionLawType = reader->readWithDefaultEnum<FrictionLawType>(
      "fl",
      defaults.frictionLawType,
      {FrictionLawType::NoFault,
       FrictionLawType::LinearSlipWeakening,
       FrictionLawType::LinearSlipWeakeningLegacy,
       FrictionLawType::LinearSlipWeakeningBimaterial,
       FrictionLawType::LinearSlipWeakeningTPApprox,
       FrictionLawType::RateAndStateAgingLaw,
       FrictionLawType::RateAndStateSlipLaw,
       FrictionLawType::RateAndStateFastVelocityWeakening,
       FrictionLawType::ImposedSlipRatesYoffe,
       FrictionLawType::ImposedSlipRatesGaussian,
       FrictionLawType::ImposedSlipRatesDelta,
       FrictionLawType::RateAndStateSevereVelocityWeakening,
       FrictionLawType::RateAndStateAgingNucleation});
  if (frictionLawType == FrictionLawType::RateAndStateAgingNucleation) {
    logError() << "friction law 101 currently disabled";
  }
  if (frictionLawType == FrictionLawType::LinearSlipWeakeningLegacy) {
    logWarning() << "Using FL=2 for the linear slip weakening friction law is deprecated; consider "
                    "switching it to FL=16";
    frictionLawType = FrictionLawType::LinearSlipWeakening;
  }
  // the short form of a law with the regularization
  const bool isShortForm = frictionLawType == FrictionLawType::LinearSlipWeakeningBimaterial;
  const auto prakashCliftonRequested =
      reader->readWithDefault("prakashclifton", isShortForm || defaults.isPrakashCliftonOn);
  if (isShortForm) {
    if (!prakashCliftonRequested) {
      logError() << "FL = 6 is linear slip weakening with the regularization after Prakash and "
                    "Clifton, which prakashClifton = 0 turns off. Choose FL = 16 to have the law "
                    "without it.";
    }
    logInfo() << "FL=6 stands for linear slip weakening (FL=16) with prakashClifton=1.";
    frictionLawType = FrictionLawType::LinearSlipWeakening;
  }
  auto slipRateOutputType = reader->readWithDefaultEnum<SlipRateOutputType>(
      "sliprateoutputtype",
      defaults.slipRateOutputType,
      {SlipRateOutputType::VelocityDifference, SlipRateOutputType::TractionsAndFailure});
  if (seissol::dr::misc::imposesSlipRate(frictionLawType) and
      (slipRateOutputType == SlipRateOutputType::TractionsAndFailure)) {
    logWarning() << "SlipRateOutputType=1 is incompatible with imposed slip rates friction laws, "
                    "switching to SlipRateOutputType=0";
    slipRateOutputType = SlipRateOutputType::VelocityDifference;
  }
  const auto thermalPressureRequested =
      reader->readWithDefault("thermalpress", defaults.isThermalPressureOn);
  const auto dilatancyRequested = reader->readWithDefault("dilatancy", defaults.isDilatancyOn);
  const auto viscousFlowRequested =
      reader->readWithDefault("viscousflow", defaults.isViscousFlowOn);
  const auto nonlinearDampingRequested =
      reader->readWithDefault("nonlinearradiationdamping", defaults.isNonlinearDampingOn);
  const auto roughnessDragRequested =
      reader->readWithDefault("roughnessdrag", defaults.isRoughnessDragOn);
  const auto openingRequested = reader->readWithDefault("faultopening", defaults.isOpeningOn);
  const auto healingThreshold =
      reader->readWithDefault("lsw_healingthreshold", defaults.healingThreshold);
  using seissol::dr::misc::StrengthNormalStress;
  const auto strengthNormalStressRequested =
      reader->readWithDefaultStringEnum<StrengthNormalStress>(
          "strengthnormalstress",
          defaults.strengthNormalStress,
          {{"point", StrengthNormalStress::Point},
           {"average", StrengthNormalStress::Average},
           {"linear", StrengthNormalStress::Linear}});
  constexpr std::uint32_t MaxWeightExponent = 2;
  const auto strengthNormalStressWeightExponent = reader->readWithDefault(
      "strengthnormalstressweightexponent", defaults.strengthNormalStressWeightExponent);
  if (strengthNormalStressWeightExponent > MaxWeightExponent) {
    logError() << utils::nospace << "strengthNormalStressWeightExponent has to be 0, 1 or 2, not "
               << strengthNormalStressWeightExponent << ".";
  }
  using seissol::dr::misc::StrengthPorePressure;
  const auto strengthPorePressure = reader->readWithDefaultStringEnum<StrengthPorePressure>(
      "strengthporepressure",
      defaults.strengthPorePressure,
      {{"mean", StrengthPorePressure::Mean}, {"maximum", StrengthPorePressure::Maximum}});
  const auto nucleationCount = reader->readWithDefault("nucleationcount", defaults.nucleationCount);
  if (nucleationCount > MaxNucleations) {
    logError() << "You requested more nucleations than supported by this build of SeisSol. Either "
                  "adjust that yourself, or complain to the developers. :)";
  }
  std::array<double, MaxNucleations> t0{};
  std::array<double, MaxNucleations> s0{};
  for (std::uint32_t i = 0; i < nucleationCount; ++i) {
    const std::string t0name = i == 0 ? "t_0" : ("t" + std::to_string(i + 1) + "_0");
    t0[i] = reader->readWithDefault(t0name, defaults.t0[i]);
    const std::string s0name = i == 0 ? "s_0" : ("s" + std::to_string(i + 1) + "_0");
    s0[i] = reader->readWithDefault(s0name, defaults.s0[i]);
  }
  const auto tpProxyExponent = reader->readWithDefault("tpproxyexponent", defaults.tpProxyExponent);

  const auto stateResampling = reader->readWithDefaultStringEnum<StateResampling>(
      "stateresampling",
      defaults.stateResampling,
      {{"full", StateResampling::Full}, {"none", StateResampling::None}});
  if (stateResampling == StateResampling::None &&
      (frictionLawType == FrictionLawType::LinearSlipWeakening ||
       frictionLawType == FrictionLawType::RateAndStateFastVelocityWeakening)) {
    logInfo() << "The increments of the state variable on the fault are not resampled.";
  }

  const auto frictionTimeRule = reader->readWithDefaultStringEnum<FrictionTimeRule>(
      "frictiontimerule",
      defaults.frictionTimeRule,
      {{"box", FrictionTimeRule::Box}, {"collocation", FrictionTimeRule::Collocation}});
  const auto frictionTimeSweeps =
      reader->readWithDefault("frictiontimesweeps", defaults.frictionTimeSweeps);
  if (frictionTimeSweeps == 0) {
    logError() << "frictionTimeSweeps must be at least one.";
  }

  const bool isRateAndState =
      (frictionLawType == FrictionLawType::RateAndStateAgingLaw) or
      (frictionLawType == FrictionLawType::RateAndStateSlipLaw) or
      (frictionLawType == FrictionLawType::RateAndStateSevereVelocityWeakening) or
      (frictionLawType == FrictionLawType::RateAndStateFastVelocityWeakening);

  const bool isSlipWeakening = (frictionLawType == FrictionLawType::LinearSlipWeakening) or
                               (frictionLawType == FrictionLawType::LinearSlipWeakeningTPApprox);

  // the approximation of the thermal pressurization is a law of its own, which does not take the
  // full one in addition
  const bool takesThermalPressure =
      isRateAndState or
      (isSlipWeakening and frictionLawType != FrictionLawType::LinearSlipWeakeningTPApprox);

  // for the laws that do not take a term, see the checks further down
  const bool isThermalPressureOn = thermalPressureRequested && takesThermalPressure;
  const bool isDilatancyOn = dilatancyRequested && isRateAndState;
  const bool isViscousFlowOn = viscousFlowRequested && isRateAndState;
  const bool isNonlinearDampingOn = nonlinearDampingRequested && isSlipWeakening;
  const bool hasStrength = isRateAndState || isSlipWeakening;
  const bool isPrakashCliftonOn = prakashCliftonRequested && hasStrength;
  const bool isRoughnessDragOn = roughnessDragRequested && hasStrength;
  const bool isOpeningOn = openingRequested && hasStrength;
  const auto strengthNormalStress =
      hasStrength ? strengthNormalStressRequested : StrengthNormalStress::Point;

  const auto rsF0 = reader->readIfRequired<double>("rs_f0", isRateAndState);
  const auto rsB = reader->readIfRequired<double>("rs_b", isRateAndState);
  const auto rsSr0 = reader->readIfRequired<double>("rs_sr0", isRateAndState);
  const auto rsInitialSlipRate1 = reader->readIfRequired<double>("rs_inisliprate1", isRateAndState);
  const auto rsInitialSlipRate2 = reader->readIfRequired<double>("rs_inisliprate2", isRateAndState);

  const auto muW = reader->readIfRequiredAlternatives<double>(
      {"rs_muw", "mu_w"}, frictionLawType == FrictionLawType::RateAndStateFastVelocityWeakening);

  const auto thermalDiffusivity = reader->readIfRequiredAlternatives<double>(
      {"tp_thermaldiffusivity", "alpha_th"}, isThermalPressureOn);
  const auto heatCapacity =
      reader->readIfRequiredAlternatives<double>({"tp_heatcapacity", "rho_c"}, isThermalPressureOn);
  const auto undrainedTPResponse = reader->readIfRequiredAlternatives<double>(
      {"tp_undrainedtpresponse", "tp_lambda"}, isThermalPressureOn);
  const auto initialTemperature =
      reader->readIfRequiredAlternatives<double>({"tp_initemp", "initemp"}, isThermalPressureOn);
  const auto initialPressure = reader->readIfRequiredAlternatives<double>(
      {"tp_inipressure", "inipressure"}, isThermalPressureOn);

  // the temperature that it needs is the one of the shear zone of the thermal pressurization
  const auto weakeningTemperatureRequested = reader->read<double>("rs_weakeningtemp");
  const bool takesWeakeningTemperature =
      isThermalPressureOn && frictionLawType == FrictionLawType::RateAndStateFastVelocityWeakening;
  const auto weakeningTemperature =
      takesWeakeningTemperature
          ? weakeningTemperatureRequested.value_or(defaults.weakeningTemperature)
          : defaults.weakeningTemperature;
  if (takesWeakeningTemperature && !(weakeningTemperature > initialTemperature)) {
    logError() << "The weakening temperature rs_weakeningTemp =" << weakeningTemperature
               << "K has to be higher than the initial temperature tp_iniTemp ="
               << initialTemperature << "K of the fault.";
  }

  const auto weakeningExponentRequested = reader->read<double>("rs_weakeningexponent");
  const bool takesWeakeningExponent =
      frictionLawType == FrictionLawType::RateAndStateFastVelocityWeakening;
  const auto weakeningExponent =
      takesWeakeningExponent ? weakeningExponentRequested.value_or(defaults.weakeningExponent)
                             : defaults.weakeningExponent;
  if (weakeningExponent != 1 && weakeningExponent != 0.5) {
    logError() << "The exponent rs_weakeningExponent =" << weakeningExponent
               << "of the fast velocity weakening has to be 1, or 0.5 for a fault whose contacts "
                  "melt.";
  }

  const auto dilatancyStorage = reader->readIfRequired<double>("dil_storage", isDilatancyOn);
  const auto dilatancyReferenceSlipRate =
      reader->readIfRequired<double>("dil_referencesliprate", isDilatancyOn);
  const bool isDilatancyValid = dilatancyStorage > 0 && std::isfinite(dilatancyStorage) &&
                                dilatancyReferenceSlipRate > 0 &&
                                std::isfinite(dilatancyReferenceSlipRate);
  if (isDilatancyOn && !isDilatancyValid) {
    logError() << "The dilatancy of the shear zone needs a storage dil_storage and a slip rate "
                  "dil_referenceSlipRate that are positive, instead of"
               << dilatancyStorage << "and" << dilatancyReferenceSlipRate << ".";
  }

  const auto flowReferenceSlipRate =
      reader->readIfRequired<double>("flow_referencesliprate", isViscousFlowOn);
  const bool isFlowRateValid = flowReferenceSlipRate > 0 && std::isfinite(flowReferenceSlipRate);
  if (isViscousFlowOn && !isFlowRateValid) {
    logError() << "The flow of the shear zone needs a slip rate flow_referenceSlipRate that is "
                  "positive, instead of"
               << flowReferenceSlipRate << ".";
  }

  const auto vStar =
      reader->readIfRequiredAlternatives<double>({"pc_vstar", "v_star"}, isPrakashCliftonOn);
  const auto prakashLength =
      reader->readIfRequiredAlternatives<double>({"pc_prakashlength", "l"}, isPrakashCliftonOn);
  // both zero would leave open what a fault at rest does; a length of zero alone makes the strength
  // follow at once
  const bool isRegularizationValid = vStar >= 0 && std::isfinite(vStar) && prakashLength >= 0 &&
                                     std::isfinite(prakashLength) && vStar + prakashLength > 0;
  if (isPrakashCliftonOn && !isRegularizationValid) {
    logError() << "The regularization after Prakash and Clifton needs a slip rate pc_vStar and a "
                  "slip pc_prakashLength that are not negative, and not both zero, instead of"
               << vStar << "and" << prakashLength << ".";
  }

  const auto dampingExponent = reader->readIfRequired<double>("nrd_exponent", isNonlinearDampingOn);
  const bool isExponentValid = dampingExponent >= 1.0 && std::isfinite(dampingExponent);
  if (isNonlinearDampingOn && !isExponentValid) {
    logError() << "The exponent of the nonlinear radiation damping, nrd_exponent, is"
               << dampingExponent << ", but it must be at least one.";
  }

  const auto faultFileName = reader->readPath("modelfilename");

  std::vector<std::optional<std::string>> faultFileNames(runConfigs.simulationCount);

  bool isDynamicRuptureEnabled = false;

  if (!faultFileName.value_or("").empty()) {
    faultFileNames[0] = faultFileName.value();
    isDynamicRuptureEnabled = true;
  }

  for (std::size_t i = 0; i < faultFileNames.size(); ++i) {
    const auto ownFileName = reader->readPath("modelfilename" + std::to_string(i));
    if (!ownFileName.value_or("").empty()) {
      faultFileNames[i] = ownFileName.value();
      isDynamicRuptureEnabled = true;
    }
  }

  // allow switching off the DR like that (but take `enabled=1` as default for compatibility)
  const auto explicitEnabled = reader->read<bool>("enabled");
  isDynamicRuptureEnabled &= explicitEnabled.value_or(true);
  if (isDynamicRuptureEnabled && !faultFileNames[0].has_value()) {
    logError() << "The first simulation has no fault file, which the others without one of their "
                  "own would take: give ModelFileName or ModelFileName0.";
  }

  // a run without the thermal pressurization that was asked for would pass for one with it
  if (isDynamicRuptureEnabled && thermalPressureRequested && !takesThermalPressure) {
    logError() << utils::nospace
               << "Thermal pressurization (thermalPress = 1) needs a rate-and-state friction law "
                  "(FL = 3, 4, 7 or 103) or linear slip weakening (FL = 16) and does not "
                  "go together with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set thermalPress = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && weakeningTemperatureRequested.has_value() &&
      !takesWeakeningTemperature) {
    logError()
        << utils::nospace
        << "The weakening temperature rs_weakeningTemp needs the rate-and-state friction law "
           "with fast velocity weakening (FL = 103), and the thermal pressurization "
           "(thermalPress = 1), which computes the temperature of the shear zone. This run "
           "has "
        << seissol::dr::misc::frictionLawName(frictionLawType)
        << " (FL = " << static_cast<int>(frictionLawType) << ") "
        << (isThermalPressureOn ? "with" : "without") << " thermal pressurization.";
  }
  if (isDynamicRuptureEnabled && weakeningExponentRequested.has_value() &&
      !takesWeakeningExponent) {
    logError() << utils::nospace
               << "The exponent rs_weakeningExponent belongs to the rate-and-state friction law "
                  "with fast velocity weakening (FL = 103). This run has "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType) << ").";
  }
  if (isDynamicRuptureEnabled && dilatancyRequested && !isRateAndState) {
    logError() << utils::nospace
               << "The dilatancy of the shear zone (dilatancy = 1) needs a rate-and-state friction "
                  "law (FL = 3, 4, 7 or 103) and does not go together with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set dilatancy = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && nonlinearDampingRequested && !isSlipWeakening) {
    logError() << utils::nospace
               << "The nonlinear radiation damping (nonlinearRadiationDamping = 1) needs a linear "
                  "slip weakening friction law (FL = 16 or 1058) and has no effect with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set nonlinearRadiationDamping = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && strengthNormalStressRequested != StrengthNormalStress::Point &&
      !hasStrength) {
    logError()
        << utils::nospace
        << "The strength takes the normal stress as a fit over the faces of the fault "
           "(strengthNormalStress = 'average' or 'linear') only with a friction law that has "
           "a strength, and not with "
        << seissol::dr::misc::frictionLawName(frictionLawType)
        << " (FL = " << static_cast<int>(frictionLawType)
        << "). Set strengthNormalStress = 'point', or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && strengthPorePressure != StrengthPorePressure::Mean &&
      !hasStrength) {
    logError()
        << utils::nospace
        << "The strength takes the larger pore pressure of both sides of the fault "
           "(strengthPorePressure = 'maximum') only with a friction law that has a strength, and "
           "not with "
        << seissol::dr::misc::frictionLawName(frictionLawType)
        << " (FL = " << static_cast<int>(frictionLawType)
        << "). Set strengthPorePressure = 'mean', or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && prakashCliftonRequested && !hasStrength) {
    logError() << utils::nospace
               << "The regularization after Prakash and Clifton (prakashClifton = 1) needs a "
                  "friction law that has a strength (FL = 16, 1058, 3, 4, 7 or 103) and has no "
                  "effect with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set prakashClifton = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && viscousFlowRequested && !isRateAndState) {
    logError() << utils::nospace
               << "The flow of the shear zone (viscousFlow = 1) needs a friction law of rate and "
                  "state (FL = 3, 4, 7 or 103) and has no effect with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set viscousFlow = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && isViscousFlowOn && isPrakashCliftonOn) {
    logError() << "The flow of the shear zone (viscousFlow = 1) does not go together with the "
                  "regularization after Prakash and Clifton (prakashClifton = 1). Set one of the "
                  "two to 0.";
  }
  if (isDynamicRuptureEnabled && roughnessDragRequested && !hasStrength) {
    logError() << utils::nospace
               << "The drag of the roughness of the faults (roughnessDrag = 1) needs a friction "
                  "law that has a strength (FL = 16, 1058, 3, 4, 7 or 103) and has no effect with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set roughnessDrag = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && isRoughnessDragOn &&
      frictionTimeRule == FrictionTimeRule::Collocation) {
    logError() << "The drag of the roughness of the faults (roughnessDrag = 1) takes the slip at "
                  "the start of every sub-step, and does not go together with the slip rate as a "
                  "polynomial in time (frictionTimeRule = 'collocation'). Set frictionTimeRule = "
                  "'box'.";
  }
  const bool canOpen = isRateAndState || frictionLawType == FrictionLawType::LinearSlipWeakening;
  if (isDynamicRuptureEnabled && openingRequested && !canOpen) {
    logError() << utils::nospace
               << "Faults that open (faultOpening = 1) need linear slip weakening (FL = 16) or a "
                  "friction law of rate and state (FL = 3, 4, 7 or 103) and do not go together "
                  "with "
               << seissol::dr::misc::frictionLawName(frictionLawType)
               << " (FL = " << static_cast<int>(frictionLawType)
               << "). Set faultOpening = 0, or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && isOpeningOn) {
    // each of these keeps a traction across the gap, or needs the normal stress to be known ahead
    const std::array<std::pair<bool, std::string>, 4> others{
        {{isPrakashCliftonOn, "prakashClifton = 1"},
         {isNonlinearDampingOn, "nonlinearRadiationDamping = 1"},
         {isRoughnessDragOn, "roughnessDrag = 1"},
         {frictionTimeRule == FrictionTimeRule::Collocation, "frictionTimeRule = 'collocation'"}}};
    for (const auto& [isOn, setting] : others) {
      if (isOn) {
        logError() << utils::nospace << "Faults that open (faultOpening = 1) do not go together "
                   << "with " << setting << ". Leave one of the two out.";
      }
    }
  }
  const bool canCollocateInTime =
      (frictionLawType == FrictionLawType::LinearSlipWeakening or
       frictionLawType == FrictionLawType::LinearSlipWeakeningTPApprox) and
      not isThermalPressureOn and not isPrakashCliftonOn;
  if (isDynamicRuptureEnabled && frictionTimeRule == FrictionTimeRule::Collocation &&
      !canCollocateInTime) {
    logError()
        << utils::nospace
        << "The slip rate as a polynomial in time (frictionTimeRule = 'collocation') needs "
           "linear slip weakening without regularization and without thermal pressurization "
           "(FL = 16 or 1058, prakashClifton = 0, thermalPress = 0) and does not go together "
           "with "
        << seissol::dr::misc::frictionLawName(frictionLawType)
        << " (FL = " << static_cast<int>(frictionLawType)
        << ", prakashClifton = " << (isPrakashCliftonOn ? 1 : 0)
        << ", thermalPress = " << (isThermalPressureOn ? 1 : 0)
        << "). Set frictionTimeRule = 'box', or choose another friction law.";
  }
  if (isDynamicRuptureEnabled && strengthNormalStress != StrengthNormalStress::Point) {
    for (const auto config : runConfigs.configs()) {
      const bool isFitted = dispatchConfig(
          config, [](auto cfg) { return seissol::dr::CanFitNormalStress<decltype(cfg)>; });
      if (!isFitted) {
        logWarning() << "The strength of the fault takes the normal stress at each point in the"
                     << "configuration" << configName(configValue(config))
                     << "since its impedance couples the normal stress to the slip rate;"
                     << "strengthNormalStress has no effect there.";
      }
    }
  }

  auto* outputReader = baseReader->readSubNode("output");
  const bool isFrictionEnergyRequired =
      outputReader->readWithDefault("energyoutput", defaults.isFrictionEnergyRequired);
  const bool energiesFromAcrossFaultVelocities = outputReader->readWithDefault(
      "faultenergiesfromacrossfaultvelocities", defaults.energiesFromAcrossFaultVelocities);

  auto* abortCriteriaReader = baseReader->readSubNode("abortcriteria");
  const auto terminatorSlipRateThreshold = abortCriteriaReader->readWithDefault(
      "terminatorslipratethreshold", defaults.terminatorSlipRateThreshold);
  const auto terminatorMaxTimePostRupture = abortCriteriaReader->readWithDefault(
      "terminatormaxtimepostrupture", std::numeric_limits<double>::max());
  // the terminator is off by default, i.e. with the largest double, which is finite
  const bool isCheckAbortCriteraEnabled =
      terminatorMaxTimePostRupture < std::numeric_limits<double>::max();

  const double etaDamp = [&] {
    const auto dampRead1 = reader->read<double>("etadamp");
    if (dampRead1.has_value()) {
      return dampRead1.value();
    } else {
      const auto dampRead2 = reader->read<double>("etahack");
      const auto dampRead3 = outputReader->read<double>("etahack");
      if (dampRead2.has_value() || dampRead3.has_value()) {
        logWarning()
            << "The name \"etahack\" is deprecated and may be "
               "removed in a future version of SeisSol. Put the parameter into the dynamicrupture "
               "section instead and name it \"etadamp\" instead.";
      }
      return dampRead2.value_or(dampRead3.value_or(defaults.etaDamp));
    }
  }();

  const auto etaDampEnd =
      reader->read<double>("etadampend")
          .value_or(reader->read<double>("etastop").value_or(defaults.etaDampEnd));

  const auto rsMaxNumberSlipRateUpdates =
      reader->readWithDefault("rsmaxsliprateupdates", defaults.rsMaxNumberSlipRateUpdates);
  const auto rsNumberStateVariableUpdates =
      reader->readWithDefault("rsstateupdates", defaults.rsNumberStateVariableUpdates);
  const auto rsSlipRateTolerance =
      reader->readWithDefault("rsslipratetolerance", defaults.rsSlipRateTolerance);
  const auto rsStateTolerance =
      reader->readWithDefault("rsstatetolerance", defaults.rsStateTolerance);

  // The grid spans a fixed wavenumber per point, so the count decides how far into the diffusive
  // tail the integration reaches: the smallest resolved wavenumber is
  // TpMaxWaveNumber * exp(-TpLogDz * (tpGridPoints - 1)).
  const auto tpGridPoints = reader->readWithDefault("tp_gridpoints", defaults.tpGridPoints);
  if (tpGridPoints == 0) {
    logError() << "tp_gridpoints must be at least one.";
  }

  reader->warnDeprecated({"rf_output_on",
                          "backgroundtype",
                          "gpwise",
                          "magnitude_output_on",
                          "energy_rate_output_on",
                          "energy_rate_printtimeinterval"});

  return DRParameters{.isDynamicRuptureEnabled = isDynamicRuptureEnabled,
                      .isThermalPressureOn = isThermalPressureOn,
                      .isNonlinearDampingOn = isNonlinearDampingOn,
                      .isPrakashCliftonOn = isPrakashCliftonOn,
                      .isDilatancyOn = isDilatancyOn,
                      .isViscousFlowOn = isViscousFlowOn,
                      .isRoughnessDragOn = isRoughnessDragOn,
                      .isOpeningOn = isOpeningOn,
                      .isFrictionEnergyRequired = isFrictionEnergyRequired,
                      .isCheckAbortCriteraEnabled = isCheckAbortCriteraEnabled,
                      .energiesFromAcrossFaultVelocities = energiesFromAcrossFaultVelocities,
                      .refPointMethod = refPointMethod,
                      .slipRateOutputType = slipRateOutputType,
                      .frictionLawType = frictionLawType,
                      .healingThreshold = healingThreshold,
                      .strengthNormalStress = strengthNormalStress,
                      .strengthNormalStressWeightExponent = strengthNormalStressWeightExponent,
                      .strengthPorePressure = strengthPorePressure,
                      .t0 = t0,
                      .s0 = s0,
                      .stateResampling = stateResampling,
                      .frictionTimeRule = frictionTimeRule,
                      .frictionTimeSweeps = frictionTimeSweeps,
                      .tpProxyExponent = tpProxyExponent,
                      .rsF0 = rsF0,
                      .rsB = rsB,
                      .rsSr0 = rsSr0,
                      .rsInitialSlipRate1 = rsInitialSlipRate1,
                      .rsInitialSlipRate2 = rsInitialSlipRate2,
                      .muW = muW,
                      .weakeningExponent = weakeningExponent,
                      .thermalDiffusivity = thermalDiffusivity,
                      .heatCapacity = heatCapacity,
                      .undrainedTPResponse = undrainedTPResponse,
                      .initialTemperature = initialTemperature,
                      .weakeningTemperature = weakeningTemperature,
                      .initialPressure = initialPressure,
                      .dilatancyStorage = dilatancyStorage,
                      .dilatancyReferenceSlipRate = dilatancyReferenceSlipRate,
                      .flowReferenceSlipRate =
                          isViscousFlowOn ? flowReferenceSlipRate : defaults.flowReferenceSlipRate,
                      .vStar = vStar,
                      .prakashLength = prakashLength,
                      .dampingExponent = dampingExponent,
                      .faultFileNames = faultFileNames,
                      .referencePoint = referencePoint,
                      .terminatorSlipRateThreshold = terminatorSlipRateThreshold,
                      .etaDamp = etaDamp,
                      .etaDampEnd = etaDampEnd,
                      .nucleationCount = nucleationCount,
                      .rsMaxNumberSlipRateUpdates = rsMaxNumberSlipRateUpdates,
                      .rsNumberStateVariableUpdates = rsNumberStateVariableUpdates,
                      .rsSlipRateTolerance = rsSlipRateTolerance,
                      .rsStateTolerance = rsStateTolerance,
                      .tpGridPoints = tpGridPoints};
}
} // namespace seissol::initializer::parameters
