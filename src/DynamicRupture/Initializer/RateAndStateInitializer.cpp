// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RateAndStateInitializer.h"

#include "DynamicRupture/FrictionLaws/TPCommon.h"
#include "DynamicRupture/Initializer/BaseDRInitializer.h"
#include "DynamicRupture/Misc.h"
#include "Initializer/Parameters/DRParameters.h"
#include "Kernels/Precision.h"
#include "Memory/Descriptor/DynamicRupture.h"
#include "Memory/Tree/Layer.h"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <set>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utils/logger.h>
#include <vector>

namespace seissol::dr::initializer {
void RateAndStateInitializer::initializeFault(DynamicRupture::Storage& drStorage) {
  BaseDRInitializer::initializeFault(drStorage);

  const auto rsF0ParamName = faultNameAlternatives({"rs_f0", "RS_f0"});
  const auto rsMuWParamName = faultNameAlternatives({"rs_muw", "RS_muw"});
  const auto rsBParamName = faultNameAlternatives({"rs_b", "RS_b"});

  const auto rsF0Param = !faultProvides(rsF0ParamName);
  const auto rsMuWParam = !faultProvides(rsMuWParamName);
  const auto rsBParam = !faultProvides(rsBParamName);

  logInfo() << "RS parameter source (1 == from parameter file, 0 == from easi file): f0"
            << rsF0Param << "- muW" << rsMuWParam << "- b" << rsBParam;

  for (auto& layer : drStorage.leaves(Ghost)) {

    auto* dynStressTimePending = layer.var<LTSRateAndState::DynStressTimePending>();
    real(*slipRate1)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::SlipRate1>();
    real(*slipRate2)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::SlipRate2>();
    real(*mu)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::Mu>();

    real(*stateVariable)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::StateVariable>();
    const real(*rsSl0)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::RsSl0>();
    const real(*rsA)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::RsA>();

    auto* rsF0 = layer.var<LTSRateAndState::RsF0>();
    auto* rsMuW = layer.var<LTSRateAndState::RsMuW>();
    auto* rsB = layer.var<LTSRateAndState::RsB>();

    auto* initialStressInFaultCS = layer.var<LTSRateAndState::InitialStressInFaultCS>();
    const auto* initialPressure = layer.var<LTSRateAndState::InitialPressure>();

    const real initialSlipRate =
        misc::magnitude(drParameters_->rsInitialSlipRate1, drParameters_->rsInitialSlipRate2);
    // the friction law acts on the effective normal stress, from which the pore pressure of a
    // porous medium takes a part, and thermal pressurization that of the shear zone; the latter
    // starts at tp_iniPressure
    const double initialPorePressure =
        drParameters_->isThermalPressureOn ? drParameters_->initialPressure : 0.0;

    using namespace dr::misc::quantity_indices;
    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints; ++pointIndex) {
        dynStressTimePending[ltsFace][pointIndex] = true;
        slipRate1[ltsFace][pointIndex] = drParameters_->rsInitialSlipRate1;
        slipRate2[ltsFace][pointIndex] = drParameters_->rsInitialSlipRate2;

        if (rsF0Param) {
          rsF0[ltsFace][pointIndex] = drParameters_->rsF0;
        }
        if (rsMuWParam) {
          rsMuW[ltsFace][pointIndex] = drParameters_->muW;
        }
        if (rsBParam) {
          rsB[ltsFace][pointIndex] = drParameters_->rsB;
        }

        // compute initial friction and state
        const auto stateAndFriction = computeInitialStateAndFriction(
            initialStressInFaultCS[ltsFace][XY][pointIndex],
            initialStressInFaultCS[ltsFace][XZ][pointIndex],
            initialStressInFaultCS[ltsFace][XX][pointIndex] + initialPressure[ltsFace][pointIndex] -
                initialPorePressure,
            rsA[ltsFace][pointIndex],
            rsB[ltsFace][pointIndex],
            rsSl0[ltsFace][pointIndex],
            drParameters_->rsSr0,
            rsF0[ltsFace][pointIndex],
            initialSlipRate);
        stateVariable[ltsFace][pointIndex] = stateAndFriction.stateVariable;
        mu[ltsFace][pointIndex] = stateAndFriction.frictionCoefficient;
      }
    }
  }
}

RateAndStateInitializer::StateAndFriction
    RateAndStateInitializer::computeInitialStateAndFriction(double traction1,
                                                            double traction2,
                                                            double pressure,
                                                            double rsA,
                                                            double rsB,
                                                            double rsSl0,
                                                            double rsSr0,
                                                            double rsF0,
                                                            double initialSlipRate) {
  StateAndFriction result{};
  const double absoluteTraction = misc::magnitude(traction1, traction2);
  const double tmp = std::abs(absoluteTraction / (rsA * pressure));
  result.stateVariable = rsSl0 / rsSr0 *
                         std::exp((rsA * std::log(std::exp(tmp) - std::exp(-tmp)) - rsF0 -
                                   rsA * std::log(initialSlipRate / rsSr0)) /
                                  rsB);
  if (result.stateVariable < 0) {
    logWarning()
        << "Found a negative state variable while initializing the fault. Are you sure your "
           "setup is correct?";
  }
  const double tmp2 = initialSlipRate * 0.5 / rsSr0 *
                      std::exp((rsF0 + rsB * std::log(rsSr0 * result.stateVariable / rsSl0)) / rsA);
  result.frictionCoefficient = rsA * std::asinh(tmp2);
  return result;
}

void RateAndStateInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  real(*rsSl0)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::RsSl0>();
  real(*rsA)[misc::NumPaddedPoints] = layer.var<LTSRateAndState::RsA>();

  const auto sl0Name = faultNameAlternatives({"rs_sl0", "RS_sl0"});

  parameterToStorageMap.insert({sl0Name, reinterpret_cast<real*>(rsSl0)});
  parameterToStorageMap.insert({"rs_a", reinterpret_cast<real*>(rsA)});

  // by the names under which initializeFault() finds them: it takes those from the parameter file
  // that the fault files do not provide
  const auto insertIfPresent = [&](const std::string& name, auto* var) {
    if (faultProvides(name)) {
      parameterToStorageMap.insert({name, reinterpret_cast<real*>(var)});
    }
  };
  insertIfPresent(faultNameAlternatives({"rs_f0", "RS_f0"}), layer.var<LTSRateAndState::RsF0>());
  insertIfPresent(faultNameAlternatives({"rs_muw", "RS_muw"}), layer.var<LTSRateAndState::RsMuW>());
  insertIfPresent(faultNameAlternatives({"rs_b", "RS_b"}), layer.var<LTSRateAndState::RsB>());
}

RateAndStateInitializer::StateAndFriction
    RateAndStateFastVelocityInitializer::computeInitialStateAndFriction(double traction1,
                                                                        double traction2,
                                                                        double pressure,
                                                                        double rsA,
                                                                        double /*rsB*/,
                                                                        double /*rsSl0*/,
                                                                        double rsSr0,
                                                                        double /*rsF0*/,
                                                                        double initialSlipRate) {
  StateAndFriction result{};
  const double absoluteTraction = misc::magnitude(traction1, traction2);
  const double tmp = std::abs(absoluteTraction / (rsA * pressure));
  result.stateVariable =
      rsA * std::log(2.0 * rsSr0 / initialSlipRate * (std::exp(tmp) - std::exp(-tmp)) / 2.0);
  if (result.stateVariable < 0) {
    logWarning()
        << "Found a negative state variable while initializing the fault. Are you sure your "
           "setup is correct?";
  }
  const double tmp2 = initialSlipRate * 0.5 / rsSr0 * std::exp(result.stateVariable / rsA);
  result.frictionCoefficient = rsA * std::asinh(tmp2);
  return result;
}

void RateAndStateFastVelocityInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  RateAndStateInitializer::addAdditionalParameters(parameterToStorageMap, layer);
  real(*rsSrW)[misc::NumPaddedPoints] = layer.var<LTSRateAndStateFastVelocityWeakening::RsSrW>();
  parameterToStorageMap.insert({"rs_srW", reinterpret_cast<real*>(rsSrW)});
}

RateAndStateInitializer::StateAndFriction
    RateAndStateSevereVelocityInitializer::computeInitialStateAndFriction(double traction1,
                                                                          double traction2,
                                                                          double pressure,
                                                                          double rsA,
                                                                          double rsB,
                                                                          double rsSl0,
                                                                          double rsSr0,
                                                                          double rsF0,
                                                                          double initialSlipRate) {
  StateAndFriction result{};
  const double absoluteTraction = misc::magnitude(traction1, traction2);
  const double friction = std::abs(absoluteTraction / pressure);
  const double directEffect = rsA * initialSlipRate / (initialSlipRate + rsSr0);
  // the weakening psi / (psi + sl0) the state has to supply, which lies in [0, 1) for psi >= 0
  const double weakening = (rsF0 + directEffect - friction) / rsB;
  if (weakening < 1.0) {
    result.stateVariable = rsSl0 * weakening / (1.0 - weakening);
    if (result.stateVariable < 0) {
      logWarning()
          << "Found a negative state variable while initializing the fault. Are you sure your "
             "setup is correct?";
    }
    result.frictionCoefficient = friction;
  } else {
    // no state lets the fault slip at the initial slip rate; it is locked and starts healed
    result.stateVariable = rsSl0 * initialSlipRate / rsSr0;
    result.frictionCoefficient =
        rsF0 + directEffect - rsB * result.stateVariable / (result.stateVariable + rsSl0);
  }
  return result;
}

ThermalPressurizationInitializer::ThermalPressurizationInitializer(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
    const std::set<std::string>& faultParameterNames)
    : drParameters_(drParameters), faultParameterNames_(faultParameterNames) {}

void ThermalPressurizationInitializer::initializeFault(DynamicRupture::Storage& drStorage) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    real(*temperature)[misc::NumPaddedPoints] = layer.var<LTSThermalPressurization::Temperature>();
    real(*pressure)[misc::NumPaddedPoints] = layer.var<LTSThermalPressurization::Pressure>();
    auto* theta = layer.var<LTSThermalPressurization::Theta>();
    auto* sigma = layer.var<LTSThermalPressurization::Sigma>();
    const real(*hydraulicDiffusivity)[misc::NumPaddedPoints] =
        layer.var<LTSThermalPressurization::HydraulicDiffusivity>();
    const real thermalDiffusivity = drParameters_->thermalDiffusivity;

    for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints; ++pointIndex) {
        if (!friction_law::tp::diffusivitiesDiffer(hydraulicDiffusivity[ltsFace][pointIndex],
                                                   thermalDiffusivity)) {
          logError() << utils::nospace << "A point of the fault has the hydraulic diffusivity "
                     << hydraulicDiffusivity[ltsFace][pointIndex]
                     << " (tp_hydraulicDiffusivity), which is too close to the thermal diffusivity "
                     << thermalDiffusivity
                     << " (tp_thermalDiffusivity): the pore pressure is computed with the inverse "
                        "of their difference. Let the two differ by more than "
                     << 100 * friction_law::tp::MinDiffusivityDistance<real> << " %"
                     << (std::is_same_v<real, float> ? ", or use double precision." : ".");
        }
        temperature[ltsFace][pointIndex] = drParameters_->initialTemperature;
        pressure[ltsFace][pointIndex] = drParameters_->initialPressure;
        for (std::size_t tpGridPointIndex = 0; tpGridPointIndex < misc::NumTpGridPoints;
             ++tpGridPointIndex) {
          theta[ltsFace][tpGridPointIndex][pointIndex] = 0.0;
          sigma[ltsFace][tpGridPointIndex][pointIndex] = 0.0;
        }
      }
    }
  }
}

void ThermalPressurizationInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  real(*halfWidthShearZone)[misc::NumPaddedPoints] =
      layer.var<LTSThermalPressurization::HalfWidthShearZone>();
  real(*hydraulicDiffusivity)[misc::NumPaddedPoints] =
      layer.var<LTSThermalPressurization::HydraulicDiffusivity>();

  const auto halfWidthShearZoneName =
      faultNameAlternatives({"tp_halfWidthShearZone", "TP_half_width_shear_zone"});
  const auto hydraulicDiffusivityName =
      faultNameAlternatives({"tp_hydraulicDiffusivity", "alpha_hy"});

  parameterToStorageMap.insert(
      {halfWidthShearZoneName, reinterpret_cast<real*>(halfWidthShearZone)});
  parameterToStorageMap.insert(
      {hydraulicDiffusivityName, reinterpret_cast<real*>(hydraulicDiffusivity)});
}

RateAndStateThermalPressurizationInitializer::RateAndStateThermalPressurizationInitializer(
    const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
    SeisSol& instance)
    : RateAndStateInitializer(drParameters, instance),
      ThermalPressurizationInitializer(drParameters,
                                       RateAndStateInitializer::faultParameterNames_) {}

void RateAndStateThermalPressurizationInitializer::initializeFault(
    DynamicRupture::Storage& drStorage) {
  RateAndStateInitializer::initializeFault(drStorage);
  ThermalPressurizationInitializer::initializeFault(drStorage);
}

void RateAndStateThermalPressurizationInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  RateAndStateInitializer::addAdditionalParameters(parameterToStorageMap, layer);
  ThermalPressurizationInitializer::addAdditionalParameters(parameterToStorageMap, layer);
}

RateAndStateFastVelocityThermalPressurizationInitializer::
    RateAndStateFastVelocityThermalPressurizationInitializer(
        const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
        SeisSol& instance)
    : RateAndStateFastVelocityInitializer(drParameters, instance),
      ThermalPressurizationInitializer(drParameters,
                                       RateAndStateFastVelocityInitializer::faultParameterNames_) {}

void RateAndStateFastVelocityThermalPressurizationInitializer::initializeFault(
    DynamicRupture::Storage& drStorage) {
  RateAndStateFastVelocityInitializer::initializeFault(drStorage);
  ThermalPressurizationInitializer::initializeFault(drStorage);
}

void RateAndStateFastVelocityThermalPressurizationInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  RateAndStateFastVelocityInitializer::addAdditionalParameters(parameterToStorageMap, layer);
  ThermalPressurizationInitializer::addAdditionalParameters(parameterToStorageMap, layer);
}

RateAndStateSevereVelocityThermalPressurizationInitializer::
    RateAndStateSevereVelocityThermalPressurizationInitializer(
        const std::shared_ptr<seissol::initializer::parameters::DRParameters>& drParameters,
        SeisSol& instance)
    : RateAndStateSevereVelocityInitializer(drParameters, instance),
      ThermalPressurizationInitializer(
          drParameters, RateAndStateSevereVelocityInitializer::faultParameterNames_) {}

void RateAndStateSevereVelocityThermalPressurizationInitializer::initializeFault(
    DynamicRupture::Storage& drStorage) {
  RateAndStateSevereVelocityInitializer::initializeFault(drStorage);
  ThermalPressurizationInitializer::initializeFault(drStorage);
}

void RateAndStateSevereVelocityThermalPressurizationInitializer::addAdditionalParameters(
    std::unordered_map<std::string, real*>& parameterToStorageMap, DynamicRupture::Layer& layer) {
  RateAndStateSevereVelocityInitializer::addAdditionalParameters(parameterToStorageMap, layer);
  ThermalPressurizationInitializer::addAdditionalParameters(parameterToStorageMap, layer);
}

std::string ThermalPressurizationInitializer::faultNameAlternatives(
    const std::vector<std::string>& parameter) {
  for (const auto& name : parameter) {
    if (faultParameterNames_.find(name) != faultParameterNames_.end()) {
      if (name != parameter[0]) {
        logWarning() << "You are using the deprecated fault parameter name" << name << "for"
                     << parameter[0];
      }
      return name;
    }
  }
  return parameter[0];
}

} // namespace seissol::dr::initializer
