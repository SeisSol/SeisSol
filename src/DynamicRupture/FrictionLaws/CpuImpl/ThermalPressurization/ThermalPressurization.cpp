// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ThermalPressurization.h"

#include "Config.h"
#include "DynamicRupture/FrictionLaws/TPCommon.h"
#include "DynamicRupture/Misc.h"
#include "Memory/Descriptor/DynamicRupture.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace seissol::dr::friction_law::cpu {

template <typename Cfg>
void ThermalPressurization<Cfg>::copyStorageToLocal(DynamicRupture::Layer& layerData) {
  temperature_ = layerData.var<LTSThermalPressurization::Temperature>(Cfg());
  pressure_ = layerData.var<LTSThermalPressurization::Pressure>(Cfg());
  theta_ = layerData.var<LTSThermalPressurization::Theta>(Cfg());
  pressureSpectrum_ = layerData.var<LTSThermalPressurization::PressureSpectrum>(Cfg());
  halfWidthShearZone_ = layerData.var<LTSThermalPressurization::HalfWidthShearZone>(Cfg());
  hydraulicDiffusivity_ = layerData.var<LTSThermalPressurization::HydraulicDiffusivity>(Cfg());
}

namespace {
/// tau * V, the shear heating a point produces at the given state
template <typename RealT>
RealT shearHeating(RealT mu, RealT normalStress, RealT slipRate) {
  return -mu * normalStress * slipRate;
}
} // namespace

template <typename Cfg>
void ThermalPressurization<Cfg>::prepareFluidPressure(real deltaT,
                                                      std::size_t ltsFace,
                                                      StepCoefficients& step) const {
#pragma omp simd
  for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
    real temperatureDiffusion = 0.0;
    real temperatureSlope = 0.0;
    real pressureDiffusion = 0.0;
    real pressureSlope = 0.0;

    for (std::uint32_t tpGridPointIndex = 0; tpGridPointIndex < drParameters_.tpGridPoints;
         ++tpGridPointIndex) {
      // Gaussian shear zone in spectral domain, normalized by w
      // \hat{l} / w
      const real squaredNormalizedTpGrid =
          misc::power<2>(gridPoints_[tpGridPointIndex] / halfWidthShearZone_[ltsFace][pointIndex]);

      const real thermalRate = drParameters_.thermalDiffusivity * squaredNormalizedTpGrid;
      const real hydraulicRate =
          hydraulicDiffusivity_[ltsFace][pointIndex] * squaredNormalizedTpGrid;
      const auto spectralStep = tp::spectralStep(thermalRate, hydraulicRate, deltaT);

      const std::size_t gridIndex = ltsFace * drParameters_.tpGridPoints + tpGridPointIndex;
      const real scaledInverseFourierCoefficient =
          inverseFourierCoefficients_[tpGridPointIndex] / halfWidthShearZone_[ltsFace][pointIndex];

      // What the spectral state leaves without this step's shear heating: the temperature sets out
      // at the rate -a Theta.
      const real theta = theta_[gridIndex][pointIndex];
      const real pressure = pressureSpectrum_[gridIndex][pointIndex];
      temperatureDiffusion +=
          scaledInverseFourierCoefficient * (theta + theta * spectralStep.thermalDecay);
      pressureDiffusion +=
          scaledInverseFourierCoefficient * (pressure + pressure * spectralStep.hydraulicDecay -
                                             drParameters_.undrainedTPResponse * thermalRate *
                                                 theta * spectralStep.hydraulicResponse);

      // The heating adds to that rate, and is linear in tau * V, so the whole dependence of the
      // step on the slip rate sits in one scalar and the grid does not have to be walked again.
      // heatSource stores \exp(-\hat{l}^2 / 2) / \sqrt{2 \pi}
      const real heating = scaledInverseFourierCoefficient * heatSource_[tpGridPointIndex];
      temperatureSlope += heating * spectralStep.thermalResponse;
      pressureSlope += heating * spectralStep.hydraulicResponse;
    }

    // The state holds the pressure of the fluid, positive in compression; the fluid pressure of the
    // solver has the sign of the stresses.
    step.temperatureOffset[pointIndex] = temperatureDiffusion + drParameters_.initialTemperature;
    step.temperatureSlope[pointIndex] = temperatureSlope / drParameters_.heatCapacity;
    step.pressureOffset[pointIndex] = -pressureDiffusion + drParameters_.initialPressure;
    step.pressureSlope[pointIndex] =
        -(drParameters_.undrainedTPResponse * pressureSlope / drParameters_.heatCapacity);
  }
}

template <typename Cfg>
void ThermalPressurization<Cfg>::applyShearHeating(
    const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStress,
    const real (*mu)[misc::NumPaddedPoints<Cfg>],
    const std::array<real, misc::NumPaddedPoints<Cfg>>& slipRateMagnitude,
    std::size_t ltsFace,
    const StepCoefficients& step) {
#pragma omp simd
  for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
    const real tauV = shearHeating(
        mu[ltsFace][pointIndex], normalStress[pointIndex], slipRateMagnitude[pointIndex]);
    temperature_[ltsFace][pointIndex] =
        step.temperatureOffset[pointIndex] + step.temperatureSlope[pointIndex] * tauV;
    pressure_[ltsFace][pointIndex] =
        step.pressureOffset[pointIndex] + step.pressureSlope[pointIndex] * tauV;
  }
}

template <typename Cfg>
void ThermalPressurization<Cfg>::finalizeFluidPressure(
    const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStress,
    const real (*mu)[misc::NumPaddedPoints<Cfg>],
    const std::array<real, misc::NumPaddedPoints<Cfg>>& slipRateMagnitude,
    real deltaT,
    std::size_t ltsFace,
    const StepCoefficients& step) {
#pragma omp simd
  for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
    const real tauV = shearHeating(
        mu[ltsFace][pointIndex], normalStress[pointIndex], slipRateMagnitude[pointIndex]);
    const real heating = tauV / drParameters_.heatCapacity;

    for (std::uint32_t tpGridPointIndex = 0; tpGridPointIndex < drParameters_.tpGridPoints;
         ++tpGridPointIndex) {
      const real squaredNormalizedTpGrid =
          misc::power<2>(gridPoints_[tpGridPointIndex] / halfWidthShearZone_[ltsFace][pointIndex]);
      const real thermalRate = drParameters_.thermalDiffusivity * squaredNormalizedTpGrid;
      const real hydraulicRate =
          hydraulicDiffusivity_[ltsFace][pointIndex] * squaredNormalizedTpGrid;
      const auto spectralStep = tp::spectralStep(thermalRate, hydraulicRate, deltaT);

      // Both transforms advance by increments that vanish at the steady state, in which the
      // temperature loses what the heating brings: a mode that has got there stays there in any
      // precision, rather than drifting by the mismatch of exp and expm1 in every step.
      const std::size_t gridIndex = ltsFace * drParameters_.tpGridPoints + tpGridPointIndex;
      const real theta = theta_[gridIndex][pointIndex];
      const real pressure = pressureSpectrum_[gridIndex][pointIndex];
      const real temperatureRate = heating * heatSource_[tpGridPointIndex] - thermalRate * theta;
      theta_[gridIndex][pointIndex] = theta + temperatureRate * spectralStep.thermalResponse;
      pressureSpectrum_[gridIndex][pointIndex] =
          pressure +
          (pressure * spectralStep.hydraulicDecay +
           drParameters_.undrainedTPResponse * temperatureRate * spectralStep.hydraulicResponse);
    }

    // the coefficients of the preceding pass describe this very state, so the output follows from
    // them rather than from a second sum over the grid
    temperature_[ltsFace][pointIndex] =
        step.temperatureOffset[pointIndex] + step.temperatureSlope[pointIndex] * tauV;
    pressure_[ltsFace][pointIndex] =
        step.pressureOffset[pointIndex] + step.pressureSlope[pointIndex] * tauV;
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class ThermalPressurization<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::dr::friction_law::cpu
