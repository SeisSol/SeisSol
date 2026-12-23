// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ThermalPressurizationInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

void ThermalPressurizationInitializer::deriveInitialState(
    DynamicRupture::Storage& drStorage,
    const seissol::initializer::parameters::DRParameters& drParameters) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      real(*temperature)[misc::NumPaddedPoints<Cfg>] =
          layer.var<LTSThermalPressurization::Temperature>(Cfg());
      real(*pressure)[misc::NumPaddedPoints<Cfg>] =
          layer.var<LTSThermalPressurization::Pressure>(Cfg());
      auto* theta = layer.var<LTSThermalPressurization::Theta>(Cfg());
      auto* pressureSpectrum = layer.var<LTSThermalPressurization::PressureSpectrum>(Cfg());

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          temperature[ltsFace][pointIndex] = drParameters.initialTemperature;
          pressure[ltsFace][pointIndex] = drParameters.initialPressure;
          for (std::size_t tpGridPointIndex = 0; tpGridPointIndex < drParameters.tpGridPoints;
               ++tpGridPointIndex) {
            const std::size_t gridIndex = ltsFace * drParameters.tpGridPoints + tpGridPointIndex;
            theta[gridIndex][pointIndex] = 0.0;
            pressureSpectrum[gridIndex][pointIndex] = 0.0;
          }
        }
      }
    });
  }
}

void ThermalPressurizationInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& faultParameterNames) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    real(*halfWidthShearZone)[misc::NumPaddedPoints<Cfg>] =
        layer.var<LTSThermalPressurization::HalfWidthShearZone>(Cfg());
    real(*hydraulicDiffusivity)[misc::NumPaddedPoints<Cfg>] =
        layer.var<LTSThermalPressurization::HydraulicDiffusivity>(Cfg());

    const auto halfWidthShearZoneName =
        faultParameterNames.alternatives({"tp_halfWidthShearZone", "TP_half_width_shear_zone"});
    const auto hydraulicDiffusivityName =
        faultParameterNames.alternatives({"tp_hydraulicDiffusivity", "alpha_hy"});

    parameterToStorageMap.insert(
        {halfWidthShearZoneName, reinterpret_cast<real*>(halfWidthShearZone)});
    parameterToStorageMap.insert(
        {hydraulicDiffusivityName, reinterpret_cast<real*>(hydraulicDiffusivity)});
  });
}

} // namespace seissol::dr::initializer
