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
#include "Features/DynamicRupture/Physics/TPCommon.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utils/logger.h>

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
      auto* sigma = layer.var<LTSThermalPressurization::Sigma>(Cfg());
      const real(*hydraulicDiffusivity)[misc::NumPaddedPoints<Cfg>] =
          layer.var<LTSThermalPressurization::HydraulicDiffusivity>(Cfg());
      const auto thermalDiffusivity = static_cast<real>(drParameters.thermalDiffusivity);

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          if (!friction_law::tp::diffusivitiesDiffer(hydraulicDiffusivity[ltsFace][pointIndex],
                                                     thermalDiffusivity)) {
            logError()
                << utils::nospace << "A point of the fault has the hydraulic diffusivity "
                << hydraulicDiffusivity[ltsFace][pointIndex]
                << " (tp_hydraulicDiffusivity), which is too close to the thermal diffusivity "
                << thermalDiffusivity
                << " (tp_thermalDiffusivity): the pore pressure is computed with the inverse "
                   "of their difference. Let the two differ by more than "
                << 100 * friction_law::tp::MinDiffusivityDistance<real> << " %"
                << (std::is_same_v<real, float> ? ", or use double precision." : ".");
          }
          temperature[ltsFace][pointIndex] = drParameters.initialTemperature;
          pressure[ltsFace][pointIndex] = drParameters.initialPressure;
          for (std::size_t tpGridPointIndex = 0; tpGridPointIndex < drParameters.tpGridPoints;
               ++tpGridPointIndex) {
            const std::size_t gridIndex = ltsFace * drParameters.tpGridPoints + tpGridPointIndex;
            theta[gridIndex][pointIndex] = 0.0;
            sigma[gridIndex][pointIndex] = 0.0;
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
