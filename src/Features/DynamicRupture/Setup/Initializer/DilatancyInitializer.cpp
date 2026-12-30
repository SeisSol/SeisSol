// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DilatancyInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utils/logger.h>

namespace seissol::dr::initializer {

void DilatancyInitializer::deriveInitialState(
    DynamicRupture::Storage& drStorage,
    const seissol::initializer::parameters::DRParameters& /*drParameters*/) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      auto* porosity = layer.var<LTSDilatancy::Porosity>(Cfg());
      const auto* coefficients = layer.var<LTSDilatancy::Coefficient>(Cfg());
      const auto* slipScales = layer.var<LTSDilatancy::SlipScale>(Cfg());

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          porosity[ltsFace][pointIndex] = 0;

          const real coefficient = coefficients[ltsFace][pointIndex];
          const real slipScale = slipScales[ltsFace][pointIndex];
          if (!(coefficient >= 0) || !std::isfinite(coefficient)) {
            logError() << "A point of the fault has the dilatancy coefficient dil_coefficient ="
                       << coefficient
                       << ". It has to be zero, for no dilatancy there, or positive.";
          }
          if (!(slipScale > 0) || !std::isfinite(slipScale)) {
            logError() << "A point of the fault has the slip scale dil_slipScale =" << slipScale
                       << "m of the porosity. It has to be positive, also where there is no "
                          "dilatancy (dil_coefficient = 0).";
          }
        }
      }
    });
  }
}

void DilatancyInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& /*faultParameterNames*/) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    auto* coefficient = layer.var<LTSDilatancy::Coefficient>(Cfg());
    auto* slipScale = layer.var<LTSDilatancy::SlipScale>(Cfg());
    parameterToStorageMap.insert({"dil_coefficient", reinterpret_cast<real*>(coefficient)});
    parameterToStorageMap.insert({"dil_slipScale", reinterpret_cast<real*>(slipScale)});
  });
}

void DrainageInitializer::deriveInitialState(
    DynamicRupture::Storage& drStorage,
    const seissol::initializer::parameters::DRParameters& /*drParameters*/) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      auto* pressure = layer.var<LTSDrainage::Pressure>(Cfg());
      const auto* drainageTimes = layer.var<LTSDrainage::DrainageTime>(Cfg());

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          pressure[ltsFace][pointIndex] = 0;

          const real drainageTime = drainageTimes[ltsFace][pointIndex];
          if (!(drainageTime > 0)) {
            logError() << "A point of the fault has the drainage time dil_drainageTime ="
                       << drainageTime
                       << "s. It has to be positive; it may be infinite, for a shear zone that no "
                          "fluid flows into.";
          }
        }
      }
    });
  }
}

void DrainageInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& /*faultParameterNames*/) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    auto* drainageTime = layer.var<LTSDrainage::DrainageTime>(Cfg());
    parameterToStorageMap.insert({"dil_drainageTime", reinterpret_cast<real*>(drainageTime)});
  });
}

} // namespace seissol::dr::initializer
