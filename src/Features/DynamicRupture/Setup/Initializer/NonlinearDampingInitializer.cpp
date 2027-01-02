// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "NonlinearDampingInitializer.h"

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

void NonlinearDampingInitializer::deriveInitialState(
    DynamicRupture::Storage& drStorage,
    const seissol::initializer::parameters::DRParameters& /*drParameters*/) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      const real(*dampingStress)[misc::NumPaddedPoints<Cfg>] =
          layer.var<LTSNonlinearDamping::DampingStress>(Cfg());
      const real(*dampingSlipRate)[misc::NumPaddedPoints<Cfg>] =
          layer.var<LTSNonlinearDamping::DampingSlipRate>(Cfg());

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          const real stress = dampingStress[ltsFace][pointIndex];
          const real slipRate = dampingSlipRate[ltsFace][pointIndex];
          if (!(stress >= 0) || !std::isfinite(stress)) {
            logError() << "A point of the fault has the damping stress nrd_stress =" << stress
                       << "Pa. It has to be zero, for no damping there, or positive.";
          }
          if (stress > 0 && (!(slipRate > 0) || !std::isfinite(slipRate))) {
            logError() << "A point of the fault has the damping slip rate nrd_slipRate ="
                       << slipRate
                       << "m/s. It has to be positive where there is a damping (nrd_stress > 0).";
          }
        }
      }
    });
  }
}

void NonlinearDampingInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& /*faultParameterNames*/) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    real(*dampingStress)[misc::NumPaddedPoints<Cfg>] =
        layer.var<LTSNonlinearDamping::DampingStress>(Cfg());
    real(*dampingSlipRate)[misc::NumPaddedPoints<Cfg>] =
        layer.var<LTSNonlinearDamping::DampingSlipRate>(Cfg());
    parameterToStorageMap.insert({"nrd_stress", reinterpret_cast<real*>(dampingStress)});
    parameterToStorageMap.insert({"nrd_slipRate", reinterpret_cast<real*>(dampingSlipRate)});
  });
}

} // namespace seissol::dr::initializer
