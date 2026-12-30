// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RoughnessDragInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <unordered_map>
#include <utils/logger.h>

namespace seissol::dr::initializer {

void RoughnessDragInitializer::deriveInitialState(DynamicRupture::Storage& drStorage) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      const auto* stiffnesses = layer.var<DynamicRupture::DragStiffness>(Cfg());
      const auto* limits = layer.var<DynamicRupture::DragLimit>(Cfg());

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          const real stiffness = stiffnesses[ltsFace][pointIndex];
          const real limit = limits[ltsFace][pointIndex];
          if (!(stiffness >= 0) || !std::isfinite(stiffness)) {
            logError() << "A point of the fault has the stiffness drag_stiffness =" << stiffness
                       << "Pa/m of the drag of its roughness. It has to be zero, for no drag "
                          "there, or positive.";
          }
          if (!(limit >= 0)) {
            logError() << "A point of the fault has the largest drag drag_limit =" << limit
                       << "Pa of its roughness. It must not be negative; it may be infinite, for "
                          "a drag without a limit.";
          }
        }
      }
    });
  }
}

void RoughnessDragInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& faultParameterNames) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    auto* stiffness = layer.var<DynamicRupture::DragStiffness>(Cfg());
    auto* limit = layer.var<DynamicRupture::DragLimit>(Cfg());
    parameterToStorageMap.insert({"drag_stiffness", reinterpret_cast<real*>(stiffness)});
    if (faultParameterNames.provides("drag_limit")) {
      parameterToStorageMap.insert({"drag_limit", reinterpret_cast<real*>(limit)});
    } else {
      std::fill_n(reinterpret_cast<real*>(limit),
                  layer.size() * misc::NumPaddedPoints<Cfg>,
                  std::numeric_limits<real>::infinity());
    }
  });
}

} // namespace seissol::dr::initializer
