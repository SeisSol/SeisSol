// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ViscousFlowInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utils/logger.h>

namespace seissol::dr::initializer {

void ViscousFlowInitializer::prepare(DynamicRupture::Storage& drStorage) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      const auto* stresses = layer.var<LTSViscousFlow::Stress>(Cfg());
      auto* exponents = layer.var<LTSViscousFlow::InverseExponent>(Cfg());

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          const real stress = stresses[ltsFace][pointIndex];
          const real exponent = exponents[ltsFace][pointIndex];
          if (!(stress > 0)) {
            logError() << "A point of the fault has the flow stress flow_stress =" << stress
                       << "Pa of its shear zone. It has to be positive; it may be infinite, for a "
                          "shear zone that does not flow there.";
          }
          if (!(exponent > 0)) {
            logError() << "A point of the fault has the exponent flow_exponent =" << exponent
                       << "of the flow of its shear zone. It has to be positive; it may be "
                          "infinite, for a flow stress that does not depend on the slip rate.";
          }
          exponents[ltsFace][pointIndex] = 1 / exponent;
        }
      }
    });
  }
}

void ViscousFlowInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& faultParameterNames) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    auto* stress = layer.var<LTSViscousFlow::Stress>(Cfg());
    auto* exponent = layer.var<LTSViscousFlow::InverseExponent>(Cfg());
    parameterToStorageMap.insert({"flow_stress", reinterpret_cast<real*>(stress)});
    if (faultParameterNames.provides("flow_exponent")) {
      parameterToStorageMap.insert({"flow_exponent", reinterpret_cast<real*>(exponent)});
    } else {
      std::fill_n(reinterpret_cast<real*>(exponent),
                  layer.size() * misc::NumPaddedPoints<Cfg>,
                  static_cast<real>(1.0));
    }
  });
}

} // namespace seissol::dr::initializer
