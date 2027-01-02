// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "RegularizedNormalStressInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/Initializer/InitialStress.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace seissol::dr::initializer {

void RegularizedNormalStressInitializer::deriveInitialState(
    DynamicRupture::Storage& drStorage,
    const seissol::initializer::parameters::DRParameters& drParameters) {
  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      auto* normalStress = layer.var<LTSRegularizedNormalStress::NormalStress>(Cfg());
      const InitialStress<Cfg> initialStress(layer, drParameters);
      // thermal pressurization takes the pressure of the shear zone away, which it starts with
      const auto initialPorePressure =
          static_cast<real>(drParameters.isThermalPressureOn ? drParameters.initialPressure : 0.0);

      for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
          normalStress[ltsFace][pointIndex] =
              std::min(static_cast<real>(0.0),
                       initialStress.normalStress(ltsFace, pointIndex) - initialPorePressure);
        }
      }
    });
  }
}

} // namespace seissol::dr::initializer
