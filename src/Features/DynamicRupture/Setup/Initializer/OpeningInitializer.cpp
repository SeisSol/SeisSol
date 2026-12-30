// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "OpeningInitializer.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <utils/logger.h>

namespace seissol::dr::initializer {

namespace {

/// Sets the distance over which the bond of the two sides breaks to the one of the friction law, at
/// the faces of `layer`.
template <typename Cfg>
void takeBondDistanceOfLaw(DynamicRupture::Layer& layer) {
  const auto* ofLaw = layer.has<LTSLinearSlipWeakening::DC>()
                          ? layer.var<LTSLinearSlipWeakening::DC>(Cfg())
                          : layer.var<LTSRateAndState::RsSl0>(Cfg());
  auto* distance = layer.var<DynamicRupture::BondDistance>(Cfg());
  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    std::copy_n(ofLaw[ltsFace], misc::NumPaddedPoints<Cfg>, distance[ltsFace]);
  }
}

/// Stops at a point of `layer` whose parameters the opening is not defined for.
template <typename Cfg>
void checkParameters(DynamicRupture::Layer& layer) {
  using real = Real<Cfg>;
  const auto* tensileStrength = layer.var<DynamicRupture::TensileStrength>(Cfg());
  const auto* bondDistance = layer.var<DynamicRupture::BondDistance>(Cfg());
  const auto* pressureLoss = layer.var<DynamicRupture::GapPressureLoss>(Cfg());
  const auto* pressureLossWidth = layer.var<DynamicRupture::GapPressureLossWidth>(Cfg());

  for (std::size_t ltsFace = 0; ltsFace < layer.size(); ++ltsFace) {
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; ++pointIndex) {
      const real strength = tensileStrength[ltsFace][pointIndex];
      if (!(strength >= 0) || !std::isfinite(strength)) {
        logError() << "A point of the fault has the tensile strength tensile_strength =" << strength
                   << "Pa. It has to be zero or positive, and finite.";
      }
      const real distance = bondDistance[ltsFace][pointIndex];
      if (!(distance > 0)) {
        logError() << "A point of the fault loses its tensile strength over the distance"
                   << distance << "m. It has to be positive: give tensile_dc, which is the slip"
                   << "distance of the friction law without it.";
      }
      const real pressure = pressureLoss[ltsFace][pointIndex];
      if (!(pressure >= 0) || !std::isfinite(pressure)) {
        logError() << "A point of the fault loses the pressure gap_pressureLoss =" << pressure
                   << "Pa when it opens. It has to be zero or positive, and finite.";
      }
      const real width = pressureLossWidth[ltsFace][pointIndex];
      if (!(width > 0) || !std::isfinite(width)) {
        logError() << "A point of the fault loses the pressure of its fluid over the width"
                   << "gap_pressureLossWidth =" << width
                   << "m of its gap. It has to be positive and finite.";
      }
    }
  }
}

} // namespace

void OpeningInitializer::deriveInitialState(
    DynamicRupture::Storage& drStorage,
    const seissol::initializer::FaultParameterNames& faultParameterNames) {
  if (faultParameterNames.provides("gap_pressureLoss") !=
      faultParameterNames.provides("gap_pressureLossWidth")) {
    logError() << "The fault file gives only one of gap_pressureLoss, the pressure that the fluid"
               << "in the gap of an open fault loses, and gap_pressureLossWidth, the width of the"
               << "gap from which on it has lost it. It has to give both, or none of the two.";
  }
  const bool hasDistance = faultParameterNames.provides("tensile_dc");

  for (auto& layer : drStorage.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      using real = Real<Cfg>;
      if (HasPoreFluid<Cfg> && layer.size() > 0) {
        logError() << "Faults in a porous medium cannot open: the opening (faultOpening = 1) knows"
                   << "only a pore pressure that stays, not one that the waves change.";
      }
      if (!hasDistance) {
        takeBondDistanceOfLaw<Cfg>(layer);
      }
      checkParameters<Cfg>(layer);

      const auto count = layer.size() * misc::NumPaddedPoints<Cfg>;
      std::fill_n(reinterpret_cast<real*>(layer.var<DynamicRupture::Gap>(Cfg())), count, real{0});
      std::fill_n(
          reinterpret_cast<real*>(layer.var<DynamicRupture::Opening>(Cfg())), count, real{0});
      std::fill_n(
          reinterpret_cast<real*>(layer.var<DynamicRupture::OpeningRate>(Cfg())), count, real{0});
      std::fill_n(
          reinterpret_cast<double*>(layer.var<DynamicRupture::OpeningEnergy>(Cfg())), count, 0.0);
    });
  }
}

void OpeningInitializer::addAdditionalParameters(
    std::unordered_map<std::string, void*>& parameterToStorageMap,
    DynamicRupture::Layer& layer,
    const seissol::initializer::FaultParameterNames& faultParameterNames) {
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    using real = Real<Cfg>;
    const auto count = layer.size() * misc::NumPaddedPoints<Cfg>;
    // the file gives the values, or all points have `otherwise`
    const auto add = [&](const std::string& name, auto* values, real otherwise) {
      auto* data = reinterpret_cast<real*>(values);
      std::fill_n(data, count, otherwise);
      if (faultParameterNames.provides(name)) {
        parameterToStorageMap.insert({name, data});
      }
    };
    add("tensile_strength", layer.var<DynamicRupture::TensileStrength>(Cfg()), 0);
    // without a value, the one of the friction law, once that is known (see deriveInitialState)
    add("tensile_dc", layer.var<DynamicRupture::BondDistance>(Cfg()), 1);
    add("gap_pressureLoss", layer.var<DynamicRupture::GapPressureLoss>(Cfg()), 0);
    add("gap_pressureLossWidth", layer.var<DynamicRupture::GapPressureLossWidth>(Cfg()), 1);
  });
}

} // namespace seissol::dr::initializer
