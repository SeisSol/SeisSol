// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagationParameters.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <sstream>
#include <string>

namespace seissol::initializer::parameters {

double FluxSetting::godunovShare() const {
  switch (flux) {
  case NumericalFlux::Godunov:
    return 1.0;
  case NumericalFlux::Mixed:
    return gpart;
  case NumericalFlux::Rusanov:
  case NumericalFlux::Centered:
    break;
  }
  return 0.0;
}

double FluxSetting::rusanovFactor() const {
  switch (flux) {
  case NumericalFlux::Rusanov:
    return 1.0;
  case NumericalFlux::Mixed:
    return rpart;
  case NumericalFlux::Godunov:
  case NumericalFlux::Centered:
    break;
  }
  return 0.0;
}

std::string FluxSetting::describe() const {
  std::ostringstream text;
  const bool upwind = std::ranges::all_of(damping, [](double share) { return share == 1.0; });
  const auto godunov = [&] {
    text << "Godunov flux";
    if (!upwind) {
      text << " (shares of the damping";
      for (const auto share : damping) {
        text << " " << share;
      }
      text << ")";
    }
  };
  switch (flux) {
  case NumericalFlux::Godunov:
    godunov();
    break;
  case NumericalFlux::Rusanov:
    text << "Rusanov flux";
    break;
  case NumericalFlux::Centered:
    text << "centered flux";
    break;
  case NumericalFlux::Mixed:
    if (gpart != 0.0) {
      text << gpart << " x ";
      godunov();
    }
    if (gpart != 1.0) {
      text << (gpart != 0.0 ? " + " : "") << 1.0 - gpart << " x centered flux";
    }
    if (rpart != 0.0) {
      text << " + " << rpart << " x damping of the Rusanov flux";
    }
    break;
  }
  return text.str();
}

bool FaceFluxRule::selects(std::uint32_t tag, int group, int neighborGroup) const {
  const auto inGroups = [&](int candidate) { return groups->at(candidate).has_value(); };
  return (!tags.has_value() || tags->at(tag).has_value()) &&
         (!groups.has_value() || inGroups(group) || inGroups(neighborGroup));
}

std::optional<std::size_t> WavePropagationParameters::fluxRuleOf(std::uint32_t tag,
                                                                 int group,
                                                                 int neighborGroup,
                                                                 bool nearFault) const {
  for (std::size_t i = 0; i < fluxRules.size(); ++i) {
    const auto& rule = fluxRules[i];
    if (rule.fluxFor(nearFault).has_value() && rule.selects(tag, group, neighborGroup)) {
      return i;
    }
  }
  return {};
}

const FluxSetting& WavePropagationParameters::fluxOfRule(const std::optional<std::size_t>& rule,
                                                         bool nearFault) const {
  if (!rule.has_value()) {
    return nearFault ? fluxNearFault : flux;
  }
  return fluxRules[rule.value()].fluxFor(nearFault).value();
}

const FluxSetting& WavePropagationParameters::fluxOf(std::uint32_t tag,
                                                     int group,
                                                     int neighborGroup,
                                                     bool nearFault) const {
  return fluxOfRule(fluxRuleOf(tag, group, neighborGroup, nearFault), nearFault);
}

} // namespace seissol::initializer::parameters
