// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "FluxParameters.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Data/RangeList.h"
#include "Core/Geometry/FaceMap.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol::initializer::parameters {

namespace {

// the values numflux and numfluxnearfault take: the fluxes, and the presets of the general flux
// ('mixed'), which set its parts themselves
enum class FluxValue : std::uint8_t { Godunov, Rusanov, Centered, Mixed, GodunovShearCentered };

// godunov-shearcentered: the Godunov flux without the damping of the tangential traction jumps,
// and a tenth of the damping of the Rusanov flux, without which the orders 5 and 6 are unstable
constexpr std::array<double, 6> ShearCenteredDamping{1, 1, 1, 0, 1, 1};
constexpr double ShearCenteredRusanovShare = 0.1;

// the flux behind such a value
NumericalFlux numericalFluxOf(FluxValue value) {
  switch (value) {
  case FluxValue::Rusanov:
    return NumericalFlux::Rusanov;
  case FluxValue::Centered:
    return NumericalFlux::Centered;
  case FluxValue::Mixed:
  case FluxValue::GodunovShearCentered:
    return NumericalFlux::Mixed;
  case FluxValue::Godunov:
    break;
  }
  return NumericalFlux::Godunov;
}

// the shares that the field `name` gives as `text`: four (vn vt tn tt), or six with those of a
// fluid (its normal velocity, its pressure), which take vn and tn if not given
std::array<double, 6> dampingSharesOf(const std::string& name, const std::string& text) {
  std::istringstream stream(text);
  std::vector<double> values;
  double value = 0;
  while (stream >> value) {
    values.push_back(value);
  }
  if (!stream.eof() || (values.size() != 4 && values.size() != 6)) {
    logError() << name.c_str() << "takes four shares (vn vt tn tt) or six (vn vt tn tt vf p), not"
               << text;
  }
  std::array<double, 6> shares{};
  std::ranges::copy(values, shares.begin());
  if (values.size() == 4) {
    shares[4] = shares[0];
    shares[5] = shares[2];
  }
  for (const auto share : shares) {
    if (!(share >= 0.0)) {
      logError() << "The shares of" << name.c_str() << "have to be at least 0.";
    }
  }
  return shares;
}

} // namespace

FluxSetting readFluxSetting(ParameterReader* reader, const std::string& suffix) {
  const FluxSetting defaults{};
  const auto name = "numflux" + suffix;
  const auto gpartName = "fluxgpart" + suffix;
  const auto rpartName = "fluxrpart" + suffix;
  const auto dampingName = "fluxdamping" + suffix;
  const auto value = reader->readWithDefaultStringEnum<FluxValue>(
      name,
      FluxValue::Godunov,
      {
          {"godunov", FluxValue::Godunov},
          {"upwind", FluxValue::Godunov},
          {"rusanov", FluxValue::Rusanov},
          {"centered", FluxValue::Centered},
          {"mixed", FluxValue::Mixed},
          {"godunov-shearcentered", FluxValue::GodunovShearCentered},
      });
  if (value == FluxValue::GodunovShearCentered) {
    for (const auto& part : {gpartName, rpartName, dampingName}) {
      if (reader->hasField(part)) {
        logError() << name.c_str() << "= 'godunov-shearcentered' sets" << part.c_str()
                   << "itself; to set the parts of the flux, take 'mixed'.";
      }
    }
    return FluxSetting{.flux = numericalFluxOf(value),
                       .gpart = 1.0,
                       .rpart = ShearCenteredRusanovShare,
                       .damping = ShearCenteredDamping};
  }
  return FluxSetting{.flux = numericalFluxOf(value),
                     .gpart = reader->readWithDefault(gpartName, defaults.gpart),
                     .rpart = reader->readWithDefault(rpartName, defaults.rpart),
                     .damping = reader->readWithDefaultConverted(
                         dampingName, defaults.damping, [&](const std::string& text) {
                           return dampingSharesOf(dampingName, text);
                         })};
}

std::vector<FaceFluxRule> parseFaceFluxRules(const YAML::Node& node) {
  std::vector<FaceFluxRule> rules;
  forEachFaceMapEntry(node, [&](FaceType type, std::size_t number, const YAML::Node& entry) {
    if (type != FaceType::Regular || !entry.IsMap()) {
      return;
    }

    FaceFluxRule rule;
    rule.name = "the entry " + std::to_string(number) + " of regular in the face map";
    if (entry["tags"]) {
      rule.name += ", tags " + rangeText(entry["tags"]);
      rule.tags.emplace();
      addRanges(rule.tags.value(), rangesOf(entry["tags"]), true);
    }
    if (entry["groups"]) {
      rule.name += ", groups " + rangeText(entry["groups"]);
      rule.groups.emplace();
      addRanges(rule.groups.value(), rangesOf(entry["groups"]), true);
    }

    ParameterReader reader(entry, "", false);
    reader.markUnused({"tags", "groups"});
    const auto setsFlux = [&](const std::string& suffix) {
      return reader.hasField("numflux" + suffix) || reader.hasField("fluxgpart" + suffix) ||
             reader.hasField("fluxrpart" + suffix) || reader.hasField("fluxdamping" + suffix);
    };
    if (setsFlux("")) {
      rule.flux = readFluxSetting(&reader, "");
    }
    if (setsFlux("nearfault")) {
      rule.fluxNearFault = readFluxSetting(&reader, "nearfault");
    }
    reader.warnUnknown(rule.name);

    if (!rule.flux.has_value() && !rule.fluxNearFault.has_value()) {
      if (rule.groups.has_value()) {
        logError() << "The face map selects faces by their mesh groups in" << rule.name.c_str()
                   << "but gives them no flux.";
      }
      // tags alone, written as a map
      return;
    }
    if (!rule.tags.has_value() && !rule.groups.has_value()) {
      logError() << "The face map gives a flux in" << rule.name.c_str()
                 << "but selects no faces: it takes tags, groups, or both. The flux of all "
                    "regular faces is the one of the parameter file.";
    }
    rules.push_back(std::move(rule));
  });
  return rules;
}

std::vector<FaceFluxRule> readFaceFluxRules(const std::optional<std::string>& path) {
  if (!path.has_value()) {
    return {};
  }
  return parseFaceFluxRules(loadFaceMap(path.value()));
}

} // namespace seissol::initializer::parameters
