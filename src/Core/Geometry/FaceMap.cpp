// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#include "FaceMap.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/SegmentMap.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/AbsorbingLayer.h"

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <utils/logger.h>
#include <utils/stringutils.h>
#include <vector>
#include <yaml-cpp/yaml.h>

namespace seissol {

namespace {

using initializer::parameters::AbsorbingLayer;

/// The first and the last tag of a range; where it is open, it has none.
struct TagRange {
  std::optional<std::uint32_t> first;
  std::optional<std::uint32_t> last;
};

/// An entry of a face map.
struct FaceMapEntry {
  FaceType type{};
  std::vector<TagRange> tags;
  /// what it says about the layer in front of the faces, if it does
  std::optional<YAML::Node> layer;
};

/// The tag that `text` names; none if it is empty.
std::optional<std::uint32_t> tagOf(const std::string& text) {
  if (text.empty()) {
    return {};
  }
  std::uint32_t tag{};
  const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), tag);
  if (error != std::errc() || end != text.data() + text.size()) {
    logError() << "The face map has" << text << "where there should be a tag.";
  }
  return tag;
}

/// Adds the ranges of tags that `text` lists to `ranges`, e.g. "40-41, 44, 65-".
void addTagRanges(const std::string& text, std::vector<TagRange>& ranges) {
  auto parts = utils::StringUtils::split(text, ',');
  if (utils::StringUtils::endsWith(text, ",")) {
    // FIXME: the StringUtils::split does not consider TRAILING ','s in this case.
    parts.emplace_back();
  }

  for (auto& part : parts) {
    utils::StringUtils::trim(part);
    auto ends = utils::StringUtils::split(part, '-');
    if (utils::StringUtils::endsWith(part, "-")) {
      // FIXME: the StringUtils::split does not consider TRAILING '-'s in this case.
      ends.emplace_back();
    }
    for (auto& end : ends) {
      utils::StringUtils::trim(end);
    }
    if (ends.size() == 1 && !ends[0].empty()) {
      ranges.push_back({.first = tagOf(ends[0]), .last = tagOf(ends[0])});
    } else if (ends.size() == 2) {
      ranges.push_back({.first = tagOf(ends[0]), .last = tagOf(ends[1])});
    } else {
      logError() << "Parsing error while parsing face map. At:" << part << "i.e." << ends;
    }
  }
}

/// The ranges of tags in `node`: a text (see addTagRanges()), or a list of them.
std::vector<TagRange> tagRangesOf(const YAML::Node& node) {
  std::vector<TagRange> ranges;
  if (node.IsSequence()) {
    for (const auto& item : node) {
      addTagRanges(item.as<std::string>(), ranges);
    }
  } else {
    addTagRanges(node.as<std::string>(), ranges);
  }
  return ranges;
}

/// The type of faces with the name `name`.
FaceType faceTypeOf(const std::string& name) {
  const auto* const type = std::ranges::find_if(
      FaceTypes, [&](FaceType candidate) { return faceTypeName(candidate) == name; });
  if (type == FaceTypes.end()) {
    std::stringstream known;
    for (std::size_t i = 0; i < FaceTypes.size(); ++i) {
      known << (i == 0 ? "" : ", ") << faceTypeName(FaceTypes[i]);
    }
    logError() << "Unknown face type" << name << "in the face map. Known types are:" << known.str();
  }
  return *type;
}

/// The entry `node` for faces of the type `type`: their tags, or a map of these (`tags`) and of the
/// layer in front of the faces (`layer`).
FaceMapEntry entryOf(FaceType type, const YAML::Node& node) {
  FaceMapEntry entry{.type = type, .tags = {}, .layer = {}};
  if (!node.IsMap()) {
    entry.tags = tagRangesOf(node);
    return entry;
  }

  for (const auto& field : node) {
    const auto name = field.first.as<std::string>();
    if (name == "tags") {
      entry.tags = tagRangesOf(field.second);
    } else if (name == "layer") {
      entry.layer = field.second;
    } else {
      logError() << "The face map says" << name << "of faces of the type" << faceTypeName(type)
                 << ", which SeisSol does not know. It knows: tags, layer.";
    }
  }
  if (entry.tags.empty()) {
    logError() << "The face map describes faces of the type" << faceTypeName(type)
               << "without their tags.";
  }
  if (entry.layer.has_value() && type != FaceType::Outflow) {
    logError() << "The face map puts a layer in front of faces of the type" << faceTypeName(type)
               << ". Only absorbing ones (" << faceTypeName(FaceType::Outflow) << ") can have one.";
  }
  return entry;
}

/// All entries of the face map `node`.
std::vector<FaceMapEntry> entriesOf(const YAML::Node& node) {
  std::vector<FaceMapEntry> entries;
  for (const auto& section : node) {
    const auto type = faceTypeOf(section.first.as<std::string>());
    if (section.second.IsSequence()) {
      for (const auto& item : section.second) {
        entries.push_back(entryOf(type, item));
      }
    } else {
      entries.push_back(entryOf(type, section.second));
    }
  }
  return entries;
}

/// The layer that a face map describes by `node`: `none`, or a map of what is not as in `general`.
AbsorbingLayer layerOf(const YAML::Node& node, const AbsorbingLayer& general) {
  if (node.IsScalar() && node.as<std::string>() == "none") {
    return {.thickness = 0, .strength = general.strength, .output = general.output};
  }
  if (!node.IsMap()) {
    logError() << "The face map does not describe a layer as it should: either by none, or by its"
               << "thickness, strength and output.";
  }
  initializer::parameters::ParameterReader reader(node, "", false);
  const auto layer = readAbsorbingLayer(reader, general);
  if (const auto unknown = reader.unknownFields(); !unknown.empty()) {
    logError() << "The face map says" << unknown.front()
               << "of a layer, which SeisSol does not know. It knows: thickness, strength, output."
               << "(The number of the cells in a layer, and how they grow, is the same for all"
               << "layers, and in the section AbsorbingLayer of the parameter file.)";
  }
  if (!layer.enabled() && !node["thickness"]) {
    logError() << "The face map describes a layer, but neither the face map nor the section"
               << "AbsorbingLayer of the parameter file says how thick it is.";
  }
  return layer;
}

} // namespace

YAML::Node loadFaceMap(const std::string& path) {
  try {
    return YAML::LoadFile(path);
  } catch (const std::exception& error) {
    logError() << "Could not read the face map file" << path << ":" << std::string(error.what());
  }
  return {};
}

FaceMap parseFaceMap(const YAML::Node& node) {
  FaceMap map;
  for (const auto& entry : entriesOf(node)) {
    for (const auto& range : entry.tags) {
      map.addRange(range.first, range.last, entry.type);
    }
  }
  return map;
}

SegmentMap<std::uint32_t, AbsorbingLayer> parseAbsorbingLayers(const YAML::Node& node,
                                                               const AbsorbingLayer& general) {
  SegmentMap<std::uint32_t, AbsorbingLayer> layers;
  for (const auto& entry : entriesOf(node)) {
    if (entry.layer.has_value()) {
      const auto layer = layerOf(entry.layer.value(), general);
      for (const auto& range : entry.tags) {
        layers.addRange(range.first, range.last, layer);
      }
    }
  }
  return layers;
}

FaceMap defaultFaceMap() {
  FaceMap map;

  map.addEntry(0, FaceType::Regular);
  map.addEntry(6, FaceType::Regular);

  map.addEntry(1, FaceType::FreeSurface);
  map.addEntry(2, FaceType::FreeSurfaceGravity);

  map.addEntry(3, FaceType::DynamicRupture);
  map.addRange(65, {}, FaceType::DynamicRupture);

  map.addEntry(4, FaceType::Dirichlet);

  map.addEntry(5, FaceType::Outflow);

  map.addEntry(7, FaceType::Analytical);

  return map;
}

} // namespace seissol
