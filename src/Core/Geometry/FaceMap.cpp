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
#include "Core/Data/RangeList.h"
#include "Core/Geometry/AbsorbingLayer.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <functional>
#include <sstream>
#include <string>
#include <utils/logger.h>
#include <yaml-cpp/yaml.h>

namespace seissol {

namespace {

using initializer::parameters::AbsorbingLayer;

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

/// Ends the run if the entry `entry` for faces of the type `type` is a map that lacks what it
/// needs, or has what faces of this type do not take (see forEachFaceMapEntry()).
void checkEntry(FaceType type, const YAML::Node& entry) {
  if (!entry.IsMap()) {
    return;
  }
  if (entry["layer"] && type != FaceType::Outflow) {
    logError() << "The face map gives a layer to faces of the type" << faceTypeName(type)
               << ". Only absorbing ones (" << faceTypeName(FaceType::Outflow) << ") can have one.";
  }
  if (type == FaceType::Regular) {
    return;
  }
  for (const auto& field : entry) {
    const auto name = field.first.as<std::string>();
    if (name != "tags" && name != "layer") {
      logError() << "The face map says" << name << "of faces of the type" << faceTypeName(type)
                 << ", which SeisSol does not know. It knows the tags of all faces, the layer of"
                 << "those of the type" << faceTypeName(FaceType::Outflow)
                 << ", and the flux and the groups of those of the type"
                 << faceTypeName(FaceType::Regular) << ".";
    }
  }
  if (!entry["tags"] || rangesOf(entry["tags"]).empty()) {
    logError() << "The face map describes faces of the type" << faceTypeName(type)
               << "without their tags.";
  }
}

/// The layer that a face map describes by `node`: `none`, or a map of what is not as in `general`.
AbsorbingLayer layerOf(const YAML::Node& node, const AbsorbingLayer& general) {
  if (node.IsScalar() && node.as<std::string>() == "none") {
    auto layer = general;
    layer.thickness = 0;
    return layer;
  }
  if (!node.IsMap()) {
    logError() << "The face map does not describe a layer as it should: either by none, or by its"
               << "thickness, strength, output and extrude.";
  }
  initializer::parameters::ParameterReader reader(node, "", false);
  const auto layer = readAbsorbingLayer(reader, general);
  if (const auto unknown = reader.unknownFields(); !unknown.empty()) {
    logError() << "The face map says" << unknown.front()
               << "of a layer, which SeisSol does not know. It knows: thickness, strength, output,"
               << "extrude."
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

void forEachFaceMapEntry(
    const YAML::Node& node,
    const std::function<void(FaceType type, std::size_t number, const YAML::Node& entry)>& visit) {
  for (const auto& entries : node) {
    const auto type = faceTypeOf(entries.first.as<std::string>());
    if (entries.second.IsSequence()) {
      std::size_t number = 0;
      for (const auto& entry : entries.second) {
        checkEntry(type, entry);
        visit(type, ++number, entry);
      }
    } else {
      checkEntry(type, entries.second);
      visit(type, 1, entries.second);
    }
  }
}

FaceMap parseFaceMap(const YAML::Node& node) {
  FaceMap map;
  forEachFaceMapEntry(node, [&](FaceType type, std::size_t /*number*/, const YAML::Node& entry) {
    // (regular faces can be selected by the groups of their cells alone)
    const auto tags = entry.IsMap() ? entry["tags"] : entry;
    if (tags) {
      addRanges(map, rangesOf(tags), type);
    }
  });
  return map;
}

SegmentMap<std::uint32_t, AbsorbingLayer> parseAbsorbingLayers(const YAML::Node& node,
                                                               const AbsorbingLayer& general) {
  SegmentMap<std::uint32_t, AbsorbingLayer> layers;
  forEachFaceMapEntry(
      node, [&](FaceType /*type*/, std::size_t /*number*/, const YAML::Node& entry) {
        if (entry.IsMap() && entry["layer"]) {
          addRanges(layers, rangesOf(entry["tags"]), layerOf(entry["layer"], general));
        }
      });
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
