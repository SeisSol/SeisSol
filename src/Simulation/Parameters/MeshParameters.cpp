// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MeshParameters.h"

#include "Core/Common/InputAux.h"
#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"

#include <Eigen/Core>
#include <cmath>
#include <optional>
#include <string>
#include <utils/logger.h>
#include <yaml-cpp/yaml.h>

namespace seissol::initializer::parameters {

namespace {

/// The layers in front of the absorbing boundary, those that the face map `faceMap` gives, if there
/// is one, included.
AbsorbingLayerParameters readAbsorbingLayers(ParameterReader* baseReader,
                                             const std::optional<YAML::Node>& faceMap) {
  const AbsorbingLayerParameters defaults{};
  auto* reader = baseReader->readSubNode("absorbinglayer");
  AbsorbingLayerParameters layers{.general = readAbsorbingLayer(*reader, defaults.general),
                                  .ofTags = {},
                                  .cells = reader->readWithDefault("cells", defaults.cells),
                                  .growth = reader->readWithDefault("growth", defaults.growth)};
  if (faceMap.has_value()) {
    layers.ofTags = parseAbsorbingLayers(faceMap.value(), layers.general);
  }
  if (!layers.enabled() && !reader->hasField("thickness") && !reader->fieldNames().empty()) {
    logWarning() << "The absorbing layer has parameters, but no thickness: there is none.";
  }
  if (!(layers.growth >= 1) || !std::isfinite(layers.growth)) {
    logError() << "The cells of the absorbing layer cannot get smaller towards its outside: its"
               << "growth has to be at least one, but is" << layers.growth << ".";
  }
  return layers;
}

} // namespace

MeshParameters readMeshParameters(ParameterReader* baseReader) {
  const MeshParameters defaults{};
  auto* reader = baseReader->readSubNode("meshnml");

  const auto meshFormat = reader->readWithDefaultStringEnum<MeshFormat>(
      "meshgenerator",
      defaults.meshFormat,
      {{"puml", MeshFormat::PUML}, {"cubegenerator", MeshFormat::CubeGenerator}});
  // the cube generator makes its mesh itself
  const std::string meshFileName = meshFormat == MeshFormat::CubeGenerator
                                       ? reader->readPath("meshfile").value_or("")
                                       : reader->readPathOrFail("meshfile", "No mesh file given.");
  const std::string partitioningLib =
      reader->readWithDefault("partitioninglib", defaults.partitioningLib);
  const auto pumlBoundaryFormat =
      reader->readWithDefaultStringEnum<BoundaryFormat>("pumlboundaryformat",
                                                        defaults.pumlBoundaryFormat,
                                                        {
                                                            {"auto", BoundaryFormat::Auto},
                                                            {"i32", BoundaryFormat::I32},
                                                            {"i64", BoundaryFormat::I64},
                                                            {"i32x4", BoundaryFormat::I32x4},
                                                        });
  const auto pumlTopologyFormat = reader->readWithDefaultStringEnum<TopologyFormat>(
      "pumltopologyformat",
      defaults.pumlTopologyFormat,
      {
          {"auto", TopologyFormat::Auto},
          {"geometric", TopologyFormat::Geometric},
          {"identify-face", TopologyFormat::IdentifyFace},
          {"identify-vertex", TopologyFormat::IdentifyVertex},
      });

  const auto toVector = [](const std::string& text) {
    const auto raw = seissol::initializer::convertStringToArray<double, 3>(text);
    return Eigen::Vector3d(raw.data());
  };
  const Eigen::Vector3d displacement =
      reader->readWithDefaultConverted("displacement", defaults.transform.displacement, toVector);
  // the scaling matrix, row by row
  Eigen::Matrix3d scaling;
  Eigen::Index row = 0;
  for (const auto* field : {"scalingmatrixx", "scalingmatrixy", "scalingmatrixz"}) {
    const Eigen::Vector3d defaultRow = defaults.transform.scaling.row(row).transpose();
    scaling.row(row) = reader->readWithDefaultConverted(field, defaultRow, toVector).transpose();
    ++row;
  }

  const bool showEdgeCutStatistics =
      reader->readWithDefault("showedgecutstatistics", defaults.showEdgeCutStatistics);

  const auto faceMapPre = reader->readPath("facemapfile");
  const auto faceMapFile = faceMapPre == "" ? std::optional<std::string>{} : faceMapPre;
  const auto faceMap =
      faceMapFile.has_value() ? std::optional(loadFaceMap(faceMapFile.value())) : std::nullopt;

  reader->warnDeprecated({"periodic", "periodic_direction"});

  return MeshParameters{.showEdgeCutStatistics = showEdgeCutStatistics,
                        .pumlBoundaryFormat = pumlBoundaryFormat,
                        .pumlTopologyFormat = pumlTopologyFormat,
                        .meshFormat = meshFormat,
                        .meshFileName = meshFileName,
                        .partitioningLib = partitioningLib,
                        .faceMapFile = faceMapFile,
                        .faceMap =
                            faceMap.has_value() ? parseFaceMap(faceMap.value()) : defaults.faceMap,
                        .transform = {.displacement = displacement, .scaling = scaling},
                        .absorbingLayers = readAbsorbingLayers(baseReader, faceMap)};
}
} // namespace seissol::initializer::parameters
