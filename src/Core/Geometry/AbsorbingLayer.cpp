// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "AbsorbingLayer.h"

#include "Core/Data/ParameterReader.h"

#include <cmath>
#include <utils/logger.h>

namespace seissol::initializer::parameters {

bool AbsorbingLayerParameters::enabled() const {
  return general.enabled() ||
         ofTags.anyOf([](const AbsorbingLayer& layer) { return layer.enabled(); });
}

bool AbsorbingLayerParameters::extruded() const {
  return general.extruded() ||
         ofTags.anyOf([](const AbsorbingLayer& layer) { return layer.extruded(); });
}

bool AbsorbingLayerParameters::damps() const {
  return general.damps() || ofTags.anyOf([](const AbsorbingLayer& layer) { return layer.damps(); });
}

AbsorbingLayer readAbsorbingLayer(ParameterReader& reader, const AbsorbingLayer& defaults) {
  const AbsorbingLayer layer{.thickness = reader.readWithDefault("thickness", defaults.thickness),
                             .strength = reader.readWithDefault("strength", defaults.strength),
                             .output = reader.readWithDefault("output", defaults.output),
                             .extrude = reader.readWithDefault("extrude", defaults.extrude)};
  if (!(layer.thickness >= 0) || !std::isfinite(layer.thickness)) {
    logError() << "The thickness of the absorbing layer has to be at least zero, but is"
               << layer.thickness << ".";
  }
  if (!(layer.strength >= 0) || !std::isfinite(layer.strength)) {
    // a wave that grew would blow up
    logError() << "The strength of the absorbing layer has to be at least zero, but is"
               << layer.strength << ".";
  }
  return layer;
}

} // namespace seissol::initializer::parameters
