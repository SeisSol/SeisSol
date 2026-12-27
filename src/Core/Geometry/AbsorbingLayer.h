// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_ABSORBINGLAYER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_ABSORBINGLAYER_H_

#include "Core/Common/SegmentMap.h"

#include <cstddef>
#include <cstdint>

namespace seissol::initializer::parameters {

class ParameterReader;

/// The layer in front of absorbing faces: cells that SeisSol puts there (see geometry::extrude()),
/// and in which the waves decay (see docs/sponge.rst).
struct AbsorbingLayer {
  /// how thick it is, in the units of the run; there is none for zero
  double thickness{0};
  /// the exponent by which a P wave decays that goes straight through it
  double strength{2};
  /// whether the outputs of the volume and of the surface have its cells
  bool output{false};

  /// whether there is one
  [[nodiscard]] bool enabled() const { return thickness > 0; }

  /// whether the waves decay in it
  [[nodiscard]] bool damps() const { return enabled() && strength > 0; }

  /// The rate (in 1/s) at which the waves decay at the share `depth` of the way to its outer end,
  /// in a medium with the P wave speed `speed`.
  [[nodiscard]] double rate(double speed, double depth) const {
    return 3 * strength * speed / thickness * depth * depth;
  }
};

/// The layers in front of the absorbing boundary of the mesh. The section `absorbinglayer`
/// describes them, and the face map those in front of the faces with some tags (see
/// parseAbsorbingLayers()).
struct AbsorbingLayerParameters {
  /// the layer in front of the faces whose tag has no settings of its own
  AbsorbingLayer general;
  /// the layers in front of the faces whose tag has some
  SegmentMap<std::uint32_t, AbsorbingLayer> ofTags;
  /// How many cells are on top of each other. All layers have the same number, as they share the
  /// cells' sides where they meet; for zero, so many that the cells are about as large as those
  /// they stand on.
  std::size_t cells{0};
  /// how much higher each of these is than the one before, going outwards; one at least
  double growth{1};

  /// the layer in front of the absorbing faces with the tag `tag`
  [[nodiscard]] AbsorbingLayer at(std::uint32_t tag) const {
    return ofTags.at(tag).value_or(general);
  }

  /// whether the faces of some tag have a layer
  [[nodiscard]] bool enabled() const;

  /// whether the faces of some tag have a layer in which the waves decay
  [[nodiscard]] bool damps() const;
};

/// The layer that the fields of `reader` describe; what they leave out is as in `defaults`.
AbsorbingLayer readAbsorbingLayer(ParameterReader& reader, const AbsorbingLayer& defaults);

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_CORE_GEOMETRY_ABSORBINGLAYER_H_
