// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SPONGEPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SPONGEPARAMETERS_H_

#include "Core/Geometry/AbsorbingLayer.h"

#include <string>

namespace seissol::initializer::parameters {

/// The sponge of a run (see docs/sponge.rst).
struct SpongeParameters {
  /// The parameter of the easi file: the rate at which the waves decay, in 1/s.
  static constexpr const char* Damping = "damping";

  /// The easi file that gives the rate (see Damping), if there is one.
  std::string fileName;

  /// The layers in front of the absorbing boundary of the mesh, in which the waves decay as well.
  AbsorbingLayerParameters layers;

  /// whether the run has a sponge
  [[nodiscard]] bool enabled() const { return !fileName.empty() || layers.damps(); }
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_SPONGE_SPONGEPARAMETERS_H_
