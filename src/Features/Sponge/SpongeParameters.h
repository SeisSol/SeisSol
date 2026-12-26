// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_SPONGE_SPONGEPARAMETERS_H_
#define SEISSOL_SRC_FEATURES_SPONGE_SPONGEPARAMETERS_H_

#include <string>

namespace seissol::initializer::parameters {

/// The sponge of a run (see docs/sponge.rst).
struct SpongeParameters {
  /// The parameter of the easi file: the rate at which the waves decay, in 1/s.
  static constexpr const char* Damping = "damping";

  /// The easi file that gives the rate (see Damping), if there is one.
  std::string fileName;

  /// The layer that SeisSol puts in front of the absorbing boundary (see ExtrusionParameters) is
  /// a sponge, too: how thick it is, and the exponent by which a P wave decays that goes straight
  /// through it.
  double layerThickness{0};
  double layerStrength{2};

  [[nodiscard]] bool dampsLayer() const { return layerThickness > 0 && layerStrength > 0; }

  /// The rate at the outer end of the layer in a medium with the P wave speed `speed`; it grows
  /// with the square of the depth up to there.
  [[nodiscard]] double layerRate(double speed) const {
    return 3 * layerStrength * speed / layerThickness;
  }

  /// whether the run has a sponge
  [[nodiscard]] bool enabled() const { return !fileName.empty() || dampsLayer(); }
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_FEATURES_SPONGE_SPONGEPARAMETERS_H_
