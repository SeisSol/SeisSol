// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ATTENUATIONREPORT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ATTENUATIONREPORT_H_

#include "WavePropagation/Physics/Relaxation.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace seissol::physics {

/// By how much the attenuation of the materials `materials`, after their initialize(), deviates at
/// most from their quality factors in the band `band`, relative to them; nothing if none of them
/// has a quality factor. The materials come in several sets, such as one for each material file.
template <typename MaterialT>
std::optional<double> attenuationDeviation(const std::vector<std::vector<MaterialT>>& materials,
                                           const FrequencyBand& band) {
  // enough for the ripples between the mechanisms, which lie at most two decades apart
  constexpr std::size_t Samples = 64;
  constexpr double None = -1;
  const auto omegas = band.frequencies(Samples);
  double largest = None;
  for (const auto& set : materials) {
#pragma omp parallel for schedule(static) reduction(max : largest)
    for (std::size_t i = 0; i < set.size(); ++i) {
      for (const auto& waves : set[i].attenuatedWaves()) {
        if (!std::isinf(waves.target.quality)) {
          largest = std::max(largest, waves.relaxation.deviation(waves.target, omegas));
        }
      }
    }
  }
  return largest < 0 ? std::nullopt : std::optional(largest);
}

/// Says in the log how closely the attenuation by `mechanisms` relaxation mechanisms follows the
/// quality factors in the band `band`, for the largest deviation `deviation` on this rank (see
/// attenuationDeviation()). `config` is the name of the configuration of the materials, or empty if
/// all have the same one. Collective.
void reportAttenuation(const std::string& config,
                       std::size_t mechanisms,
                       const FrequencyBand& band,
                       const std::optional<double>& deviation);

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ATTENUATIONREPORT_H_
