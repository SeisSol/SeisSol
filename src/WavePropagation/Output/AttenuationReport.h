// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ATTENUATIONREPORT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ATTENUATIONREPORT_H_

#include "WavePropagation/Physics/Relaxation.h"

#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace seissol::physics {

/// What the attenuation of materials is like in a band of frequencies.
struct AttenuationSummary {
  /// The smallest and the largest quality factor of one kind of waves; for no wave, the former is
  /// the larger one.
  struct Range {
    double lowest{std::numeric_limits<double>::infinity()};
    double highest{0};
  };

  /// By how much the attenuation deviates at most from the quality factors of the material file,
  /// relative to them; negative if there are none.
  double deviation{-1};
  /// What the P and the S waves have for quality factors if the material file does not name them,
  /// as it gives the relaxation mechanisms.
  std::array<Range, 2> ranges;

  /// Counts in the waves `waves` of the kind `kind`, i.e. P waves (0) or S waves (1), at the
  /// angular frequencies `omegas`.
  void add(std::size_t kind, const AttenuatedWaves& waves, const std::vector<double>& omegas);

  /// Counts in the materials of `other`.
  void add(const AttenuationSummary& other);
};

/// What the attenuation of the materials `materials`, after their initialize(), is like in the band
/// `band`. The materials come in several sets, such as one for each material file.
template <typename MaterialT>
AttenuationSummary summarizeAttenuation(const std::vector<std::vector<MaterialT>>& materials,
                                        const FrequencyBand& band) {
  // enough for the ripples between the mechanisms, which lie at most two decades apart
  constexpr std::size_t Samples = 64;
  const auto omegas = band.frequencies(Samples);
  AttenuationSummary summary;
  for (const auto& set : materials) {
#pragma omp parallel
    {
      AttenuationSummary ofThread;
#pragma omp for schedule(static)
      for (std::size_t i = 0; i < set.size(); ++i) {
        const auto waves = set[i].attenuatedWaves();
        for (std::size_t kind = 0; kind < waves.size(); ++kind) {
          ofThread.add(kind, waves[kind], omegas);
        }
      }
#pragma omp critical
      summary.add(ofThread);
    }
  }
  return summary;
}

/// Says in the log what the attenuation by `mechanisms` relaxation mechanisms is like in the band
/// `band`: how closely it follows the quality factors of the material file, and what those are that
/// the file does not name. `summary` is that of the materials on this rank (see
/// summarizeAttenuation()), and `config` the name of their configuration, or empty if all have the
/// same one. Collective.
void reportAttenuation(const std::string& config,
                       std::size_t mechanisms,
                       const FrequencyBand& band,
                       const AttenuationSummary& summary);

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_OUTPUT_ATTENUATIONREPORT_H_
