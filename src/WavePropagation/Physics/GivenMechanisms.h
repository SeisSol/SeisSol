// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_GIVENMECHANISMS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_GIVENMECHANISMS_H_

#include "WavePropagation/Physics/Relaxation.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <set>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::physics {

/**
 * The relaxation mechanisms of a material as its file gives them directly, in the place of quality
 * factors to fit them to: for each of the `Mechanisms` mechanisms, the anelastic coefficients (see
 * Relaxation) of the P waves and, for `Kinds` = 2, of the S waves, and the relaxation frequency.
 * The file can leave out the frequencies, which are those of the fit then.
 */
template <std::size_t Mechanisms, std::size_t Kinds>
struct GivenMechanisms {
  static constexpr std::size_t Size = (1 + Kinds) * Mechanisms;

  /// The relaxation frequencies (Hz), and then the coefficients of one kind of waves after the
  /// other. What the file leaves out is not a number.
  std::array<double, Size> values;

  GivenMechanisms() { values.fill(std::numeric_limits<double>::quiet_NaN()); }

  /// What the values are called in a material file.
  static std::vector<std::string> names() { return names(1, Mechanisms); }

  /// Those of the names() that a material file with the parameters `supplied` needs: none if it
  /// has none of them; else all coefficients and, if it has one of the frequencies, these as well.
  static std::set<std::string> required(const std::set<std::string>& supplied) {
    const auto all = names();
    const auto isSupplied = [&](const auto& name) { return supplied.contains(name); };
    if (std::ranges::none_of(all, isSupplied)) {
      return {};
    }
    const auto coefficients = all.begin() + Mechanisms;
    const bool frequencies = std::ranges::any_of(all.begin(), coefficients, isSupplied);
    return {frequencies ? all.begin() : coefficients, all.end()};
  }

  /// Whether a material file with the parameters `supplied` has more mechanisms than these.
  static bool exceededBy(const std::set<std::string>& supplied) {
    return std::ranges::any_of(names(Mechanisms + 1, Mechanisms + 1),
                               [&](const auto& name) { return supplied.contains(name); });
  }

  /// Whether the file has given the mechanisms.
  [[nodiscard]] bool given() const {
    return std::ranges::any_of(values, [](double value) { return !std::isnan(value); });
  }

  /// How the waves of the kind `kind` relax by these mechanisms: the P waves (0) or the S waves
  /// (1). `band` is the band of the fit.
  [[nodiscard]] Relaxation relaxation(std::size_t kind, const FrequencyBand& band) const {
    Relaxation result{.frequencies = band.frequencies(Mechanisms), .coefficients = {}};
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      const double frequency = values[mech];
      if (frequency <= 0) {
        logError() << "A material file gives a relaxation frequency of" << frequency
                   << "Hz, but it has to be positive.";
      }
      if (!std::isnan(frequency)) {
        result.frequencies[mech] = 2 * std::numbers::pi * frequency;
      }
      result.coefficients.push_back(values[(1 + kind) * Mechanisms + mech]);
    }
    return result;
  }

  /// The largest time step that resolves the relaxation at the frequencies of the file: a quarter
  /// of the shortest period, as the default of FixTimestep has it for the frequencies of the fit.
  /// Infinite if the file leaves the frequencies out.
  [[nodiscard]] double maximumTimestep() const {
    double highest = 0;
    for (std::size_t mech = 0; mech < Mechanisms; ++mech) {
      if (values[mech] > highest) {
        highest = values[mech];
      }
    }
    return highest > 0 ? 0.25 / highest : std::numeric_limits<double>::infinity();
  }

  private:
  /// The names for the mechanisms from the number `first` to the number `last`.
  static std::vector<std::string> names(std::size_t first, std::size_t last) {
    static_assert(Kinds == 1 || Kinds == 2);
    const std::array<std::string, 3> values{"relaxation_frequency_", "Yp_", "Ys_"};
    std::vector<std::string> result;
    for (std::size_t value = 0; value < 1 + Kinds; ++value) {
      for (std::size_t mech = first; mech <= last; ++mech) {
        result.push_back(values[value] + std::to_string(mech));
      }
    }
    return result;
  }
};

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_GIVENMECHANISMS_H_
