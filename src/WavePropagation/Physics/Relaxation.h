// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_RELAXATION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_RELAXATION_H_

#include <cstddef>
#include <limits>
#include <vector>

namespace seissol::physics {

/// The quality factor of one kind of waves over the frequency: `quality` up to the transition
/// frequency `transition` (Hz), from where on it grows as the power `exponent` of the frequency.
/// The waves lose nothing if it is infinite.
struct QualityFactor {
  double quality{std::numeric_limits<double>::infinity()};
  double exponent{0};
  double transition{1};

  /// The quality factor at the angular frequency `omega` (rad/s).
  [[nodiscard]] double at(double omega) const;
};

/// The band of frequencies that the relaxation of a material is fitted to: from
/// central / sqrt(ratio) to central * sqrt(ratio).
struct FrequencyBand {
  double central{}; // Hz
  double ratio{1};

  /// `count` angular frequencies (rad/s) of the band that are equidistant in their logarithms, from
  /// its lower to its upper end; only the central one for a `count` of 1.
  [[nodiscard]] std::vector<double> frequencies(std::size_t count) const;
};

/**
 * How the modulus M of one kind of waves relaxes in a generalized Maxwell body: at the angular
 * frequency w, it is M_U (1 - sum_l Y_l w_l / (w_l + i w)), with the unrelaxed modulus M_U, the
 * relaxation frequencies w_l and the anelastic coefficients Y_l of the mechanisms l.
 */
struct Relaxation {
  std::vector<double> frequencies; // rad/s
  std::vector<double> coefficients;

  /**
   * The relaxation of `mechanisms` mechanisms, at least one, whose quality factor is the closest to
   * `quality` in the band `band`. The relaxation frequencies are equidistant in their logarithms
   * and span the band. The coefficients solve
   *
   *   1 / Q(w_k) = sum_l Y_l (w_l w_k + w_l^2 / Q(w_k)) / (w_l^2 + w_k^2)
   *
   * (Emmerich and Korn, 1987) at the relaxation frequencies and in the middle between two of them,
   * with the least sum of the squares of the relative errors. None of them is negative, as the
   * waves of some frequencies would gain energy from such a mechanism.
   */
  static Relaxation
      fit(std::size_t mechanisms, const QualityFactor& quality, const FrequencyBand& band);

  /// The quality factor of the waves at the angular frequency `omega`.
  [[nodiscard]] double quality(double omega) const;

  /// By how much the quality factor deviates from `target` at most at the angular frequencies
  /// `omegas`, relative to it.
  [[nodiscard]] double deviation(const QualityFactor& target,
                                 const std::vector<double>& omegas) const;

  /// The unrelaxed modulus for which the waves of the angular frequency `omega` have the phase
  /// velocity that `modulus` gives without any relaxation.
  [[nodiscard]] double unrelaxedModulus(double modulus, double omega) const;
};

/// The waves of one kind in a material: how their modulus relaxes, and the quality factor that the
/// relaxation has been fitted to.
struct AttenuatedWaves {
  Relaxation relaxation;
  QualityFactor target;
};

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_RELAXATION_H_
