// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_BACKBONE_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_BACKBONE_H_

#include <cstddef>
#include <vector>

namespace seissol::model::plasticity {

/**
 * The elements of a solid with hysteresis, as soils have it (Iwan, 1967): elastic, perfectly
 * plastic ones, which bear the deviator of the stress in parallel and yield one after the other.
 *
 * The element n has a share w_n of the shear modulus G. Its stress s_n changes with the deviatoric
 * strain e by 2 G w_n de, and its norm sqrt(0.5 s_n : s_n) stays within the strength
 * y_n G gamma_r, whatever the rate of the strain. Under a shear strain gamma that only grows, the
 * elements together so follow a chain of straight lines, here one close to the backbone curve
 *
 *   tau = G gamma / (1 + (gamma / gamma_r)^a)
 *
 * of a soil with the reference strain gamma_r and the exponent a (Hardin and Drnevich, 1972, with
 * a = 1; Darendeli, 2001, with a = 0.919), and under any other shear the rules of Masing (1926).
 *
 * All strains here are in units of gamma_r, and all stresses in units of G gamma_r. The code
 * generator writes what the elements do in a step (kernels.plasticity.Elements in codegen).
 */
struct Backbone {
  /// The strain up to which the elements follow the curve; beyond it, all of them have yielded, and
  /// the stress stays as it is.
  static constexpr double LargestStrain = 1000;

  /// the shares w_n of the elements in the shear modulus, the element that yields first being the
  /// first one; their sum is one
  std::vector<double> shares;
  /// the strengths y_n of the elements
  std::vector<double> strengths;
  /// how far the stress of the elements lies above the curve at most, and about how far below it,
  /// relative to the curve
  double deviation{};

  /**
   * The `count` elements (at least two) that stay as close to the curve with the exponent
   * `exponent` (in (0, 1], as a larger one makes the curve fall again, which no such elements can)
   * as so many can: the stress of the elements is off from it by the same share at every strain
   * where an element yields, and, the other way, between them.
   */
  static Backbone sample(std::size_t count, double exponent);

  /// The stress of the curve with the exponent `exponent` at the strain `strain`.
  static double curve(double strain, double exponent);

  /// The stress of all elements at the strain `strain`, after a load that only grew.
  [[nodiscard]] double stressAt(double strain) const;

  /// What each element bears of the stress `stress`, after a load that only grew: at most its
  /// strength, also where the elements cannot bear the stress together.
  [[nodiscard]] std::vector<double> stressesUnder(double stress) const;
};

} // namespace seissol::model::plasticity

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_BACKBONE_H_
