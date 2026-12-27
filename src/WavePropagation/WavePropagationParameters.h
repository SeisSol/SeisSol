// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_WAVEPROPAGATIONPARAMETERS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_WAVEPROPAGATIONPARAMETERS_H_

#include <array>
#include <string>

namespace seissol::initializer::parameters {

/// The numerical flux between two cells: the exact solution of the Riemann problem at their face
/// (Godunov), or the central flux with a penalty on the jump, by the larger of their maximum wave
/// speeds (Rusanov). The faces of boundary conditions, those between a solid and a fluid, and those
/// whose state model::coupledGodunov() gives take the Godunov flux whatever a run asks for.
enum class NumericalFlux { Godunov, Rusanov };

inline std::string fluxToString(NumericalFlux flux) {
  if (flux == NumericalFlux::Godunov) {
    return "Godunov flux";
  }
  if (flux == NumericalFlux::Rusanov) {
    return "Rusanov flux";
  }
  return "(unknown flux)";
}

/// The bound at which the damage and the breakage stop growing; that of the breakage is one (see
/// docs/damage.rst). What reaches it is up to DamageStop.
enum class DamageSaturation {
  /// The critical damage of the strain direction at a point, at that time.
  Critical,
  /// One, the rule of Niu et al.: the damage passes the critical damage, and the breakage grows
  /// out of it.
  One,
  /// The smallest critical damage of all strain directions: the solid carries waves with it
  /// however the strain turns later, also without a breakage to take over.
  Convex
};

/// What stops growing once it reaches the bound (DamageSaturation), and what becomes of the
/// polynomials a cell holds of the damage and the breakage, which cannot follow a field that stops
/// at some of its nodes and grows at others (see docs/damage.rst). A node that stops on its own
/// needs a bound that does not move with its strain, so any but DamageSaturation::Critical.
enum class DamageStop {
  /// A point, once the largest value at the nodes of its cell reaches the bound: the polynomials
  /// then stay below it.
  Cell,
  /// Each node on its own. The polynomials are limited, compressed towards their mean over the
  /// cell where they pass the largest bound in it or fall below zero, and each node keeps its own
  /// damage and breakage next to them (LTS::InternalDeviation).
  Point,
  /// Each node on its own, with the limited polynomials alone.
  Limiter
};

/// The parameters of the damage-breakage rheology that belong to the model rather than to a point
/// of the mesh, so they come from the parameter file ([equations]) and not from easi (see
/// docs/damage.rst). The defaults are a run with damage but without breakage or healing, the
/// configuration the model is usually compared against first: the damage then grows to the
/// critical damage of the strain direction of a cell and stops there, where the solid branch stops
/// describing anything and there is no breakage to take over.
struct DamageParameters {
  double breakageRate{0.0};
  double healingRate{0.0};
  /// Width of the smoothed step from damage to breakage. It divides, so it must not be zero even
  /// where breakage is switched off.
  double betaAlpha{1.0};
  /// Coefficients of the granular branch, aB0 to aB3.
  std::array<double, 4> granular{};
  /// Whether the boundaries hold the background stress of the initial strain: the stress a cell
  /// transports is then its perturbation of the stress the undamaged material has under the initial
  /// strain (DamageMaterial::backgroundStress), so that a free surface acts on the perturbation and
  /// the background stays as it is there, as if an outer load held it, and a fault takes the
  /// background as its initial stress. A background that the free surface does not balance (one
  /// with a traction on it) is then no reason for the surface to move. Off, a free surface frees
  /// the total stress.
  bool heldBackground{false};
  DamageSaturation saturation{DamageSaturation::Critical};
  DamageStop stop{DamageStop::Cell};
};

/// How a run propagates the waves, from the section `Equations` of the parameter file: the
/// numerical fluxes, the attenuation, how the cells sample their material, and gravity.
struct WavePropagationParameters {
  NumericalFlux flux{NumericalFlux::Godunov};
  // the flux at the faces of the cells next to a fault (one of the two cells has a fault face)
  NumericalFlux fluxNearFault{NumericalFlux::Godunov};
  // the attenuation of the viscoelastic and viscoacoustic materials: its central frequency (Hz),
  // and the ratio of the highest to the lowest frequency of the band it holds for (read only for
  // runs with one of them)
  double freqCentral{};
  double freqRatio{1.0};
  // the material of a cell averaged over the cell, rather than taken at its barycenter
  bool useCellHomogenizedMaterial{true};
  // whether the material is sampled at points inside each cell as well, besides the one material of
  // the cell (see NodalMaterial); the reader defaults to what the build forms the operator from
  bool materialNodal{false};
  // a cell whose impedances spread by more than this ratio over the points its material is sampled
  // at is weight-adjusted (see WeightAdjustable); zero where no cell is. The reader defaults to 2
  // where the build can weight-adjust a cell.
  double weightAdjustedRatio{0.0};
  // and where its impedances, less their projection onto the polynomials of one degree below the
  // cell's, still spread by more than this ratio (see ImpedanceJump); one or less where every cell
  // whose impedances spread as much is
  double weightAdjustedJumpRatio{2.0};
  // of the free surface with gravity
  double gravitationalAcceleration{9.81};
  // of a damaged material (read only for runs with one)
  DamageParameters damage;
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_WAVEPROPAGATION_WAVEPROPAGATIONPARAMETERS_H_
