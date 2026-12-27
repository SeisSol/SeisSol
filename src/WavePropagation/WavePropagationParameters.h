// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_WAVEPROPAGATIONPARAMETERS_H_
#define SEISSOL_SRC_WAVEPROPAGATION_WAVEPROPAGATIONPARAMETERS_H_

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
};

} // namespace seissol::initializer::parameters

#endif // SEISSOL_SRC_WAVEPROPAGATION_WAVEPROPAGATIONPARAMETERS_H_
