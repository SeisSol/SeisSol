// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_ATTENUATION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_ATTENUATION_H_

#include "WavePropagation/Physics/Relaxation.h"

#include <cstddef>

namespace seissol::model {
template <std::size_t>
struct ViscoElasticMaterial;
} // namespace seissol::model

namespace seissol::physics {

/// Lets the P waves of a material relax as `waveP` and its S waves as `waveS`, which have the same
/// relaxation frequencies: writes these to `omega` and the entries of the source matrix to `theta`,
/// and replaces the moduli, which are those at the frequency `central` (Hz), by the unrelaxed ones.
void setAttenuation(const Relaxation& waveP,
                    const Relaxation& waveS,
                    double central,
                    double& lambda,
                    double& mu,
                    double* omega,
                    double (*theta)[3]);

/// The attenuation of `vm` by the relaxation mechanisms that the material file gives, or else by
/// those that follow its quality factors the closest in the band of the frequency ratio `freqRatio`
/// around `freqCentral` (Hz).
template <std::size_t Mechanisms>
void fitAttenuation(seissol::model::ViscoElasticMaterial<Mechanisms>& vm,
                    double freqCentral,
                    double freqRatio) {
  if constexpr (Mechanisms > 0) {
    const FrequencyBand band{.central = freqCentral, .ratio = freqRatio};
    const auto relaxationOf = [&](std::size_t kind, const QualityFactor& quality) {
      return vm.mechanisms.given() ? vm.mechanisms.relaxation(kind, band)
                                   : Relaxation::fit(Mechanisms, quality, band);
    };
    setAttenuation(relaxationOf(0, vm.qualityFactorP()),
                   relaxationOf(1, vm.qualityFactorS()),
                   freqCentral,
                   vm.lambda,
                   vm.mu,
                   vm.omega,
                   vm.theta);
  }
}

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_ATTENUATION_H_
