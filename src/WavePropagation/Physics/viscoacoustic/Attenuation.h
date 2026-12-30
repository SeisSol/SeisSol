// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_ATTENUATION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_ATTENUATION_H_

#include "WavePropagation/Physics/Relaxation.h"

#include <cstddef>

namespace seissol::model {
template <std::size_t>
struct ViscoAcousticMaterial;
} // namespace seissol::model

namespace seissol::physics {

/// Lets the waves of a material relax as `relaxation`: writes the relaxation frequencies to `omega`
/// and the entries of the source matrix to `theta`, and replaces the modulus, which is the one at
/// the frequency `central` (Hz), by the unrelaxed one.
void setAttenuation(const Relaxation& relaxation,
                    double central,
                    double& lambda,
                    double* omega,
                    double (*theta)[1]);

/// The attenuation of `vm` by the relaxation mechanisms that the material file gives, or else by
/// those that follow its quality factor the closest in the band of the frequency ratio `freqRatio`
/// around `freqCentral` (Hz).
template <std::size_t Mechanisms>
void fitAttenuation(seissol::model::ViscoAcousticMaterial<Mechanisms>& vm,
                    double freqCentral,
                    double freqRatio) {
  if constexpr (Mechanisms > 0) {
    const FrequencyBand band{.central = freqCentral, .ratio = freqRatio};
    setAttenuation(vm.mechanisms.given() ? vm.mechanisms.relaxation(0, band)
                                         : Relaxation::fit(Mechanisms, vm.qualityFactorP(), band),
                   freqCentral,
                   vm.lambda,
                   vm.omega,
                   vm.theta);
  }
}

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_ATTENUATION_H_
