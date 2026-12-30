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

/// The fit of the attenuation in the band `band` for a material with `mechanisms` relaxation
/// mechanisms, at least one: takes the quality factor, writes the relaxation frequencies `omega`
/// and the entries `theta` of the source matrix, and replaces the modulus by the unrelaxed one.
void fitAttenuation(std::size_t mechanisms,
                    const QualityFactor& qp,
                    const FrequencyBand& band,
                    double& lambda,
                    double* omega,
                    double (*theta)[1]);

template <std::size_t Mechanisms>
void fitAttenuation(seissol::model::ViscoAcousticMaterial<Mechanisms>& vm,
                    double freqCentral,
                    double freqRatio) {
  if constexpr (Mechanisms > 0) {
    fitAttenuation(Mechanisms,
                   vm.qualityFactorP(),
                   FrequencyBand{.central = freqCentral, .ratio = freqRatio},
                   vm.lambda,
                   vm.omega,
                   vm.theta);
  }
}

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOACOUSTIC_ATTENUATION_H_
