// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_ATTENUATION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_ATTENUATION_H_

#include <cstddef>

namespace seissol::model {
template <std::size_t>
struct ViscoElasticMaterial;
} // namespace seissol::model

namespace seissol::physics {

/// The fit of the attenuation for a material with `mechanisms` relaxation mechanisms, at least one:
/// takes the quality factors, writes the relaxation frequencies `omega` and the entries `theta` of
/// the source matrix, and replaces the moduli by the unrelaxed ones. In a source file, as the
/// decompositions of Eigen take long to compile.
void fitAttenuation(std::size_t mechanisms,
                    double qp,
                    double qs,
                    double freqCentral,
                    double freqRatio,
                    double& lambda,
                    double& mu,
                    double* omega,
                    double (*theta)[3]);

template <std::size_t Mechanisms>
void fitAttenuation(seissol::model::ViscoElasticMaterial<Mechanisms>& vm,
                    double freqCentral,
                    double freqRatio) {
  if constexpr (Mechanisms > 0) {
    fitAttenuation(
        Mechanisms, vm.qp, vm.qs, freqCentral, freqRatio, vm.lambda, vm.mu, vm.omega, vm.theta);
  }
}

} // namespace seissol::physics

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_VISCOELASTIC_ATTENUATION_H_
