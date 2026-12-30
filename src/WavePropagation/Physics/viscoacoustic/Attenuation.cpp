// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Attenuation.h"

#include "WavePropagation/Physics/Relaxation.h"

#include <algorithm>
#include <cstddef>
#include <numbers>

namespace seissol::physics {

void fitAttenuation(std::size_t mechanisms,
                    const QualityFactor& qp,
                    const FrequencyBand& band,
                    double& lambda,
                    double* omega,
                    double (*theta)[1]) {
  const auto relaxation = Relaxation::fit(mechanisms, qp, band);
  std::ranges::copy(relaxation.frequencies, omega);

  lambda = relaxation.unrelaxedModulus(lambda, 2 * std::numbers::pi * band.central);
  for (std::size_t i = 0; i < mechanisms; ++i) {
    theta[i][0] = -lambda * relaxation.coefficients[i];
  }
}

} // namespace seissol::physics
