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

void setAttenuation(const Relaxation& relaxation,
                    double central,
                    double& lambda,
                    double* omega,
                    double (*theta)[1]) {
  std::ranges::copy(relaxation.frequencies, omega);

  lambda = relaxation.unrelaxedModulus(lambda, 2 * std::numbers::pi * central);
  for (std::size_t i = 0; i < relaxation.coefficients.size(); ++i) {
    theta[i][0] = -lambda * relaxation.coefficients[i];
  }
}

} // namespace seissol::physics
