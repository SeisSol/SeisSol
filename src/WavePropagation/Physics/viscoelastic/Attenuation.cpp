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

void setAttenuation(const Relaxation& waveP,
                    const Relaxation& waveS,
                    double central,
                    double& lambda,
                    double& mu,
                    double* omega,
                    double (*theta)[3]) {
  std::ranges::copy(waveP.frequencies, omega);

  // for anisotropy, use the following moduli here:
  //    (c11+c22+c33) / 3 for lambda + 2 mu, and (c44+c55+c66) / 3 for mu
  const double omegaCentral = 2 * std::numbers::pi * central;
  const double modulusP = waveP.unrelaxedModulus(lambda + 2 * mu, omegaCentral);
  const double modulusS = waveS.unrelaxedModulus(mu, omegaCentral);

  for (std::size_t i = 0; i < waveP.coefficients.size(); ++i) {
    const double t1 = -modulusP * waveP.coefficients[i];
    const double t2 = -2.0 * modulusS * waveS.coefficients[i];
    theta[i][0] = t1;
    theta[i][1] = t1 - t2;
    theta[i][2] = t2;
  }

  mu = modulusS;
  lambda = modulusP - 2 * modulusS;
}

} // namespace seissol::physics
