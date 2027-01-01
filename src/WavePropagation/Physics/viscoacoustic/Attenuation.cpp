// SPDX-FileCopyrightText: 2023 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Attenuation.h"

#include <Eigen/Dense>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <math.h> // NOLINT(modernize-deprecated-headers)

namespace seissol::physics {

void fitAttenuation(std::size_t mechanisms,
                    double qp,
                    double freqCentral,
                    double freqRatio,
                    double& lambda,
                    double* omega,
                    double (*theta)[1]) {
  // (there is at least one mechanism)
  const std::size_t kMax = 2 * mechanisms - 1;

  const double w0 = 2 * M_PI * freqCentral;
  const double wmin = w0 / std::sqrt(freqRatio);

  Eigen::VectorXd w(kMax);

  if (mechanisms > 1) {
    const double logwmin = std::log(wmin);
    const double logfreqratio = std::log(freqRatio);
    for (std::size_t i = 0; i < kMax; ++i) {
      w(i) = std::exp(logwmin + (i / static_cast<double>(kMax - 1)) * logfreqratio);
    }
  } else {
    w(0) = w0;
  }

  for (size_t i = 0; i < mechanisms; ++i) {
    omega[i] = w(2 * i);
  }

  Eigen::MatrixXd matAP(kMax, mechanisms);

  for (size_t i = 0; i < kMax; ++i) {
    for (size_t j = 0; j < mechanisms; ++j) {
      const double wjsq = w(2 * j) * w(2 * j);
      const double wisq = w(i) * w(i);
      const double norm = wjsq + wisq;
      const double sc1 = w(2 * j) * w(i);
      matAP(i, j) = (sc1 + wjsq / qp) / norm;
    }
  }

  // conversions are to silence NVHPC
  const Eigen::VectorXd qpinv = Eigen::VectorXd::Constant(static_cast<std::int64_t>(kMax), 1 / qp);

  const auto matAPodc = matAP.completeOrthogonalDecomposition();

  Eigen::VectorXd alpha = matAPodc.solve(qpinv);

  double psi1p = 1;
  double psi2p = 0;
  for (size_t i = 0; i < mechanisms; ++i) {
    const double w0dw = w0 / w(2 * i);
    const double w0dwsq1 = 1 + w0dw * w0dw;
    psi1p = psi1p - alpha(i) / w0dwsq1;
    psi2p = psi2p + alpha(i) * (w0dw / w0dwsq1);
  }
  const double rp = std::sqrt(psi1p * psi1p + psi2p * psi2p);
  const double varP = lambda * (rp + psi1p) / (2 * rp * rp);

  const double varLambda = varP;
  for (size_t i = 0; i < mechanisms; ++i) {
    const double t1 = -varP * alpha(i);
    theta[i][0] = t1;
  }

  lambda = varLambda;
}

} // namespace seissol::physics
