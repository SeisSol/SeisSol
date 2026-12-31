// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf
// SPDX-FileContributor: Jinwen Pan

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_SETUP_H_

#include "Core/Numerical/Eigenvalues.h"
#include "Core/Numerical/Transformation.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"

namespace seissol::model {
using Matrix44 = Eigen::Matrix<double, 4, 4>;

template <>
struct MaterialSetup<AcousticMaterial> : public MaterialSetupDefaults<AcousticMaterial> {
  static constexpr FaceTypeSupport supportsFaceType(FaceType /*faceType*/) {
    // The free surface with gravity is formulated for exactly this material: one pressure,
    // no shear waves, impedance sqrt(K rho).
    return faceTypeSupported();
  }

  template <typename T>
  static void
      getTransposedCoefficientMatrix(const AcousticMaterial& material, unsigned dim, T& matM) {
    matM.setZero();

    const double rhoInv = 1.0 / material.rho;

    switch (dim) {
    case 0:
      matM(1, 0) = -material.lambda;
      matM(0, 1) = -rhoInv;
      break;

    case 1:
      matM(2, 0) = -material.lambda;
      matM(0, 2) = -rhoInv;
      break;

    case 2:
      matM(3, 0) = -material.lambda;
      matM(0, 3) = -rhoInv;
      break;

    default:
      break;
    }
  }

  template <typename Tloc, typename Tneigh>
  static void getTransposedGodunovState(const AcousticMaterial& local,
                                        const AcousticMaterial& neighbor,
                                        FaceType faceType,
                                        Tloc& qGodLocal,
                                        Tneigh& qGodNeighbor) {
    qGodNeighbor.setZero();

    // Eigenvector matrix for acoustic wave equation
    // The acoustic system has 4 quantities: pressure p and velocities (v1, v2, v3)
    // Coefficient matrices use negative sign convention to match elastic: A = [[0, -lambda],
    // [-1/rho, 0]] This gives eigenvalues ±√(lambda/rho) = ±c (acoustic wave speed)
    Matrix44 matR = Matrix44::Zero();

    // Column 0: outgoing acoustic wave (eigenvalue +c) - ALWAYS uses local material
    matR(0, 0) = local.lambda;                        // pressure component
    matR(1, 0) = std::sqrt(local.lambda / local.rho); // normal velocity component

    // Column 1: incoming wave from the neighbor
    matR(0, 1) = neighbor.lambda;                            // pressure component
    matR(1, 1) = -std::sqrt(neighbor.lambda / neighbor.rho); // normal velocity (opposite sign)

    // Columns 2-3: transverse modes (eigenvalue 0, non-propagating)
    // These modes are needed for matrix invertibility but don't propagate
    matR(2, 2) = local.lambda;
    matR(3, 3) = local.lambda;

    if (holdsQuantities(faceType)) {
      // a free surface holds the pressure, and a wall, which a fluid slides along in any case, the
      // normal velocity; the state of the cell and the wave of column 0 give the other one (see
      // getTransposedBoundaryGodunovState())
      const int held = faceType == FaceType::FreeSurface ? 0 : 1;
      const int free = 1 - held;
      qGodLocal.setZero();
      qGodLocal(held, free) = -matR(free, 0) / matR(held, 0);
      qGodLocal(free, free) = 1.0;
      setComplement(AcousticMaterial::NumElasticQuantities, qGodLocal, qGodNeighbor);
    } else {
      // Godunov flux: select outgoing characteristics (positive eigenvalue).
      // The complementary selector (incoming wave + transverse null-space modes) is not formed
      // explicitly; qGodLocal follows exactly as I - godunov, which keeps
      // qGodLocal + qGodNeighbor == I bit-exact and saves one solve.
      Matrix44 chi = Matrix44::Zero();

      // Select column 0 (outgoing wave)
      chi(0, 0) = 1.0;

      const auto matRT = matR.transpose();
      // Deliberately partialPivLu and not a rank-revealing factorization; cf. elastic/Setup.h
      const auto matRlu = matRT.partialPivLu();
      const auto godunov = matRlu.solve(chi * matRT).eval();

      // Godunov matrices: qGodLocal = I - godunov^T, qGodNeighbor = godunov^T
      for (unsigned i = 0; i < godunov.cols(); ++i) {
        for (unsigned j = 0; j < godunov.rows(); ++j) {
          const double identity = (i == j) ? 1.0 : 0.0;
          qGodLocal(i, j) = identity - godunov(i, j);
          qGodNeighbor(i, j) = godunov(i, j);
        }
      }
    }
  }
};
} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_SETUP_H_
