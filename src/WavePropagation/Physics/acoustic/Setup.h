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

#include "Core/Kernels/Common.h"
#include "Core/Numerical/Eigenvalues.h"
#include "Core/Numerical/Transformation.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"

#include <algorithm>
#include <array>
#include <cstddef>

namespace seissol::model {
using Matrix44 = Eigen::Matrix<double, 4, 4>;

template <>
struct MaterialSetup<AcousticMaterial> : public MaterialSetupDefaults<AcousticMaterial> {
  /// lambda and 1/rho.
  static constexpr std::size_t NumCoefficients = generated::AcousticNumCoefficients;

  static std::array<double, NumCoefficients> getCoefficients(const AcousticMaterial& material) {
    return {material.lambda, 1.0 / material.rho};
  }

  static constexpr auto CoefficientEntries = generated::AcousticCoefficientEntries;

  /// W^-1 = diag(lambda, 1/rho, 1/rho, 1/rho).
  static constexpr auto WeightEntries = generated::AcousticWeightEntries;

  /// The coefficients of the operator without material, A_d = W^-1 B_d: the rate of the
  /// compression is the divergence of the velocity, the momentum rate the gradient of the
  /// pressure.
  static std::array<double, NumCoefficients>
      getUnweightedCoefficients(const AcousticMaterial& /*material*/) {
    std::array<double, NumCoefficients> coefficients{};
    std::copy(generated::AcousticUnweightedCoefficients.begin(),
              generated::AcousticUnweightedCoefficients.end(),
              coefficients.begin());
    return coefficients;
  }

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

    if (faceType != FaceType::FreeSurface) {
      // For internal faces: Column 1 is incoming wave from neighbor
      matR(0, 1) = neighbor.lambda;                            // pressure component
      matR(1, 1) = -std::sqrt(neighbor.lambda / neighbor.rho); // normal velocity (opposite sign)
    } else {
      // For free surface: Column 1 should also use local material (no neighbor)
      matR(0, 1) = local.lambda;                         // pressure component
      matR(1, 1) = -std::sqrt(local.lambda / local.rho); // normal velocity (opposite sign)
    }

    // Columns 2-3: transverse modes (eigenvalue 0, non-propagating)
    // These modes are needed for matrix invertibility but don't propagate
    matR(2, 2) = local.lambda;
    matR(3, 3) = local.lambda;

    if (faceType == FaceType::FreeSurface) {
      for (size_t i = 0; i < 4; i++) {
        for (size_t j = 0; j < 4; j++) {
          qGodNeighbor(i, j) = std::numeric_limits<double>::signaling_NaN();
        }
      }
      qGodLocal.setZero();

      // Free surface boundary condition for acoustic materials
      // - Couple normal traction (pressure) to normal velocity: qGodLocal(0, 1) =
      // -matR(1,0)/matR(0,0)
      qGodLocal(0, 1) = -matR(1, 0) / matR(0, 0);
      qGodLocal(1, 1) = 1.0; // normal velocity
    } else {
      // Godunov flux: select outgoing characteristics (positive eigenvalue).
      // The complementary selector (incoming wave + transverse null-space modes) is not formed
      // explicitly; qGodLocal follows exactly as I - godunov, which keeps
      // qGodLocal + qGodNeighbor == I bit-exact and saves one solve.
      Matrix44 chi = Matrix44::Zero();

      // Select column 0 (outgoing wave)
      chi(0, 0) = 1.0;

      const auto matRT = matR.transpose();
      // Deliberately partialPivLu and not a rank-revealing factorization; cf. ElasticSetup.h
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
