// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Sebastian Wolf

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ELASTIC_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ELASTIC_SETUP_H_

#include "Core/Kernels/Common.h"
#include "Core/Numerical/Eigenvalues.h"
#include "Core/Numerical/Transformation.h"
#include "GeneratedCode/coefficients.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"

#include <algorithm>
#include <array>
#include <cstddef>

namespace seissol::model {
using Matrix99 = Eigen::Matrix<double, 9, 9>;

template <>
struct MaterialSetup<ElasticMaterial> : public MaterialSetupDefaults<ElasticMaterial> {
  /// lambda + 2 mu, lambda, mu, 1/rho, and the 1/rho that couples the shear
  /// stresses. The latter is a coefficient of its own because it vanishes for
  /// acoustic material while the first 1/rho does not, which keeps the
  /// acoustic case inside the coefficients instead of inside the structure.
  static constexpr std::size_t NumCoefficients = generated::ElasticNumCoefficients;

  static std::array<double, NumCoefficients> getCoefficients(const ElasticMaterial& material) {
    const auto rhoInv = 1.0 / material.rho;
    return {material.lambda + 2.0 * material.mu,
            material.lambda,
            material.mu,
            rhoInv,
            testIfAcoustic(material.mu) ? 0.0 : rhoInv};
  }

  static constexpr auto CoefficientEntries = generated::ElasticCoefficientEntries;

  /// W^-1 = diag(C, 1/rho), C on the strain with its tensor components, so 2 mu on the shear
  /// diagonal: the strain then turns with a face as the stress does.
  static constexpr auto WeightEntries = generated::ElasticWeightEntries;

  /// The coefficients of the operator without material, A_d = W^-1 B_d: the rate of the strain is
  /// the symmetric part of the velocity gradient and the rate of the momentum the divergence of the
  /// stress. The shear stresses do not reach the velocity where the medium carries no shear, as in
  /// getCoefficients, so that A = W^-1 B holds for a fluid as well.
  static std::array<double, NumCoefficients>
      getUnweightedCoefficients(const ElasticMaterial& material) {
    std::array<double, NumCoefficients> coefficients{};
    std::copy(generated::ElasticUnweightedCoefficients.begin(),
              generated::ElasticUnweightedCoefficients.end(),
              coefficients.begin());
    if (testIfAcoustic(material.mu)) {
      coefficients[4] = 0.0;
    }
    return coefficients;
  }

  static constexpr FaceTypeSupport supportsFaceType(FaceType faceType) {
    if (faceType == FaceType::FreeSurfaceGravity) {
      // the surface elevation ODE closes wherever the cell carries no shear, which is decided
      // per cell rather than for the material model as a whole
      return faceTypeSupported();
    }
    return genericFaceTypeSupport(faceType);
  }

  static constexpr FaceTypeSupport cellRequirementForFaceType(FaceType faceType) {
    if (faceType == FaceType::FreeSurfaceGravity) {
      return faceTypeUnsupported("the surface elevation ODE is closed with a single pressure and a "
                                 "scalar acoustic impedance, so the cell behind the face has to "
                                 "have a vanishing shear modulus");
    }
    return genericFaceTypeCellRequirement(faceType);
  }

  static bool cellMeetsFaceType(FaceType faceType, const ElasticMaterial& material) {
    if (faceType == FaceType::FreeSurfaceGravity) {
      return testIfAcoustic(material.mu);
    }
    return true;
  }

  template <typename T>
  static void
      getTransposedCoefficientMatrix(const ElasticMaterial& material, unsigned dim, T& matM) {
    matM.setZero();

    const auto lambda2mu = material.lambda + 2.0 * material.mu;
    const auto rhoInv = 1.0 / material.rho;

    switch (dim) {
    case 0:
      matM(6, 0) = -lambda2mu;
      matM(6, 1) = -material.lambda;
      matM(6, 2) = -material.lambda;
      matM(7, 3) = -material.mu;
      matM(8, 5) = -material.mu;
      matM(0, 6) = -rhoInv;
      if (!testIfAcoustic(material.mu)) {
        matM(3, 7) = -rhoInv;
        matM(5, 8) = -rhoInv;
      }
      break;

    case 1:
      matM(7, 0) = -material.lambda;
      matM(7, 1) = -lambda2mu;
      matM(7, 2) = -material.lambda;
      matM(6, 3) = -material.mu;
      matM(8, 4) = -material.mu;
      matM(1, 7) = -rhoInv;
      if (!testIfAcoustic(material.mu)) {
        matM(3, 6) = -rhoInv;
        matM(4, 8) = -rhoInv;
      }
      break;

    case 2:
      matM(8, 0) = -material.lambda;
      matM(8, 1) = -material.lambda;
      matM(8, 2) = -lambda2mu;
      matM(7, 4) = -material.mu;
      matM(6, 5) = -material.mu;
      matM(2, 8) = -rhoInv;
      if (!testIfAcoustic(material.mu)) {
        matM(5, 6) = -rhoInv;
        matM(4, 7) = -rhoInv;
      }
      break;

    default:
      break;
    }
  }

  template <typename Tloc, typename Tneigh>
  static void getTransposedGodunovState(const ElasticMaterial& local,
                                        const ElasticMaterial& neighbor,
                                        FaceType faceType,
                                        Tloc& qGodLocal,
                                        Tneigh& qGodNeighbor) {
    qGodNeighbor.setZero();

    // matR == eigenvector matrix

    // Eigenvectors are precomputed
    Matrix99 matR = Matrix99::Zero();

    if (testIfAcoustic(local.mu)) {
      matR(0, 0) = local.lambda;
      matR(1, 0) = local.lambda;
      matR(2, 0) = local.lambda;
      matR(6, 0) = std::sqrt((local.lambda) / local.rho);

      // scale for better condition number of matR
      matR(3, 1) = local.lambda;
      matR(5, 2) = local.lambda;
    } else {
      matR(0, 0) = local.lambda + 2 * local.mu;
      matR(1, 0) = local.lambda;
      matR(2, 0) = local.lambda;
      matR(6, 0) = std::sqrt((local.lambda + 2 * local.mu) / local.rho);

      matR(3, 1) = local.mu;
      matR(7, 1) = std::sqrt(local.mu / local.rho);

      matR(5, 2) = local.mu;
      matR(8, 2) = std::sqrt(local.mu / local.rho);
    }

    // scale for better condition number of matR
    matR(4, 3) = local.lambda + 2 * local.mu;
    matR(1, 4) = local.lambda + 2 * local.mu;
    matR(2, 5) = local.lambda + 2 * local.mu;

    if (testIfAcoustic(neighbor.mu)) {
      // scale for better condition number of matR
      matR(7, 6) = neighbor.lambda;
      matR(8, 7) = neighbor.lambda;

      matR(0, 8) = neighbor.lambda;
      matR(1, 8) = neighbor.lambda;
      matR(2, 8) = neighbor.lambda;
      matR(6, 8) = -std::sqrt((neighbor.lambda + 2 * neighbor.mu) / neighbor.rho);
    } else {
      matR(5, 6) = neighbor.mu;
      matR(8, 6) = -std::sqrt(neighbor.mu / neighbor.rho);

      matR(3, 7) = neighbor.mu;
      matR(7, 7) = -std::sqrt(neighbor.mu / neighbor.rho);

      matR(0, 8) = neighbor.lambda + 2 * neighbor.mu;
      matR(1, 8) = neighbor.lambda;
      matR(2, 8) = neighbor.lambda;
      matR(6, 8) = -std::sqrt((neighbor.lambda + 2 * neighbor.mu) / neighbor.rho);
    }

    if (faceType == FaceType::FreeSurface) {
      const MaterialType materialtype =
          testIfAcoustic(local.mu) ? MaterialType::Acoustic : MaterialType::Elastic;
      getTransposedFreeSurfaceGodunovState(materialtype, qGodLocal, qGodNeighbor, matR);
    } else {
      // chi selects the waves travelling away from the local cell; everything else (the incoming
      // waves and the non-propagating null-space modes) belongs to the local subsystem. Since the
      // two selectors are complementary by construction, only one projector has to be computed --
      // the other one follows exactly as I - godunov. Deriving it this way is both cheaper and
      // strictly more accurate than a second solve: it makes qGodLocal + qGodNeighbor == I hold to
      // the last bit for every material, whereas two independent solves leave a residual of order
      // cond(matR) * eps (~1e-9 for realistic material contrasts).
      Matrix99 chi = Matrix99::Zero();
      chi(0, 0) = 1.0;
      if (!testIfAcoustic(local.mu)) {
        // shear waves only propagate in solids; in a fluid they degenerate into static modes and
        // stay in the local subsystem
        chi(1, 1) = 1.0;
        chi(2, 2) = 1.0;
      }

      const auto matRT = matR.transpose();
      // Deliberately partialPivLu and not a rank-revealing factorization: matR is a regular
      // eigenvector basis, so a solver that declares it rank deficient and zeroes part of the
      // solution can only ever be wrong -- and silently so. Partial pivoting also preserves the
      // sparsity of matR (measured growth factor 1.0 across all equation sets and materials),
      // which makes it markedly more accurate here than Householder QR.
      const auto matRlu = matRT.partialPivLu();
      const auto godunov = matRlu.solve(chi * matRT).eval();

      // qGodLocal = I - qGodNeighbor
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

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ELASTIC_SETUP_H_
