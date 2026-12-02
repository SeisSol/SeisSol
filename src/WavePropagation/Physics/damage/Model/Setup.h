// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_MODEL_SETUP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_MODEL_SETUP_H_

#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/damage/Model/Datastructures.h"

#include <array>
#include <cstddef>
#include <utils/logger.h>

namespace seissol::model {

/// The directional flux Jacobian of an isotropic linearization, at the moduli
/// passed in.
///
/// The structure is that of an elastic material embedded in eleven quantities
/// -- the two internal variables carry no flux. It is neither the constitutive
/// law, which the kernels evaluate pointwise, nor the operator the
/// Cauchy-Kovalevskaya recursion transports by, which the damageTransport
/// kernel assembles once per step from the tangent at the cell mean.
template <typename T>
void getTransposedCoefficientMatrix(
    const DamageMaterial& material, unsigned dim, double lambdaEff, double muEff, T& matM) {
  matM.setZero();

  const double rhoInv = 1.0 / material.rho;

  // The strain equations transport the symmetric velocity gradient. Voigt
  // order is xx, yy, zz, xy, yz, xz, so the shear row of a direction is the
  // one naming it, and it takes a half from each of the two velocities.
  constexpr std::size_t Normal[3] = {0, 1, 2};
  constexpr std::size_t Shear[3][2] = {{3, 5}, {3, 4}, {4, 5}};
  constexpr std::size_t ShearVelocity[3][2] = {{1, 2}, {0, 2}, {1, 0}};

  const std::size_t v = 6 + dim;
  matM(v, Normal[dim]) = -1.0;
  for (std::size_t k = 0; k < 2; ++k) {
    matM(6 + ShearVelocity[dim][k], Shear[dim][k]) = -0.5;
  }

  // The momentum equations transport the traction of a face normal to the
  // direction. Only the isotropic part couples across components.
  for (std::size_t i = 0; i < 3; ++i) {
    matM(i, 6 + dim) = -lambdaEff * rhoInv;
  }
  matM(dim, 6 + dim) -= 2.0 * muEff * rhoInv;
  for (std::size_t k = 0; k < 2; ++k) {
    matM(Shear[dim][k], 6 + ShearVelocity[dim][k]) = -2.0 * muEff * rhoInv;
  }
}

/// What the generic setup asks of this material.
///
/// The coefficient matrix it hands out is that of the undamaged medium: what
/// is formed from it once, at setup -- the plane wave of an initial condition,
/// say -- sees the material before any damage. What follows the damage is
/// formed per step: the operator the recursion transports by, from the tangent
/// at the cell mean and the Jacobian rows fillStarMatrices keeps, the
/// constitutive law at the points, and the bounds the faces are scaled with.
template <>
struct MaterialSetup<DamageMaterial> : public MaterialSetupDefaults<DamageMaterial> {
  template <typename T>
  static void
      getTransposedCoefficientMatrix(const DamageMaterial& material, unsigned dim, T& matM) {
    seissol::model::getTransposedCoefficientMatrix(
        material, dim, material.lambda0, material.mu0, matM);
  }

  /// A flux Jacobian of this material is as wide as its state; what a cell
  /// keeps under the name of the transported operator is the geometry, which
  /// is three numbers.
  ///
  /// The tensor that holds it is generated only for the solver that assembles
  /// its operator per step. Every build compiles every material's setup, so
  /// where that tensor does not exist this falls back to the default -- which
  /// nothing then reads, because nothing in such a build is this material.
#ifdef SEISSOL_KERNELS_NONLINEARCK
  using CoefficientView = init::transport::view<0>;
  static constexpr std::size_t CoefficientSize = tensor::transport::size(0);
#endif

  /// The Jacobian of the element, one row per reference direction.
  ///
  /// The operator this material transports by follows the state, so what a
  /// cell keeps is the geometry it was meshed with; the operator itself is
  /// assembled from it once per step, together with the tangent of the stress
  /// at the cell mean.
  static void fillStarMatrices(const DamageMaterial& /*material*/,
                               const double gradXi[3],
                               const double gradEta[3],
                               const double gradZeta[3],
                               real starMatrices[3][tensor::star::size(0)]) {
    const double* const gradients[3] = {gradXi, gradEta, gradZeta};
    for (std::size_t reference = 0; reference < 3; ++reference) {
      for (std::size_t axis = 0; axis < 3; ++axis) {
        starMatrices[reference][axis] = static_cast<real>(gradients[reference][axis]);
      }
    }
  }

  template <typename Tloc, typename Tneigh>
  static void getTransposedGodunovState(const DamageMaterial& /*local*/,
                                        const DamageMaterial& /*neighbor*/,
                                        FaceType /*faceType*/,
                                        Tloc& /*qGodLocal*/,
                                        Tneigh& /*qGodNeighbor*/) {
    // A Godunov state maps the state onto itself, and what this material
    // transports is wider than its state; its faces are scaled from the flux
    // instead, where the pair of matrices is built.
    logError() << "A damaged material has no Godunov state.";
  }

  static DamageMaterial
      getRotatedMaterialCoefficients(const std::array<double, 36>& /*rotationParameters*/,
                                     const DamageMaterial& material) {
    // Isotropic in its undamaged moduli, and the damage is a scalar: nothing
    // to rotate.
    return material;
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_MODEL_SETUP_H_
