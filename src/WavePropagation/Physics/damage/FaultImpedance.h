// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_FAULTIMPEDANCE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_FAULTIMPEDANCE_H_

#include "Core/Common/Marker.h"
#include "WavePropagation/Physics/damage/Datastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

/**
 * The Riemann problem at a node of a fault in a damaged material.
 *
 * The moduli a wave sees at a node of a fault follow the state there (the strain, the damage and
 * the breakage), so the impedance of a node is a property of a point and an instant rather than of
 * the material of the face, and it is a matrix: the tangent of a damaged stress mixes the two shear
 * modes and the normal one as an anisotropic stiffness does. A fault forms it where it has the
 * state, from what the material of the two sides gives it (NodalImpedanceParameters), at every
 * point and in every timestep (see dr::NodalImpedance).
 */
namespace seissol::model::damage {

/// What the impedance of a node needs from the material of the two sides.
///
/// Everything the effective moduli need except the state of the node itself.
/// The density and the undamaged moduli could be read back out of the wave
/// speeds of the face, but only if those mean the undamaged ones -- they are
/// kept here instead, where what they mean is written down. Not stored at all
/// where the impedance belongs to the face.
template <typename RealT>
struct NodalImpedanceParameters {
  RealT rhoPlus{};
  RealT lambda0Plus{};
  RealT mu0Plus{};
  RealT gammaRPlus{};
  RealT xi0Plus{};
  RealT rhoMinus{};
  RealT lambda0Minus{};
  RealT mu0Minus{};
  RealT gammaRMinus{};
  RealT xi0Minus{};
  /// The coefficients aB0 ... aB3 of the granular branch on each side. The
  /// stress blends it in with the breakage, and so does the tangent.
  RealT granularPlus[4]{};
  RealT granularMinus[4]{};
  /// The strain each side carries before the first timestep, rotated into the
  /// frame of this face. The tangent of the stress turns on the direction of
  /// the total strain, and at a fault the background dominates it.
  RealT epsInitPlus[6]{};
  RealT epsInitMinus[6]{};
  /// The stress of the undamaged material under the initial strain in the frame of this face, in
  /// Voigt order and the mean of the two sides (DamageMaterial::backgroundStress): the initial
  /// stress of the fault where the boundaries hold the background, and what the work of the
  /// traction of the fault leaves out where they do not, as the work of a fault leaves out its
  /// initial stress (see dr::friction_law::common::accumulateNodalFrictionalWork).
  RealT background[6]{};
  /// One where the boundaries hold the background (DamageMaterial::backgroundHeld): the stress the
  /// sides transport is then the perturbation of it already.
  RealT heldBackground{};
};

/// The part of the traction of a face, in its frame (normal, first and second tangent), that the
/// background stress of its sides carries on top of the perturbation the face transports: all of it
/// where the boundaries do not hold the background, none where they do.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void
    transportedBackgroundTraction(const NodalImpedanceParameters<RealT>& parameters,
                                  RealT traction[3]) {
  const auto share = static_cast<RealT>(1.0) - parameters.heldBackground;
  traction[0] = share * parameters.background[0];
  traction[1] = share * parameters.background[3];
  traction[2] = share * parameters.background[5];
}

/// The symmetric tensor `tensor`, in the Voigt order of the quantities (xx, yy, zz, xy, yz, xz) and
/// with its tensor components, in the frame of a face of the normal `normal` and the tangents
/// `tangent1` and `tangent2`, in the same order: its components along the normal and the tangents,
/// as transformations::inverseSymmetricTensor2RotationMatrix turns the initial stress of a fault.
/// (Not with model::getBondMatrix, which turns a stiffness in the order of a stiffness.)
template <typename VectorT>
std::array<double, 6> inFaceFrame(const std::array<double, 6>& tensor,
                                  const VectorT& normal,
                                  const VectorT& tangent1,
                                  const VectorT& tangent2) {
  constexpr std::size_t Pairs[6][2] = {{0, 0}, {1, 1}, {2, 2}, {0, 1}, {1, 2}, {0, 2}};
  double full[3][3]{};
  for (std::size_t c = 0; c < 6; ++c) {
    full[Pairs[c][0]][Pairs[c][1]] = tensor[c];
    full[Pairs[c][1]][Pairs[c][0]] = tensor[c];
  }
  const std::array<const VectorT*, 3> axes{&normal, &tangent1, &tangent2};
  std::array<double, 6> result{};
  for (std::size_t c = 0; c < 6; ++c) {
    const auto& first = *axes[Pairs[c][0]];
    const auto& second = *axes[Pairs[c][1]];
    for (std::size_t i = 0; i < 3; ++i) {
      for (std::size_t j = 0; j < 3; ++j) {
        result[c] += first[i] * full[i][j] * second[j];
      }
    }
  }
  return result;
}

/// Fills what the impedance of a node needs from the damaged material of the two sides of a face
/// with the normal `normal` and the tangents `tangent1` and `tangent2`, in whose frame the strain
/// each side carries before the first timestep and its background stress are kept.
template <typename RealT, typename VectorT>
void setNodalImpedanceParameters(const DamageMaterial& plus,
                                 const DamageMaterial& minus,
                                 const VectorT& normal,
                                 const VectorT& tangent1,
                                 const VectorT& tangent2,
                                 NodalImpedanceParameters<RealT>& parameters) {
  parameters.rhoPlus = static_cast<RealT>(plus.rho);
  parameters.lambda0Plus = static_cast<RealT>(plus.lambda0);
  parameters.mu0Plus = static_cast<RealT>(plus.mu0);
  parameters.gammaRPlus = static_cast<RealT>(plus.gammaR);
  parameters.xi0Plus = static_cast<RealT>(plus.xi0);
  parameters.rhoMinus = static_cast<RealT>(minus.rho);
  parameters.lambda0Minus = static_cast<RealT>(minus.lambda0);
  parameters.mu0Minus = static_cast<RealT>(minus.mu0);
  parameters.gammaRMinus = static_cast<RealT>(minus.gammaR);
  parameters.xi0Minus = static_cast<RealT>(minus.xi0);
  for (std::size_t k = 0; k < 4; ++k) {
    parameters.granularPlus[k] = static_cast<RealT>(plus.aB[k]);
    parameters.granularMinus[k] = static_cast<RealT>(minus.aB[k]);
  }

  const auto strainOf = [&](const DamageMaterial& material) {
    return inFaceFrame(std::array<double, 6>{material.epsInitXX,
                                             material.epsInitYY,
                                             material.epsInitZZ,
                                             material.epsInitXY,
                                             material.epsInitYZ,
                                             material.epsInitXZ},
                       normal,
                       tangent1,
                       tangent2);
  };
  const auto plusFace = strainOf(plus);
  const auto minusFace = strainOf(minus);
  for (std::size_t c = 0; c < 6; ++c) {
    parameters.epsInitPlus[c] = static_cast<RealT>(plusFace[c]);
    parameters.epsInitMinus[c] = static_cast<RealT>(minusFace[c]);
  }

  // the background of either side in the frame of the face, from its strain there (the trace of a
  // strain is the same in every frame), and the mean of the two
  const auto background =
      [](const DamageMaterial& material, const std::array<double, 6>& strain, std::size_t c) {
        const double trace = strain[0] + strain[1] + strain[2];
        return (c < 3 ? material.lambda0 * trace : 0.0) + 2.0 * material.mu0 * strain[c];
      };
  for (std::size_t c = 0; c < 6; ++c) {
    parameters.background[c] =
        static_cast<RealT>(0.5 * (background(plus, plusFace, c) + background(minus, minusFace, c)));
  }
  parameters.heldBackground = static_cast<RealT>(plus.backgroundHeld);
}

/// Eigenvalues of a symmetric 3x3, from the trigonometric solution of its
/// characteristic cubic. No iteration, and no branch beyond the one that says
/// the matrix is already diagonal.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void eigenvaluesSymmetric(const RealT matrix[9], RealT values[3]) {
  const auto offDiagonal = matrix[1] * matrix[1] + matrix[2] * matrix[2] + matrix[5] * matrix[5];
  if (offDiagonal <= static_cast<RealT>(0.0)) {
    values[0] = matrix[0];
    values[1] = matrix[4];
    values[2] = matrix[8];
    return;
  }
  const auto mean = (matrix[0] + matrix[4] + matrix[8]) / static_cast<RealT>(3.0);
  const auto spread =
      (matrix[0] - mean) * (matrix[0] - mean) + (matrix[4] - mean) * (matrix[4] - mean) +
      (matrix[8] - mean) * (matrix[8] - mean) + static_cast<RealT>(2.0) * offDiagonal;
  const auto scale = std::sqrt(spread / static_cast<RealT>(6.0));
  RealT shifted[9];
  for (std::size_t k = 0; k < 9; ++k) {
    shifted[k] = matrix[k] / scale;
  }
  shifted[0] -= mean / scale;
  shifted[4] -= mean / scale;
  shifted[8] -= mean / scale;
  const auto determinant = shifted[0] * (shifted[4] * shifted[8] - shifted[5] * shifted[7]) -
                           shifted[1] * (shifted[3] * shifted[8] - shifted[5] * shifted[6]) +
                           shifted[2] * (shifted[3] * shifted[7] - shifted[4] * shifted[6]);
  const auto argument = std::clamp(
      determinant / static_cast<RealT>(2.0), static_cast<RealT>(-1.0), static_cast<RealT>(1.0));
  const auto angle = std::acos(argument) / static_cast<RealT>(3.0);
  constexpr auto TwoThirdsPi = static_cast<RealT>(2.0943951023931953);
  values[0] = mean + static_cast<RealT>(2.0) * scale * std::cos(angle);
  values[2] = mean + static_cast<RealT>(2.0) * scale * std::cos(angle + TwoThirdsPi);
  values[1] = static_cast<RealT>(3.0) * mean - values[0] - values[2];
}

/// The inverse square root of a symmetric positive definite 3x3.
///
/// Through Cayley-Hamilton on both halves: the square root is a combination of
/// the matrix, its square and the identity once the invariants of the root are
/// known, and inverting it is that statement again. No eigenvector is formed
/// and no inverse is taken, which is what makes it exact where two of the
/// three eigenvalues coincide -- at a fault, the two shear waves.
///
/// It works on the matrix divided by the mean of its eigenvalues and scales
/// the result back. The matrix is a density times a modulus, some 1e14 per
/// eigenvalue, and the invariants of its root reach the product of all three:
/// 2e42, past what single precision holds, where the admittance would not be
/// a number. Divided through, every intermediate is of order one in either
/// precision.
///
/// False, with `result` zero, where the matrix is not positive definite: it has
/// no real root there, and what the formulas would give is not a number.
template <typename RealT>
SEISSOL_HOSTDEVICE inline bool inverseSqrtSymmetric(const RealT input[9], RealT result[9]) {
  for (std::size_t k = 0; k < 9; ++k) {
    result[k] = static_cast<RealT>(0.0);
  }
  const auto mean = (input[0] + input[4] + input[8]) / static_cast<RealT>(3.0);
  // written so that a mean that is not a number fails as well
  if (!(mean > static_cast<RealT>(0.0))) {
    return false;
  }
  RealT matrix[9];
  for (std::size_t k = 0; k < 9; ++k) {
    matrix[k] = input[k] / mean;
  }
  const auto product = [](const RealT* a, const RealT* b, RealT* out) {
    for (std::size_t row = 0; row < 3; ++row) {
      for (std::size_t col = 0; col < 3; ++col) {
        auto sum = static_cast<RealT>(0.0);
        for (std::size_t k = 0; k < 3; ++k) {
          sum += a[3 * row + k] * b[3 * k + col];
        }
        out[3 * row + col] = sum;
      }
    }
  };
  RealT values[3];
  eigenvaluesSymmetric(matrix, values);
  if (!(values[0] > static_cast<RealT>(0.0) && values[1] > static_cast<RealT>(0.0) &&
        values[2] > static_cast<RealT>(0.0))) {
    return false;
  }
  const auto first = std::sqrt(values[0]) + std::sqrt(values[1]) + std::sqrt(values[2]);
  const auto third = std::sqrt(values[0] * values[1] * values[2]);
  const auto trace = matrix[0] + matrix[4] + matrix[8];
  const auto second = static_cast<RealT>(0.5) * (first * first - trace);

  RealT square[9];
  product(matrix, matrix, square);
  const auto scale = first * second - third;
  RealT root[9];
  for (std::size_t k = 0; k < 9; ++k) {
    root[k] = (-square[k] + (first * first - second) * matrix[k]) / scale;
  }
  root[0] += first * third / scale;
  root[4] += first * third / scale;
  root[8] += first * third / scale;

  RealT rootSquare[9];
  product(root, root, rootSquare);
  for (std::size_t k = 0; k < 9; ++k) {
    result[k] = (rootSquare[k] - first * root[k]) / third;
  }
  result[0] += second / third;
  result[4] += second / third;
  result[8] += second / third;

  // (mean M)^(-1/2) = mean^(-1/2) M^(-1/2)
  const auto undo = static_cast<RealT>(1.0) / std::sqrt(mean);
  for (std::size_t k = 0; k < 9; ++k) {
    result[k] *= undo;
  }
  return true;
}

/// The tangent of the stress at one node, in Voigt, as the 6 by 6 that a
/// strain in tensor components is contracted with.
///
/// With n the strain normalised in the Frobenius norm, xi = tr(n) and
/// g = gammaR alpha, the solid branch has
///
///   C_s = lambda0 d(x)d + (2 mu0 - 2 g xi0 - g xi) Isym
///           - g (d(x)n + n(x)d) + g xi n(x)n,
///
/// whose last two groups no pair of Lame parameters expresses. The granular
/// branch is the gradient of P(xi) I2, with P the cubic whose coefficients are
/// `granular`, and differentiating it once more gives the same four groups,
///
///   C_g = (2 P - xi P') Isym + P'' d(x)d + (P' - xi P'') (d(x)n + n(x)d)
///           - xi (P' - xi P'') n(x)n.
///
/// The stress is the convex blend of the two in the breakage, and so is the
/// tangent: one scalar per group, as in the operator the recursion transports
/// by.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void damageTangent(RealT lambda0,
                                             RealT mu0,
                                             RealT gammaR,
                                             RealT xi0,
                                             const RealT granular[4],
                                             RealT alpha,
                                             RealT breakage,
                                             const RealT strain[6],
                                             RealT tangent[36]) {
  constexpr RealT Weight[6] = {static_cast<RealT>(1.0),
                               static_cast<RealT>(1.0),
                               static_cast<RealT>(1.0),
                               static_cast<RealT>(2.0),
                               static_cast<RealT>(2.0),
                               static_cast<RealT>(2.0)};
  const auto i1 = strain[0] + strain[1] + strain[2];
  auto i2 = static_cast<RealT>(0.0);
  for (std::size_t k = 0; k < 6; ++k) {
    i2 += Weight[k] * strain[k] * strain[k];
  }
  const auto floor = std::numeric_limits<RealT>::epsilon() * std::numeric_limits<RealT>::epsilon();
  const auto deformed = i2 > floor;
  const auto root = std::sqrt(deformed ? i2 : floor);
  // A node at rest has no direction to give: there the solid branch is the
  // undamaged one whatever the damage says, and the granular one is its
  // isotropic pair.
  const auto xi = deformed ? i1 / root : static_cast<RealT>(0.0);
  const auto coupling = deformed ? gammaR * alpha : static_cast<RealT>(0.0);
  const auto intact = static_cast<RealT>(1.0) - breakage;

  // What the granular branch puts on the groups; across is P' - xi P'', which
  // both the mixed group and the directional one are made of.
  const auto across = granular[1] - static_cast<RealT>(3.0) * granular[3] * xi * xi;
  const auto granularShear =
      static_cast<RealT>(2.0) * granular[0] + granular[1] * xi - granular[3] * xi * xi * xi;
  const auto granularVolume =
      static_cast<RealT>(2.0) * granular[2] + static_cast<RealT>(6.0) * granular[3] * xi;

  // The blend, one scalar per group.
  const auto volumetric = intact * lambda0 + breakage * granularVolume;
  const auto shear = intact * (static_cast<RealT>(2.0) * mu0 -
                               static_cast<RealT>(2.0) * coupling * xi0 - coupling * xi) +
                     breakage * granularShear;
  const auto mixed = -intact * coupling + breakage * across;
  const auto directional = intact * coupling * xi - breakage * xi * across;

  constexpr RealT Delta[6] = {static_cast<RealT>(1.0),
                              static_cast<RealT>(1.0),
                              static_cast<RealT>(1.0),
                              static_cast<RealT>(0.0),
                              static_cast<RealT>(0.0),
                              static_cast<RealT>(0.0)};
  for (std::size_t a = 0; a < 6; ++a) {
    const auto na = deformed ? strain[a] / root : static_cast<RealT>(0.0);
    for (std::size_t b = 0; b < 6; ++b) {
      const auto nb = deformed ? strain[b] / root : static_cast<RealT>(0.0);
      auto value = volumetric * Delta[a] * Delta[b] + mixed * (Delta[a] * nb + na * Delta[b]) +
                   directional * na * nb;
      if (a == b) {
        value += shear * (a < 3 ? static_cast<RealT>(1.0) : static_cast<RealT>(0.5));
      }
      tangent[6 * a + b] = value;
    }
  }
}

/// The admittance a wave sees at one node of a face.
///
/// The acoustic tensor of the tangent in the face normal, which the face frame
/// puts on the first axis, is Gamma_ik = C_i1k1; the admittance is
/// (rho Gamma)^-1/2, which is where a scalar would carry 1 / (rho c).
///
/// False where the acoustic tensor is not positive definite: a tangent that far
/// past the critical damage carries no wave in the face normal, and there is no
/// admittance to take from it (see inverseSqrtSymmetric).
template <typename RealT>
SEISSOL_HOSTDEVICE inline bool
    admittanceFromTangent(RealT rho, const RealT tangent[36], RealT admittance[9]) {
  // Voigt index of the pair (i, normal): nn, nt1, nt2. Read as plain tensor
  // components -- a Voigt weight belongs to a contraction with a strain, and
  // this is not one.
  constexpr std::size_t Traction[3] = {0, 3, 5};
  RealT gamma[9];
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t k = 0; k < 3; ++k) {
      gamma[3 * i + k] = rho * tangent[6 * Traction[i] + Traction[k]];
    }
  }
  return inverseSqrtSymmetric(gamma, admittance);
}

/// The inverse of a 3x3, by cofactors.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void inverse3(const RealT matrix[9], RealT result[9]) {
  const auto determinant = matrix[0] * (matrix[4] * matrix[8] - matrix[5] * matrix[7]) -
                           matrix[1] * (matrix[3] * matrix[8] - matrix[5] * matrix[6]) +
                           matrix[2] * (matrix[3] * matrix[7] - matrix[4] * matrix[6]);
  result[0] = (matrix[4] * matrix[8] - matrix[5] * matrix[7]) / determinant;
  result[1] = (matrix[2] * matrix[7] - matrix[1] * matrix[8]) / determinant;
  result[2] = (matrix[1] * matrix[5] - matrix[2] * matrix[4]) / determinant;
  result[3] = (matrix[5] * matrix[6] - matrix[3] * matrix[8]) / determinant;
  result[4] = (matrix[0] * matrix[8] - matrix[2] * matrix[6]) / determinant;
  result[5] = (matrix[2] * matrix[3] - matrix[0] * matrix[5]) / determinant;
  result[6] = (matrix[3] * matrix[7] - matrix[4] * matrix[6]) / determinant;
  result[7] = (matrix[1] * matrix[6] - matrix[0] * matrix[7]) / determinant;
  result[8] = (matrix[0] * matrix[4] - matrix[1] * matrix[3]) / determinant;
}

/// The stress a face carries outside its Riemann problem, as the map from the
/// traction it solves for.
///
/// Across the waves of the face normal only the strains with a traction index
/// jump; the three tangential ones carry no flux through the face and stand
/// still. So with T the traction indices and L the lateral ones,
///
///   d sigma_L = C_LT w d eps_T   and   d sigma_T = C_TT w d eps_T,
///
/// and the map is (C_LT w) (C_TT w)^-1. For an undamaged solid it comes out
/// as lambda / (lambda + 2 mu) on the two normal rows and nothing else;
/// damage fills in the shear column, which no isotropic modulus reaches.
///
/// Its rows are the lateral components (yy, zz, yz in the frame of the face),
/// its columns the traction (nn, ns, nd); dense and column major,
/// lateralStress[col * 3 + row], as ImpedanceMatrices::lateralStress, which
/// the receivers of a fault read alike for every material.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void lateralFromTangent(const RealT tangent[36], RealT lateralStress[9]) {
  constexpr std::size_t Traction[3] = {0, 3, 5};
  constexpr std::size_t Lateral[3] = {1, 2, 4};
  constexpr RealT Weight[3] = {
      static_cast<RealT>(1.0), static_cast<RealT>(2.0), static_cast<RealT>(2.0)};
  // Both blocks are divided by the same modulus, which leaves lateral times
  // the inverse of traction where it is and keeps the determinant the inverse
  // is formed from of order one. In the moduli themselves it is some 4e32,
  // within a factor of 1e6 of what single precision holds.
  const auto modulus =
      (tangent[6 * Traction[0] + Traction[0]] + tangent[6 * Traction[1] + Traction[1]] +
       tangent[6 * Traction[2] + Traction[2]]) /
      static_cast<RealT>(3.0);
  RealT tractionBlock[9];
  RealT lateralBlock[9];
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t k = 0; k < 3; ++k) {
      tractionBlock[3 * i + k] = tangent[6 * Traction[i] + Traction[k]] * Weight[k] / modulus;
      lateralBlock[3 * i + k] = tangent[6 * Lateral[i] + Traction[k]] * Weight[k] / modulus;
    }
  }
  RealT inverse[9];
  inverse3(tractionBlock, inverse);
  for (std::size_t i = 0; i < 3; ++i) {
    for (std::size_t k = 0; k < 3; ++k) {
      auto sum = static_cast<RealT>(0.0);
      for (std::size_t j = 0; j < 3; ++j) {
        sum += lateralBlock[3 * i + j] * inverse[3 * j + k];
      }
      // row i, column k
      lateralStress[3 * k + i] = sum;
    }
  }
}

/// Everything one node of a face needs: the admittance of both sides, the eta
/// they make, and the map onto the stress outside the Riemann problem. All of
/// it out of the tangent, which is formed once per side and read three times.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void nodalAdmittance(const NodalImpedanceParameters<RealT>& params,
                                               RealT alphaPlus,
                                               RealT breakagePlus,
                                               const RealT strainPlus[6],
                                               RealT alphaMinus,
                                               RealT breakageMinus,
                                               const RealT strainMinus[6],
                                               RealT admittancePlus[9],
                                               RealT admittanceMinus[9],
                                               RealT eta[9],
                                               RealT lateralStress[9]) {
  RealT totalPlus[6];
  RealT totalMinus[6];
  for (std::size_t k = 0; k < 6; ++k) {
    totalPlus[k] = strainPlus[k] + params.epsInitPlus[k];
    totalMinus[k] = strainMinus[k] + params.epsInitMinus[k];
  }

  RealT tangentPlus[36];
  RealT tangentMinus[36];
  damageTangent(params.lambda0Plus,
                params.mu0Plus,
                params.gammaRPlus,
                params.xi0Plus,
                params.granularPlus,
                alphaPlus,
                breakagePlus,
                totalPlus,
                tangentPlus);
  damageTangent(params.lambda0Minus,
                params.mu0Minus,
                params.gammaRMinus,
                params.xi0Minus,
                params.granularMinus,
                alphaMinus,
                breakageMinus,
                totalMinus,
                tangentMinus);
  // A side whose tangent carries no wave in the face normal -- past the critical
  // damage, with too little breakage to take over -- has no admittance of its
  // own, and the roots of the formula would not be numbers there. It takes the
  // undamaged one instead, which is what the implementation of Niu et al. used
  // at every node; where the tangent does carry waves, nothing changes.
  if (!admittanceFromTangent(params.rhoPlus, tangentPlus, admittancePlus)) {
    damageTangent(params.lambda0Plus,
                  params.mu0Plus,
                  params.gammaRPlus,
                  params.xi0Plus,
                  params.granularPlus,
                  static_cast<RealT>(0.0),
                  static_cast<RealT>(0.0),
                  totalPlus,
                  tangentPlus);
    admittanceFromTangent(params.rhoPlus, tangentPlus, admittancePlus);
  }
  if (!admittanceFromTangent(params.rhoMinus, tangentMinus, admittanceMinus)) {
    damageTangent(params.lambda0Minus,
                  params.mu0Minus,
                  params.gammaRMinus,
                  params.xi0Minus,
                  params.granularMinus,
                  static_cast<RealT>(0.0),
                  static_cast<RealT>(0.0),
                  totalMinus,
                  tangentMinus);
    admittanceFromTangent(params.rhoMinus, tangentMinus, admittanceMinus);
  }
  // The plus side, because that is where the fault output evaluates them.
  lateralFromTangent(tangentPlus, lateralStress);

  RealT sum[9];
  for (std::size_t k = 0; k < 9; ++k) {
    sum[k] = admittancePlus[k] + admittanceMinus[k];
  }
  inverse3(sum, eta);
}

/// The traction both sides of a node interpolate, weighted the way their Riemann
/// problem weighs them: tau* = eta (Y+ tau+ + Y- tau-), which is b+ tau+ + b- tau-
/// with b+- = eta Y+-. The three matrices are dense and column major, as the
/// stresses keep them; the tractions are normal, then the two shear components.
template <typename RealT>
SEISSOL_HOSTDEVICE inline void interpolatedTraction(const RealT admittancePlus[9],
                                                    const RealT admittanceMinus[9],
                                                    const RealT eta[9],
                                                    const RealT tractionPlus[3],
                                                    const RealT tractionMinus[3],
                                                    RealT traction[3]) {
  RealT admitted[3];
  for (std::size_t row = 0; row < 3; ++row) {
    admitted[row] = static_cast<RealT>(0.0);
    for (std::size_t col = 0; col < 3; ++col) {
      admitted[row] += admittancePlus[3 * col + row] * tractionPlus[col] +
                       admittanceMinus[3 * col + row] * tractionMinus[col];
    }
  }
  for (std::size_t row = 0; row < 3; ++row) {
    traction[row] = static_cast<RealT>(0.0);
    for (std::size_t col = 0; col < 3; ++col) {
      traction[row] += eta[3 * col + row] * admitted[col];
    }
  }
}

/// The strain invariant ratio at a node, from the six Voigt components of the
/// strain there. An invariant, so the rotation into the face frame does not
/// enter and a face may form it from the rotated strain directly.
template <typename RealT>
SEISSOL_HOSTDEVICE inline RealT
    strainRatio(RealT exx, RealT eyy, RealT ezz, RealT exy, RealT eyz, RealT exz) {
  const auto i1 = exx + eyy + ezz;
  const auto i2 = exx * exx + eyy * eyy + ezz * ezz +
                  static_cast<RealT>(2.0) * (exy * exy + eyz * eyz + exz * exz);
  const auto floor = std::numeric_limits<RealT>::epsilon() * std::numeric_limits<RealT>::epsilon();
  return i2 > floor ? i1 / std::sqrt(i2) : static_cast<RealT>(0.0);
}

/**
 * Struct that contains all input stresses
 * normalStress in direction of the face normal, traction1, traction2 in the direction of the
 * respective tangential vectors
 */

} // namespace seissol::model::damage

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_FAULTIMPEDANCE_H_
