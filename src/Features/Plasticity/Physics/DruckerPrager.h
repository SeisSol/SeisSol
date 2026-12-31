// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_DRUCKERPRAGER_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_DRUCKERPRAGER_H_

#include "Core/Common/Marker.h"

#include <algorithm>
#include <cmath>
#include <cstddef>

/**
 * The plastic correction at a node: the Drucker-Prager yield criterion with a cutoff of the mean
 * stress in tension, and the relaxation of the stress beyond it towards the yield surface (Wollherr
 * et al., 2018).
 *
 * The code generator writes the same for all nodes of a cell at once (kernels.plasticity.
 * wholeCorrection in codegen), which is what the host runs, and the device with TensorForge. These
 * functions are for the device with the other generators, one node per thread, and the unit tests
 * hold the generated kernel against them.
 */
namespace seissol::model::plasticity {

/// the stress components that the correction acts on: xx, yy, zz, xy, yz, xz
constexpr int StressComponents = 6;

/// A stress as its mean m = stress_ii / 3 and its deviator s_ij = stress_ij - m delta_ij.
template <typename RealT>
struct SplitStress {
  RealT mean{};
  RealT deviator[StressComponents]{};

  SEISSOL_HOSTDEVICE static SplitStress of(const RealT (&stress)[StressComponents]) {
    SplitStress split{};
    split.mean = (stress[0] + stress[1] + stress[2]) / static_cast<RealT>(3);
    for (int i = 0; i < StressComponents; ++i) {
      split.deviator[i] = i < 3 ? stress[i] - split.mean : stress[i];
    }
    return split;
  }

  /// the norm tau = sqrt(0.5 s_ij s_ji) of the deviator, where a shear component stands for the two
  /// entries ij and ji of the tensor: the shear stress of a simple shear
  [[nodiscard]] SEISSOL_HOSTDEVICE RealT tau() const {
    const auto* s = deviator;
    const RealT square = static_cast<RealT>(0.5) * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    return std::sqrt(square + (s[3] * s[3] + s[4] * s[4] + s[5] * s[5]));
  }
};

/// what the yield criterion finds at a node
template <typename RealT>
struct NodeYield {
  /// the deviatoric stress s_ij = sigma_ij + sigma0_ij - m delta_ij
  RealT deviator[StressComponents]{};
  /// whether the stress lies beyond the yield surface, tau > tau_c or m > T
  bool yields{false};
  /// (tau_c / tau - 1) (1 - exp(-dt / Tv)) where tau > tau_c, else 0
  RealT factor{};
  /// what the relaxation takes off the mean stress: (m - T) (1 - exp(-dt / Tv)) where m > T, else 0
  RealT releasedMean{};
};

/**
 * The yield criterion at a node whose total stress (sigma_ij + sigma0_ij) is `stress`:
 *   tau_c = max(0, c cos(phi) - min(m, T) sin(phi))
 * with its mean m and the norm tau of its deviator (see SplitStress), and T is the `tensionCutoff`:
 * the shear stress goes back to the strength under the mean stress that the relaxation leaves.
 * `oneMinusIntegratingFactor` is 1 - exp(-dt / Tv), see Plasticity::computeRelaxTime.
 */
template <typename RealT>
SEISSOL_HOSTDEVICE inline NodeYield<RealT> yieldOfNode(const RealT (&stress)[StressComponents],
                                                       RealT cohesionTimesCosAngularFriction,
                                                       RealT sinAngularFriction,
                                                       RealT tensionCutoff,
                                                       RealT oneMinusIntegratingFactor) {
  NodeYield<RealT> node{};

  const auto split = SplitStress<RealT>::of(stress);
  const RealT meanStress = split.mean;
  const RealT tau = split.tau();
  for (int i = 0; i < StressComponents; ++i) {
    node.deviator[i] = split.deviator[i];
  }

  const RealT heldMean = std::min(meanStress, tensionCutoff);
  const RealT taulim = std::max(static_cast<RealT>(0.0),
                                cohesionTimesCosAngularFriction - heldMean * sinAngularFriction);

  const bool sheared = tau > taulim;
  node.yields = sheared || meanStress > heldMean;
  node.factor = sheared ? ((taulim / tau) - static_cast<RealT>(1.0)) * oneMinusIntegratingFactor
                        : static_cast<RealT>(0.0);
  node.releasedMean = (meanStress - heldMean) * oneMinusIntegratingFactor;
  return node;
}

/// The strain of a stress in an isotropic solid: the stress times 1 / (2 mu), less
/// 3 lambda / (2 mu (3 lambda + 2 mu)) times its mean stress in the normal components.
template <typename RealT>
struct IsotropicStrain {
  /// 1 / (2 mu)
  RealT factor{};
  /// 3 lambda / (2 mu (3 lambda + 2 mu))
  RealT factorOfMean{};

  /// the compliance of a solid with the Lame parameters `mu` and `lambda`; a fluid (mu = 0), whose
  /// stress is its mean alone, gets that of the mean, 1 / (3 lambda), for all
  static IsotropicStrain of(double mu, double lambda) {
    const double ofMean = 1 / (3 * lambda + 2 * mu);
    const double ofDeviator = mu > 0 ? 1 / (2 * mu) : ofMean;
    return {static_cast<RealT>(ofDeviator), static_cast<RealT>(ofDeviator - ofMean)};
  }

  template <typename StressT>
  SEISSOL_HOSTDEVICE StressT operator()(const StressT (&stress)[StressComponents],
                                        StressT meanStress,
                                        int component) const {
    const StressT strain = factor * stress[component];
    return component < 3 ? strain - factorOfMean * meanStress : strain;
  }
};

/// The strain of a stress in an anisotropic solid: the compliance S applied to the stress.
template <typename RealT>
struct AnisotropicStrain {
  /// S[stress, strain], the stresses running fastest
  const RealT* compliance{nullptr};
  /// how far the entries of S lie apart
  std::size_t distance{1};

  template <typename StressT>
  SEISSOL_HOSTDEVICE StressT operator()(const StressT (&stress)[StressComponents],
                                        StressT /*meanStress*/,
                                        int component) const {
    StressT strain = 0;
    for (int i = 0; i < StressComponents; ++i) {
      strain += compliance[distance * (i + StressComponents * component)] * stress[i];
    }
    return strain;
  }
};

/**
 * The relaxation of a node with the yield `node`. The relaxation changes the stress at a fixed
 * total strain by sigmaNew_ij - sigma_ij = yield s_ij - r delta_ij (`stressUpdate`) with the
 * `releasedMean` r, where, by equation (13) of Wollherr et al., sigmaNew_ij = f^* s_ij + m delta_ij
 * - sigma0_ij with f^* = 1 + yield as long as the mean stress m stays below the tension cutoff. So
 * it turns the stress it releases into plastic strain (`pstrainUpdate`), in an isotropic solid by
 * equation (10), to which the mean stress adds its share by the bulk modulus K:
 *   dstrain_ij = -yield s_ij / (2 mu) + r / (3 K) delta_ij,
 * whatever the time step is relative to Tv, and for Tv = 0 as well. In an anisotropic one, it is
 * the strain that the whole compliance gives of the same stress. `strainOf` is an IsotropicStrain
 * or an AnisotropicStrain accordingly.
 * Returns the growth of the accumulated plastic strain eta = int sqrt(0.5 dstrain_ij/dt
 * dstrain_ij/dt) dt: what the stress has beyond the yield surface shrinks without turning, so that
 * the plastic strain keeps one direction over the step, and eta grows by sqrt(0.5 dstrain_ij
 * dstrain_ij) exactly. A node that does not yield (factor and releasedMean 0) changes nothing.
 */
template <typename RealT, typename StrainT>
SEISSOL_HOSTDEVICE inline RealT relaxNode(const NodeYield<RealT>& node,
                                          const StrainT& strainOf,
                                          RealT (&stressUpdate)[StressComponents],
                                          RealT (&pstrainUpdate)[StressComponents]) {
  for (int i = 0; i < StressComponents; ++i) {
    stressUpdate[i] = node.deviator[i] * node.factor - (i < 3 ? node.releasedMean : 0);
  }
  RealT pstrainSq = 0;
  for (int i = 0; i < StressComponents; ++i) {
    pstrainUpdate[i] = -strainOf(stressUpdate, -node.releasedMean, i);
    pstrainSq += (i < 3 ? static_cast<RealT>(0.5) : static_cast<RealT>(1.0)) * pstrainUpdate[i] *
                 pstrainUpdate[i];
  }
  return std::sqrt(pstrainSq);
}

} // namespace seissol::model::plasticity

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_DRUCKERPRAGER_H_
