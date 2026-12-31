// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_HYSTERESIS_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_HYSTERESIS_H_

#include "Alignment.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Features/Plasticity/Physics/Backbone.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace seissol::model {

/// The elements of a cell with hysteresis (see plasticity::Backbone), besides the stresses that
/// they bear (see ElementStresses).
template <typename Cfg>
struct HysteresisData {
  /// the reference stress G gamma_r at the nodes of the plasticity, for each of the fused
  /// simulations; infinite where there is no hysteresis
  alignas(Alignment)
      Real<Cfg> referenceStress[zeroGuard(kernels::size<tensor::referenceStress<Cfg>>())]{};
  /// the shares of the elements in the shear modulus
  alignas(Alignment) Real<Cfg> share[zeroGuard(kernels::size<tensor::elementShare<Cfg>>())]{};
  /// their strengths in units of the reference stress
  alignas(Alignment) Real<Cfg> strength[zeroGuard(kernels::size<tensor::elementStrength<Cfg>>())]{};
};

/// The deviators of the stress that the elements of a cell with hysteresis bear at its nodes, for
/// each of the fused simulations.
template <typename Cfg>
using ElementStresses = Real<Cfg>[zeroGuard(kernels::size<tensor::elementStress<Cfg>>())];

/// The number of elements that bear the stress in a cell with hysteresis (the build parameter
/// PLASTICITY_SURFACES), of a material with the stresses of a solid.
template <typename Cfg>
constexpr std::size_t hysteresisElements() {
  return tensor::elementShare<Cfg>::Shape[0];
}

/**
 * Sets up the elements of a cell with hysteresis: those of `backbone`, which has as many, with the
 * reference stresses `referenceStress` at the nodes (those of the first of the fused simulations,
 * then those of the next), in `hysteresis`.
 *
 * They bear the initial loading of the cell, in `stresses`, as after a load that only grew up to
 * it; what they cannot bear together, the first correction releases. The yield margin of the cell
 * in `plasticity` shrinks to what the waves may add without any of the elements yielding (see
 * PlasticityData::updateYieldMargin): an element that bears the stress s0 and has the share w and
 * the strength Y does not yield as long as |s0| + w |s| <= Y.
 */
template <typename Cfg>
void initHysteresis(const plasticity::Backbone& backbone,
                    const double* referenceStress,
                    HysteresisData<Cfg>& hysteresis,
                    ElementStresses<Cfg>& stresses,
                    PlasticityData<Cfg>& plasticity) {
  constexpr auto PointCount = PlasticityData<Cfg>::PointCount;
  constexpr auto Elements = hysteresisElements<Cfg>();
  constexpr double Rounding =
      4.0 * tensor::v<Cfg>::Shape[1] * std::numeric_limits<Real<Cfg>>::epsilon();

  auto referenceV = init::referenceStress<Cfg>::view::create(hysteresis.referenceStress);
  auto stressesV = init::elementStress<Cfg>::view::create(stresses);
  auto initialLoadingV = init::initialLoading<Cfg>::view::create(plasticity.initialLoading);
  referenceV.setZero();
  stressesV.setZero();
  for (std::size_t element = 0; element < Elements; ++element) {
    hysteresis.share[element] = static_cast<Real<Cfg>>(backbone.shares[element]);
    hysteresis.strength[element] = static_cast<Real<Cfg>>(backbone.strengths[element]);
  }

  using Multisim = multisim::MultisimHelperWrapper<Cfg>;
  for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
    auto referenceVS = Multisim::simtensor(referenceV, s);
    auto stressesVS = Multisim::simtensor(stressesV, s);
    auto initialLoadingVS = Multisim::simtensor(initialLoadingV, s);
    double margin = plasticity.yieldMargin[s];
    for (std::size_t i = 0; i < PointCount; ++i) {
      const double reference = referenceStress[i + s * PointCount];
      const bool hasHysteresis = reference < std::numeric_limits<double>::infinity();
      referenceVS(i) = static_cast<Real<Cfg>>(reference);

      double stress[plasticity::StressComponents];
      for (int j = 0; j < plasticity::StressComponents; ++j) {
        stress[j] = initialLoadingVS(i, j);
      }
      const auto split = plasticity::SplitStress<double>::of(stress);
      const double tau = split.tau();
      const auto borne = backbone.stressesUnder(hasHysteresis ? tau / reference : 0);
      for (std::size_t element = 0; element < Elements; ++element) {
        const double share = backbone.shares[element];
        // the element bears its share of the stress, or its strength
        const double tauOfElement = hasHysteresis ? borne[element] * reference : share * tau;
        for (int j = 0; j < plasticity::StressComponents; ++j) {
          stressesVS(i, j, element) =
              static_cast<Real<Cfg>>(tau > 0 ? split.deviator[j] * (tauOfElement / tau) : 0);
        }
        if (hasHysteresis) {
          const double strength = backbone.strengths[element] * reference;
          const double rounding = Rounding * (std::abs(split.mean) + tau + strength / share);
          margin = std::min(margin, (strength - tauOfElement) / share - rounding);
        }
      }
    }
    plasticity.yieldMargin[s] = static_cast<Real<Cfg>>(
        std::min<double>(plasticity.yieldMargin[s], margin * (1 - Rounding)));
  }
}

} // namespace seissol::model

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_HYSTERESIS_H_
