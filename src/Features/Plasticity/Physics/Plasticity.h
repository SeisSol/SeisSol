// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_PLASTICITY_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_PLASTICITY_H_

#include "Alignment.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/PlasticityQuantities.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>

namespace seissol::model {

/// What the plastic correction of a cell needs to know of it: the parameters of the plasticity at
/// its nodes (`PointCount` of them), for each of the fused simulations.
template <typename Cfg>
struct PlasticityData {
  static constexpr auto PointCount = tensor::vNodes<Cfg>::Shape[0];

  // initial loading (stress tensor)
  alignas(Alignment) Real<Cfg> initialLoading[tensor::initialLoading<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> cohesionTimesCosAngularFriction[tensor::meanStress<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> sinAngularFriction[tensor::meanStress<Cfg>::size()]{};

  // the one quantity here that comes from the material rather than from the plasticity
  // parameters, and so the one that varies within a cell once the material does: 1 / (2 mubar) at
  // every node
  alignas(Alignment) Real<Cfg> mufactor[tensor::meanStress<Cfg>::size()]{};

  // what the waves may add to the stress at the nodes, in the norm |s| = sqrt(0.5 s_ij s_ij),
  // without any of the nodes yielding, for every simulation (see updateYieldMargin)
  Real<Cfg> yieldMargin[Cfg::NumSimulations]{};

  /// The plasticity of a cell with the parameters `plasticity` of its fused simulations (at its
  /// nodes, or one for the cell unless `pointwise`) and the shear modulus `muBar` of its material
  /// at its nodes.
  PlasticityData(const std::array<const Plasticity*, Cfg::NumSimulations>& plasticity,
                 const std::array<double, PointCount>& muBar,
                 bool pointwise) {
    auto initialLoadingV = init::initialLoading<Cfg>::view::create(initialLoading);
    initialLoadingV.setZero();

    auto cohesionTimesCosAngularFrictionV =
        init::meanStress<Cfg>::view::create(cohesionTimesCosAngularFriction);
    cohesionTimesCosAngularFrictionV.setZero();

    auto sinAngularFrictionV = init::meanStress<Cfg>::view::create(sinAngularFriction);
    sinAngularFrictionV.setZero();

    using Multisim = multisim::MultisimHelperWrapper<Cfg>;
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      auto initialLoadingVS = Multisim::simtensor(initialLoadingV, s);
      auto cohesionTimesCosAngularFrictionVS =
          Multisim::simtensor(cohesionTimesCosAngularFrictionV, s);
      auto sinAngularFrictionVS = Multisim::simtensor(sinAngularFrictionV, s);

      for (std::size_t i = 0; i < PointCount; ++i) {
        const auto ii = pointwise ? i : 0;
        initialLoadingVS(i, 0) = plasticity[s][ii].sXX;
        initialLoadingVS(i, 1) = plasticity[s][ii].sYY;
        initialLoadingVS(i, 2) = plasticity[s][ii].sZZ;
        initialLoadingVS(i, 3) = plasticity[s][ii].sXY;
        initialLoadingVS(i, 4) = plasticity[s][ii].sYZ;
        initialLoadingVS(i, 5) = plasticity[s][ii].sXZ;

        const double angularFriction = std::atan(plasticity[s][ii].bulkFriction);

        cohesionTimesCosAngularFrictionVS(i) =
            plasticity[s][ii].plastCo * std::cos(angularFriction);
        sinAngularFrictionVS(i) = std::sin(angularFriction);
      }
    }

    auto mufactorV = init::meanStress<Cfg>::view::create(mufactor);
    mufactorV.setZero();
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      auto mufactorVS = Multisim::simtensor(mufactorV, s);
      for (std::size_t i = 0; i < PointCount; ++i) {
        mufactorVS(i) = 1.0 / (2.0 * muBar[i]);
      }
    }

    updateYieldMargin();
  }

  /// Sets the yield margin of the cell, from its initial loading and its strength.
  ///
  /// The stress s of the waves adds its mean m = s_ii / 3 and its deviator s - m to those of the
  /// initial loading at a node, m0 and one of the norm tau0. The norm of the deviator is then at
  /// most tau0 + |s - m|, and the yield stress c cos(phi) - (m0 + m) sin(phi) at least
  /// c cos(phi) - m0 sin(phi) - |m| sin(phi) (cf. plasticity::yieldOfNode). Since
  /// |s|^2 = |s - m|^2 + 1.5 m^2, |s - m| + |m| sin(phi) <= sqrt(1 + 2/3 sin(phi)^2) |s|, so that
  /// the node does not yield as long as
  ///
  ///   |s| <= (c cos(phi) - m0 sin(phi) - tau0) / sqrt(1 + 2/3 sin(phi)^2).
  ///
  /// The margin of the cell is the smallest one of its nodes, less what rounding may amount to.
  void updateYieldMargin() {
    constexpr double Rounding =
        4.0 * tensor::v<Cfg>::Shape[1] * std::numeric_limits<Real<Cfg>>::epsilon();
    auto initialLoadingV = init::initialLoading<Cfg>::view::create(initialLoading);
    auto cohesionV = init::meanStress<Cfg>::view::create(cohesionTimesCosAngularFriction);
    auto frictionV = init::meanStress<Cfg>::view::create(sinAngularFriction);
    using Multisim = multisim::MultisimHelperWrapper<Cfg>;
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      auto initialLoadingVS = Multisim::simtensor(initialLoadingV, s);
      auto cohesionVS = Multisim::simtensor(cohesionV, s);
      auto frictionVS = Multisim::simtensor(frictionV, s);
      double margin = std::numeric_limits<double>::infinity();
      for (std::size_t i = 0; i < PointCount; ++i) {
        double stress[plasticity::StressComponents];
        for (int j = 0; j < plasticity::StressComponents; ++j) {
          stress[j] = initialLoadingVS(i, j);
        }
        const double mean = (stress[0] + stress[1] + stress[2]) / 3;
        double tauSquared = 0;
        for (int j = 0; j < plasticity::StressComponents; ++j) {
          const double deviator = j < 3 ? stress[j] - mean : stress[j];
          tauSquared += (j < 3 ? 0.5 : 1.0) * deviator * deviator;
        }
        const double tau = std::sqrt(tauSquared);
        const double cohesion = cohesionVS(i);
        const double friction = frictionVS(i);
        const double rounding = Rounding * (std::abs(mean) + tau + std::abs(cohesion));
        margin = std::min(margin,
                          (cohesion - mean * friction - tau - rounding) /
                              std::sqrt(1 + 2.0 / 3.0 * friction * friction));
      }
      yieldMargin[s] = static_cast<Real<Cfg>>(margin * (1 - Rounding));
    }
  }

  static constexpr std::size_t NumQuantities = PlasticityQuantityCount;
  static constexpr std::size_t NumberPerMechanism = 0;
  static constexpr std::size_t Parameters = 9;
  static const inline std::string Text = "plasticity";
  static const inline std::array<std::string, NumQuantities> Quantities = PlasticityQuantities;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_PLASTICITY_H_
