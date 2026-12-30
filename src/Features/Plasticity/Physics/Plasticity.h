// SPDX-FileCopyrightText: 2024 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_PLASTICITY_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_PHYSICS_PLASTICITY_H_

#include "Alignment.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/PlasticityQuantities.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/CommonDatastructures.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"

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

  /// Whether the strain of a stress takes the matrix of an anisotropic material.
  static constexpr bool AnisotropicCompliance = MaterialOf<Cfg>::Type == MaterialType::Anisotropic;
  /// The mechanisms of an attenuating solid, whose memory variables change with the plastic strain.
  static constexpr std::size_t Mechanisms = kernels::size<tensor::plMemoryRate<Cfg>>();

  // initial loading (stress tensor)
  alignas(Alignment) Real<Cfg> initialLoading[tensor::initialLoading<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> cohesionTimesCosAngularFriction[tensor::meanStress<Cfg>::size()]{};
  alignas(Alignment) Real<Cfg> sinAngularFriction[tensor::meanStress<Cfg>::size()]{};
  // the largest mean stress that the nodes bear, infinity where there is no limit
  alignas(Alignment) Real<Cfg> tensionCutoff[tensor::meanStress<Cfg>::size()]{};

  // What gives the strain of a stress that the relaxation releases (see strainAt and
  // kernels.plasticity.compliance in codegen). It comes from the material rather than from the
  // plasticity parameters, and so there is one for the cell, or where the material varies inside
  // it, one at every node. An isotropic solid has two numbers for it, an anisotropic one a matrix.
  alignas(Alignment) Real<Cfg> compliance[tensor::plCompliance<Cfg>::size()]{};
  alignas(Alignment)
      Real<Cfg> bulkCompliance[zeroGuard(kernels::size<tensor::plBulkCompliance<Cfg>>())]{};

  // How much the memory variables of each mechanism take of the plastic strain: their relaxation
  // frequencies omega, by which the memory variables z obey z' = omega (strain' - plastic strain' -
  // z), or none, where the attenuation acts on the total strain.
  Real<Cfg> memoryRate[zeroGuard(Mechanisms)]{};

  // what the waves may add to the stress at the nodes, in the norm |s| = sqrt(0.5 s_ij s_ij),
  // without any of the nodes yielding, for every simulation (see updateYieldMargin)
  Real<Cfg> yieldMargin[Cfg::NumSimulations]{};

  /// The plasticity of a cell with the parameters `plasticity` of its fused simulations (at its
  /// nodes, or one for the cell unless `pointwise`) and the material `materials` at its nodes,
  /// whose attenuation, if it has one, acts on the strain `attenuationStrain`.
  PlasticityData(const std::array<const Plasticity*, Cfg::NumSimulations>& plasticity,
                 const std::array<const MaterialOf<Cfg>*, PointCount>& materials,
                 bool pointwise,
                 initializer::parameters::AttenuationStrain attenuationStrain) {
    auto initialLoadingV = init::initialLoading<Cfg>::view::create(initialLoading);
    initialLoadingV.setZero();

    auto cohesionTimesCosAngularFrictionV =
        init::meanStress<Cfg>::view::create(cohesionTimesCosAngularFriction);
    cohesionTimesCosAngularFrictionV.setZero();

    auto sinAngularFrictionV = init::meanStress<Cfg>::view::create(sinAngularFriction);
    sinAngularFrictionV.setZero();

    auto tensionCutoffV = init::meanStress<Cfg>::view::create(tensionCutoff);
    tensionCutoffV.setZero();

    using Multisim = multisim::MultisimHelperWrapper<Cfg>;
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      auto initialLoadingVS = Multisim::simtensor(initialLoadingV, s);
      auto cohesionTimesCosAngularFrictionVS =
          Multisim::simtensor(cohesionTimesCosAngularFrictionV, s);
      auto sinAngularFrictionVS = Multisim::simtensor(sinAngularFrictionV, s);
      auto tensionCutoffVS = Multisim::simtensor(tensionCutoffV, s);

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
        tensionCutoffVS(i) = plasticity[s][ii].tensionCutoff;
      }
    }

    setCompliance(materials);
    if constexpr (Mechanisms > 0) {
      if (attenuationStrain == initializer::parameters::AttenuationStrain::Elastic) {
        for (std::size_t i = 0; i < Mechanisms; ++i) {
          memoryRate[i] = materials[0]->omega[i];
        }
      }
    }
    updateYieldMargin();
  }

  /// Sets what gives the strain of a released stress, for the material `materials` at the nodes.
  void setCompliance(const std::array<const MaterialOf<Cfg>*, PointCount>& materials) {
    const auto isotropic = [&](std::size_t node) {
      return plasticity::IsotropicStrain<double>::of(materials[node]->getMuBar(),
                                                     materials[node]->getLambdaBar());
    };
    if constexpr (AnisotropicCompliance) {
      auto view = init::plCompliance<Cfg>::view::create(compliance);
      view.setZero();
      // the matrix of the material at `node`, applied as `entry(stress, strain)`; the plastic
      // strain holds a shear strain as the entry of the tensor
      const auto fill = [&](std::size_t node, const auto& entry) {
        const auto matrix = materials[node]->getCompliance();
        for (std::size_t i = 0; i < plasticity::StressComponents; ++i) {
          for (std::size_t j = 0; j < plasticity::StressComponents; ++j) {
            if (matrix.has_value()) {
              entry(j, i) = (i < 3 ? 1.0 : 0.5) * (*matrix)[i][j];
            } else {
              // no solid in every direction: as an isotropic one with the mean moduli
              double unit[plasticity::StressComponents]{};
              unit[j] = 1;
              entry(j, i) = isotropic(node)(unit, j < 3 ? 1.0 / 3.0 : 0.0, static_cast<int>(i));
            }
          }
        }
      };
      if constexpr (NodalMaterial<Cfg>) {
        for (std::size_t node = 0; node < PointCount; ++node) {
          fill(node, [&](std::size_t stress, std::size_t strain) -> auto& {
            return view(node, stress, strain);
          });
        }
      } else {
        fill(0,
             [&](std::size_t stress, std::size_t strain) -> auto& { return view(stress, strain); });
      }
    } else if constexpr (NodalMaterial<Cfg>) {
      auto view = init::plCompliance<Cfg>::view::create(compliance);
      auto bulkView = init::plBulkCompliance<Cfg>::view::create(bulkCompliance);
      view.setZero();
      bulkView.setZero();
      using Multisim = multisim::MultisimHelperWrapper<Cfg>;
      for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
        auto ofSimulation = Multisim::simtensor(view, s);
        auto bulkOfSimulation = Multisim::simtensor(bulkView, s);
        for (std::size_t i = 0; i < PointCount; ++i) {
          const auto strain = isotropic(i);
          ofSimulation(i) = strain.factor;
          bulkOfSimulation(i) = strain.factorOfMean;
        }
      }
    } else {
      const auto strain = isotropic(0);
      compliance[0] = strain.factor;
      bulkCompliance[0] = strain.factorOfMean;
    }
  }

  /// What gives the strain of a stress released at the point `point` (the nodes of all fused
  /// simulations, the simulations running fastest), for plasticity::relaxNode.
  [[nodiscard]] SEISSOL_HOSTDEVICE auto strainAt(std::size_t point) const {
    if constexpr (AnisotropicCompliance) {
      if constexpr (NodalMaterial<Cfg>) {
        constexpr std::size_t Distance =
            init::plCompliance<Cfg>::Stop[0] - init::plCompliance<Cfg>::Start[0];
        return plasticity::AnisotropicStrain<Real<Cfg>>{&compliance[point / Cfg::NumSimulations],
                                                        Distance};
      } else {
        return plasticity::AnisotropicStrain<Real<Cfg>>{compliance, 1};
      }
    } else {
      const std::size_t node = NodalMaterial<Cfg> ? point : 0;
      return plasticity::IsotropicStrain<Real<Cfg>>{compliance[node], bulkCompliance[node]};
    }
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
  /// The mean stress m0 + m moreover stays below the tension cutoff T as long as
  /// |m| <= sqrt(2/3) |s| <= T - m0. The margin of the cell is the smallest one of its nodes, less
  /// what rounding may amount to.
  void updateYieldMargin() {
    constexpr double Rounding =
        4.0 * tensor::v<Cfg>::Shape[1] * std::numeric_limits<Real<Cfg>>::epsilon();
    auto initialLoadingV = init::initialLoading<Cfg>::view::create(initialLoading);
    auto cohesionV = init::meanStress<Cfg>::view::create(cohesionTimesCosAngularFriction);
    auto frictionV = init::meanStress<Cfg>::view::create(sinAngularFriction);
    auto tensionV = init::meanStress<Cfg>::view::create(tensionCutoff);
    using Multisim = multisim::MultisimHelperWrapper<Cfg>;
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      auto initialLoadingVS = Multisim::simtensor(initialLoadingV, s);
      auto cohesionVS = Multisim::simtensor(cohesionV, s);
      auto frictionVS = Multisim::simtensor(frictionV, s);
      auto tensionVS = Multisim::simtensor(tensionV, s);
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
        const double tension = tensionVS(i);
        if (tension < std::numeric_limits<double>::infinity()) {
          const double roundingOfMean = Rounding * (std::abs(mean) + tau + tension);
          margin = std::min(margin, (tension - mean - roundingOfMean) / std::sqrt(2.0 / 3.0));
        }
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
