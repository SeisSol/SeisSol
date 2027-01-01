// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_ENERGY_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_ENERGY_H_

#include "Config.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/anisotropic/Datastructures.h"
#include "WavePropagation/Physics/anisotropic/IntegrationData.h"

#include <array>
#include <atomic>
#include <cstddef>
#include <utils/logger.h>

namespace seissol::model {

template <>
struct EnergyCompute<AnisotropicMaterial> {
  static constexpr auto Energies = detail::concat(MomentumEnergies, ElasticEnergies);
  static constexpr std::size_t EnergyCount = Energies.size();
  static_assert(detail::descriptorsWellFormed(Energies),
                "energy descriptors must be named, unique, and grouped consistently");

  // output positions, looked up by name so that reordering cannot misplace a value
  static constexpr auto MomentumXIdx = detail::indexOf(Energies, "momentumX");
  static constexpr auto MomentumYIdx = detail::indexOf(Energies, "momentumY");
  static constexpr auto MomentumZIdx = detail::indexOf(Energies, "momentumZ");
  static constexpr auto ElasticStrainIdx = detail::indexOf(Energies, "elastic_strain_energy");
  static constexpr auto ElasticKineticIdx = detail::indexOf(Energies, "elastic_kinetic_energy");
  static_assert(MomentumXIdx < EnergyCount, "MomentumX missing from the descriptor list");
  static_assert(MomentumYIdx < EnergyCount, "MomentumY missing from the descriptor list");
  static_assert(MomentumZIdx < EnergyCount, "MomentumZ missing from the descriptor list");
  static_assert(ElasticStrainIdx < EnergyCount, "ElasticStrain missing from the descriptor list");
  static_assert(ElasticKineticIdx < EnergyCount, "ElasticKinetic missing from the descriptor list");

  /// No anelastic variables. See the viscoelastic specialization for the
  /// non-trivial case; the arguments are accepted uniformly so that
  /// EnergyOutput does not need to branch on the material.
  template <typename Cfg>
  struct Moments {};

  template <typename Cfg>
  static Moments<Cfg> computeMoments(const Real<Cfg>* /*dofs*/, const Real<Cfg>* /*dofsAne*/) {
    return {};
  }

  /// The same, point by point, for a material that varies inside the cell (see the viscoelastic
  /// one, whose anelastic variables are evaluated there).
  template <typename Cfg>
  struct AnelasticAtPoints {};
  template <typename Cfg>
  static AnelasticAtPoints<Cfg> evaluateAnelastic(const Real<Cfg>* /*dofsAne*/) {
    return {};
  }
  template <typename Cfg>
  static Moments<Cfg> pointMoments(const double* /*dofsAtPoints*/,
                                   const AnelasticAtPoints<Cfg>& /*anelastic*/,
                                   std::size_t /*point*/) {
    return {};
  }

  template <typename Cfg>
  static AnisotropicMaterial::EnergyData<Cfg> initEnergyData(const AnisotropicMaterial& material) {
    // A degenerate stiffness (e.g. that of a fluid, where the shear block vanishes) would surface
    // much later as "Detected Inf/NaN in energies", which is a confusing place to find out.
    const auto compliance = material.getCompliance();
    if (!compliance.has_value()) {
      static std::atomic<bool> warned{false};
      if (!warned.exchange(true)) {
        logWarning() << "The stiffness of an anisotropic material is singular or not positive "
                        "definite. The elastic energy of such cells is not well defined and will "
                        "be reported as zero. Further occurrences are not reported.";
      }
      return AnisotropicEnergyData<Cfg>{};
    }

    AnisotropicEnergyData<Cfg> data{};
    for (std::size_t i = 0; i < 6; ++i) {
      for (std::size_t j = 0; j < 6; ++j) {
        data.matS[i + 6 * j] = (*compliance)[i][j];
      }
    }
    return data;
  }

  template <typename Cfg, typename LinearViewT, typename QuadraticViewT>
  static std::array<double, EnergyCount>
      computeEnergies(const AnisotropicMaterial& material,
                      const AnisotropicMaterial::EnergyData<Cfg>& data,
                      const LinearViewT& linSub,
                      const QuadraticViewT& quadSub,
                      const Moments<Cfg>& /*moments*/,
                      std::size_t /*sim*/) {
    std::array<double, EnergyCount> output{};

    constexpr auto UIdx = AnisotropicMaterial::VelocityOffset;
    const auto rho = material.getDensity();

    const auto u = linSub(0, UIdx + 0);
    const auto v = linSub(0, UIdx + 1);
    const auto w = linSub(0, UIdx + 2);
    const auto uu = quadSub(UIdx + 0, UIdx + 0);
    const auto vv = quadSub(UIdx + 1, UIdx + 1);
    const auto ww = quadSub(UIdx + 2, UIdx + 2);
    const double curKineticEnergy = 0.5 * rho * (uu + vv + ww);
    const double curMomentumX = rho * u;
    const double curMomentumY = rho * v;
    const double curMomentumZ = rho * w;

    output[MomentumXIdx] = curMomentumX;
    output[MomentumYIdx] = curMomentumY;
    output[MomentumZIdx] = curMomentumZ;

    double curStrainEnergy = 0;
    for (int i = 0; i < 6; ++i) {
      for (int j = 0; j < 6; ++j) {
        curStrainEnergy += data.matS[i + 6 * j] * quadSub(i, j);
      }
    }

    output[ElasticStrainIdx] = 0.5 * curStrainEnergy;
    output[ElasticKineticIdx] = curKineticEnergy;

    return output;
  }
};

} // namespace seissol::model
#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ANISOTROPIC_ENERGY_H_
