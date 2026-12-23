// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_ENERGY_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_ENERGY_H_

#include "Config.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"

namespace seissol::model {

template <>
struct EnergyCompute<AcousticMaterial> {
  static constexpr auto Energies = detail::concat(MomentumEnergies, AcousticEnergies);
  static constexpr std::size_t EnergyCount = Energies.size();
  static_assert(detail::descriptorsWellFormed(Energies),
                "energy descriptors must be named, unique, and grouped consistently");

  // output positions, looked up by name so that reordering cannot misplace a value
  static constexpr auto MomentumXIdx = detail::indexOf(Energies, "momentumX");
  static constexpr auto MomentumYIdx = detail::indexOf(Energies, "momentumY");
  static constexpr auto MomentumZIdx = detail::indexOf(Energies, "momentumZ");
  static constexpr auto AcousticPotentialIdx =
      detail::indexOf(Energies, "acoustic_potential_energy");
  static constexpr auto AcousticKineticIdx = detail::indexOf(Energies, "acoustic_kinetic_energy");
  static_assert(MomentumXIdx < EnergyCount, "MomentumX missing from the descriptor list");
  static_assert(MomentumYIdx < EnergyCount, "MomentumY missing from the descriptor list");
  static_assert(MomentumZIdx < EnergyCount, "MomentumZ missing from the descriptor list");
  static_assert(AcousticPotentialIdx < EnergyCount,
                "AcousticPotential missing from the descriptor list");
  static_assert(AcousticKineticIdx < EnergyCount,
                "AcousticKinetic missing from the descriptor list");
  static_assert(MomentumYIdx == MomentumXIdx + 1 && MomentumZIdx == MomentumXIdx + 2,
                "the momentum components must be contiguous for the loop below");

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
  static Moments<Cfg> pointMoments(const Real<Cfg>* /*dofsAtPoints*/,
                                   const AnelasticAtPoints<Cfg>& /*anelastic*/,
                                   std::size_t /*point*/) {
    return {};
  }

  template <typename Cfg>
  static AcousticMaterial::EnergyData<Cfg> initEnergyData(const AcousticMaterial& /*material*/) {
    return {};
  }

  template <typename Cfg, typename LinearViewT, typename QuadraticViewT>
  static std::array<double, EnergyCount>
      computeEnergies(const AcousticMaterial& material,
                      const AcousticMaterial::EnergyData<Cfg>& /*data*/,
                      const LinearViewT& linSub,
                      const QuadraticViewT& quadSub,
                      const Moments<Cfg>& /*moments*/,
                      std::size_t /*sim*/) {
    std::array<double, EnergyCount> output{};

    constexpr auto UIdx = AcousticMaterial::VelocityOffset;
    const auto rho = material.getDensity();

    const auto uu = quadSub(UIdx + 0, UIdx + 0);
    const auto vv = quadSub(UIdx + 1, UIdx + 1);
    const auto ww = quadSub(UIdx + 2, UIdx + 2);
    const double curKineticEnergy = 0.5 * rho * (uu + vv + ww);

    for (std::size_t i = 0; i < 3; ++i) {
      output[MomentumXIdx + i] = rho * linSub(0, UIdx + i);
    }

    // Acoustic
    constexpr std::size_t PIdx = 0;
    // with mu = 0, the bulk modulus K = lambda + 2 mu / 3 is just lambda
    const auto bulkModulus = material.getLambdaBar();
    const auto pp = quadSub(PIdx, PIdx);
    const double curAcousticPotentialEnergy = pp / (2 * bulkModulus);

    output[AcousticPotentialIdx] = curAcousticPotentialEnergy;
    output[AcousticKineticIdx] = curKineticEnergy;

    return output;
  }
};

} // namespace seissol::model
#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ACOUSTIC_ENERGY_H_
