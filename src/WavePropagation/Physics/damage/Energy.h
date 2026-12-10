// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_ENERGY_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_ENERGY_H_

#include "Core/Common/Real.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/EnergyBase.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Physics/damage/Datastructures.h"

#include <array>
#include <cstddef>

namespace seissol::model {

/**
 * What a damaged cell reports, taken of what it transports (on the port, for now, of its state:
 * see computeEnergies).
 *
 * The moments this is meant to receive are of the transported tensor, whose strain
 * columns are the perturbation the state carries and whose stress is formed
 * from the total strain -- perturbation and the strain the material starts
 * from. Every energy here is of the total strain, so the initial strain enters
 * each moment where the strain does: as a constant, integrated over the
 * reference element, whose volume is a sixth.
 *
 * The free energy is half the stress contracted with the total strain, exact
 * because the energy is homogeneous of degree two in the strain; the stress it
 * is contracted with is the one the transported tensor carries, which is its
 * projection into the element's basis, and a stress contracted with a strain in
 * that basis loses nothing to the projection. What the same strain would store
 * undamaged is a quadratic form of it. Their difference is what the damage has
 * released, and of that the onset part -- the damage times a quadratic form of
 * the strain -- is integrated by the trilinear mass form with the damage as the
 * weight, so it is exact and not a cell mean. The rest is the root part, and
 * where there is breakage it carries the granular branch's share as well.
 */
/// The energies of DamageEnergies that the moments of the state give, which is what the output of
/// the energies integrates on the port for now: the free energy, the released energy and its parts
/// need the moments of what a cell transports and the trilinear moment, and follow with them.
inline constexpr std::array DamageStateEnergies{
    DamageEnergies[detail::indexOf(DamageEnergies, "damage_kinetic_energy")],
    DamageEnergies[detail::indexOf(DamageEnergies, "damage_undamaged_energy")],
    DamageEnergies[detail::indexOf(DamageEnergies, "mean_damage")],
    DamageEnergies[detail::indexOf(DamageEnergies, "mean_breakage")],
};

template <>
struct EnergyCompute<DamageMaterial> {
  static constexpr auto Energies = detail::concat(MomentumEnergies, DamageStateEnergies);
  static constexpr std::size_t EnergyCount = Energies.size();
  static_assert(detail::descriptorsWellFormed(Energies),
                "energy descriptors must be named, unique, and grouped consistently");

  static constexpr auto MomentumXIdx = detail::indexOf(Energies, "momentumX");
  static constexpr auto MomentumYIdx = detail::indexOf(Energies, "momentumY");
  static constexpr auto MomentumZIdx = detail::indexOf(Energies, "momentumZ");
  static constexpr auto KineticIdx = detail::indexOf(Energies, "damage_kinetic_energy");
  static constexpr auto UndamagedIdx = detail::indexOf(Energies, "damage_undamaged_energy");
  static constexpr auto MeanDamageIdx = detail::indexOf(Energies, "mean_damage");
  static constexpr auto MeanBreakageIdx = detail::indexOf(Energies, "mean_breakage");
  static_assert(MomentumXIdx < EnergyCount, "MomentumX missing from the descriptor list");
  static_assert(MomentumYIdx < EnergyCount, "MomentumY missing from the descriptor list");
  static_assert(MomentumZIdx < EnergyCount, "MomentumZ missing from the descriptor list");
  static_assert(KineticIdx < EnergyCount, "Kinetic missing from the descriptor list");
  static_assert(UndamagedIdx < EnergyCount, "Undamaged missing from the descriptor list");
  static_assert(MeanDamageIdx < EnergyCount, "MeanDamage missing from the descriptor list");
  static_assert(MeanBreakageIdx < EnergyCount, "MeanBreakage missing from the descriptor list");

  /// No anelastic variables. The arguments are accepted uniformly so that EnergyOutput does not
  /// have to branch on the material.
  template <typename Cfg>
  struct Moments {};

  template <typename Cfg>
  static Moments<Cfg> computeMoments(const Real<Cfg>* /*dofs*/, const Real<Cfg>* /*dofsAne*/) {
    return {};
  }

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
  static DamageMaterial::EnergyData<Cfg> initEnergyData(const DamageMaterial& /*material*/) {
    return {};
  }

  /// The energies from the moments of the state of the cell (its strain, its velocity and its
  /// internal variables), which is what the output of the energies integrates (see
  /// DamageStateEnergies for those that need more).
  template <typename Cfg, typename LinearViewT, typename QuadraticViewT>
  static std::array<double, EnergyCount>
      computeEnergies(const DamageMaterial& material,
                      const DamageMaterial::EnergyData<Cfg>& /*data*/,
                      const LinearViewT& linSub,
                      const QuadraticViewT& quadSub,
                      const Moments<Cfg>& /*moments*/,
                      std::size_t /*sim*/) {
    std::array<double, EnergyCount> output{};

    constexpr auto StrainIdx = roleOffset(DamageMaterial::PrimaryGroups, FaceRole::Traction);
    constexpr auto VelocityIdx = DamageMaterial::VelocityOffset;
    constexpr auto AlphaIdx = DamageMaterial::NumQuantities - 2;
    constexpr auto BreakageIdx = DamageMaterial::NumQuantities - 1;

    // The reference tetrahedron, over which the moments are taken.
    constexpr double ReferenceVolume = 1.0 / 6.0;
    // A Voigt pair counts twice in a full contraction of two symmetric tensors.
    constexpr std::array<double, 6> Weight{1.0, 1.0, 1.0, 2.0, 2.0, 2.0};
    const std::array<double, 6> initial{material.epsInitXX,
                                        material.epsInitYY,
                                        material.epsInitZZ,
                                        material.epsInitXY,
                                        material.epsInitYZ,
                                        material.epsInitXZ};

    const auto rho = material.getDensity();
    output[MomentumXIdx] = rho * linSub(0, VelocityIdx + 0);
    output[MomentumYIdx] = rho * linSub(0, VelocityIdx + 1);
    output[MomentumZIdx] = rho * linSub(0, VelocityIdx + 2);
    output[KineticIdx] =
        0.5 * rho *
        (quadSub(VelocityIdx + 0, VelocityIdx + 0) + quadSub(VelocityIdx + 1, VelocityIdx + 1) +
         quadSub(VelocityIdx + 2, VelocityIdx + 2));

    // \int lambda0 / 2 I1^2 + mu0 I2 of the total strain
    double firstLinear = 0.0;
    double firstSquare = 0.0;
    for (std::size_t a = 0; a < 3; ++a) {
      firstLinear += linSub(0, StrainIdx + a);
      for (std::size_t b = 0; b < 3; ++b) {
        firstSquare += quadSub(StrainIdx + a, StrainIdx + b);
      }
    }
    const double firstInitial = initial[0] + initial[1] + initial[2];
    const double firstTotal = firstSquare + 2.0 * firstInitial * firstLinear +
                              firstInitial * firstInitial * ReferenceVolume;
    double secondTotal = 0.0;
    for (std::size_t c = 0; c < 6; ++c) {
      const auto eps = StrainIdx + c;
      secondTotal += Weight[c] * (quadSub(eps, eps) + 2.0 * initial[c] * linSub(0, eps) +
                                  initial[c] * initial[c] * ReferenceVolume);
    }
    output[UndamagedIdx] = 0.5 * material.lambda0 * firstTotal + material.mu0 * secondTotal;

    output[MeanDamageIdx] = linSub(0, AlphaIdx);
    output[MeanBreakageIdx] = linSub(0, BreakageIdx);

    return output;
  }
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_DAMAGE_ENERGY_H_
