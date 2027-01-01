// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ENERGYBASE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ENERGYBASE_H_

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>
#include <type_traits>

namespace seissol::model {

/// Physical dimension of a reported energy, resolved to an SIUnit by the writer.
enum class EnergyUnit : std::uint8_t {
  Energy,   ///< J
  Power,    ///< W -- instantaneous rates, e.g. viscous dissipation
  Moment,   ///< Nm
  Momentum, ///< Ns
  Scalar,   ///< dimensionless
};

/**
 * Describes one reported energy.
 *
 * The descriptor list is the single source of truth: EnergyCount is derived from
 * it and the output indices are looked up by name, so the list and the values
 * computed for it cannot drift apart.
 *
 * `group` controls the terminal output; the CSV always contains every entry under
 * its `name`. Energies sharing a group are summed and reported on one line as
 *
 *     <groupLabel>: <total>, <shortLabel> x%, <shortLabel> y%, ...
 *
 * A group with a single member prints just the total. An energy without a group
 * is accumulated and written, but not printed on its own -- the writer may still
 * pick it up in a bespoke block, as it does for the momentum triple.
 */
struct EnergyDescriptor {
  std::string_view name;
  EnergyUnit unit = EnergyUnit::Energy;
  /// Energies sharing a group are reported together.
  std::string_view group;
  /// The heading for the group. Set on exactly one of its members.
  std::string_view groupLabel;
  /// This member's name in the percentage list. Omitted for single-member groups.
  std::string_view shortLabel;
  /// Whether every energy output computes it, also one that skips the energies of the volume (see
  /// EnergyOutputParameters::computeVolumeEnergiesEveryOutput).
  bool everyOutput = false;
};

namespace detail {

template <std::size_t A, std::size_t B>
constexpr std::array<EnergyDescriptor, A + B>
    concat(const std::array<EnergyDescriptor, A>& first,
           const std::array<EnergyDescriptor, B>& second) {
  std::array<EnergyDescriptor, A + B> result{};
  for (std::size_t i = 0; i < A; ++i) {
    result[i] = first[i];
  }
  for (std::size_t i = 0; i < B; ++i) {
    result[A + i] = second[i];
  }
  return result;
}

template <std::size_t A, std::size_t B, typename... Rest>
constexpr auto concat(const std::array<EnergyDescriptor, A>& first,
                      const std::array<EnergyDescriptor, B>& second,
                      const Rest&... rest) {
  return concat(concat(first, second), rest...);
}

/// Position of `name` in `list`, or list.size() if absent.
template <std::size_t N>
constexpr std::size_t indexOf(const std::array<EnergyDescriptor, N>& list, std::string_view name) {
  for (std::size_t i = 0; i < N; ++i) {
    if (list[i].name == name) {
      return i;
    }
  }
  return N;
}

/**
 * Compile-time sanity check for a descriptor list. Enforces that
 *  - every entry is named and names are unique (a truncated initializer list
 *    would leave empty names),
 *  - every group carries exactly one groupLabel,
 *  - all members of a group share a unit, since they are summed,
 *  - a shortLabel is only given to a group member.
 */
template <std::size_t N>
constexpr bool descriptorsWellFormed(const std::array<EnergyDescriptor, N>& list) {
  for (std::size_t i = 0; i < N; ++i) {
    if (list[i].name.empty()) {
      return false;
    }
    for (std::size_t j = i + 1; j < N; ++j) {
      if (list[i].name == list[j].name) {
        return false;
      }
    }
    if (list[i].group.empty() && !(list[i].groupLabel.empty() && list[i].shortLabel.empty())) {
      return false;
    }
    if (!list[i].group.empty()) {
      std::size_t labels = 0;
      for (std::size_t j = 0; j < N; ++j) {
        if (list[j].group == list[i].group) {
          if (!list[j].groupLabel.empty()) {
            ++labels;
          }
          if (list[j].unit != list[i].unit) {
            return false;
          }
        }
      }
      if (labels != 1) {
        return false;
      }
    }
  }
  return true;
}

} // namespace detail

// Reusable fragments. Most equation systems report the same core set, so they
// compose their descriptor list from these rather than repeating it.

inline constexpr std::array MomentumEnergies{
    EnergyDescriptor{.name = "momentumX",
                     .unit = EnergyUnit::Momentum,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "momentumY",
                     .unit = EnergyUnit::Momentum,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "momentumZ",
                     .unit = EnergyUnit::Momentum,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
};

/**
 * In the acoustics literature, "acoustic energy" denotes the sum of the kinetic
 * and the potential contribution; the p^2 / 2K term alone is the *potential*
 * energy of the sound field. The two are therefore reported as the two members
 * of one group, and only their sum carries the plain name.
 */
inline constexpr std::array AcousticEnergies{
    EnergyDescriptor{.name = "acoustic_kinetic_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "acoustic",
                     .groupLabel = "Acoustic mechanical energy:",
                     .shortLabel = "kinetic"},
    EnergyDescriptor{.name = "acoustic_potential_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "acoustic",
                     .groupLabel = {},
                     .shortLabel = "potential"},
};

/// Kinetic plus strain energy, i.e. the mechanical energy of the solid.
inline constexpr std::array ElasticEnergies{
    EnergyDescriptor{.name = "elastic_kinetic_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "elastic",
                     .groupLabel = "Elastic mechanical energy:",
                     .shortLabel = "kinetic"},
    EnergyDescriptor{.name = "elastic_strain_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "elastic",
                     .groupLabel = {},
                     .shortLabel = "strain"},
};

/**
 * What a damaged cell reports.
 *
 * The free energy of the rheology is homogeneous of degree two in the strain,
 * so it is half the stress contracted with the strain -- and both are columns
 * of the transported tensor, which makes it a quadratic moment of that tensor.
 * Its difference from what the same strain would store in the undamaged solid
 * is what the damage has released. Of that difference the part linear in the
 * onset ratio is the damage times a quadratic form of the strain, which the
 * weighted moments integrate exactly; the part with the square root of the
 * second invariant is no polynomial and is reported as what remains. The two
 * need not share a sign: in compression the first invariant is negative, and
 * the root part with it.
 *
 * Kinetic and free energy are the two parts of the mechanical energy, and are
 * grouped as such; the released energy and its parts are not parts of it.
 */
inline constexpr std::array DamageEnergies{
    EnergyDescriptor{.name = "damage_kinetic_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "damage",
                     .groupLabel = "Damage mechanical energy:",
                     .shortLabel = "kinetic"},
    EnergyDescriptor{.name = "damage_free_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "damage",
                     .groupLabel = {},
                     .shortLabel = "free"},
    EnergyDescriptor{.name = "damage_undamaged_energy",
                     .unit = EnergyUnit::Energy,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "damage_released_energy",
                     .unit = EnergyUnit::Energy,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "damage_released_onset_energy",
                     .unit = EnergyUnit::Energy,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "damage_released_root_energy",
                     .unit = EnergyUnit::Energy,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "mean_damage",
                     .unit = EnergyUnit::Scalar,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
    EnergyDescriptor{.name = "mean_breakage",
                     .unit = EnergyUnit::Scalar,
                     .group = {},
                     .groupLabel = {},
                     .shortLabel = {}},
};

/**
 * The Maxwell branch springs join the elastic group: the strain energy they hold
 * is part of the stored energy, so reporting the kinetic/strain split without
 * them would understate the stored share.
 */
inline constexpr std::array ViscoelasticEnergies{
    EnergyDescriptor{.name = "anelastic_strain_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "elastic",
                     .groupLabel = {},
                     .shortLabel = "anelastic"},
};

/**
 * The acoustic counterpart. Without a shear modulus, the Maxwell branch springs
 * only hold volumetric strain, i.e. potential energy of the sound field, so they
 * join the acoustic group instead.
 */
inline constexpr std::array ViscoacousticEnergies{
    EnergyDescriptor{.name = "anelastic_potential_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "acoustic",
                     .groupLabel = {},
                     .shortLabel = "anelastic"},
};

/// The power absorbed by the Maxwell branch dashpots, shared by both visco materials.
inline constexpr std::array ViscoEnergies{
    EnergyDescriptor{.name = "viscous_dissipation_rate",
                     .unit = EnergyUnit::Power,
                     .group = "viscous_dissipation",
                     .groupLabel = "Viscous dissipation rate:",
                     .shortLabel = {}},
};

/**
 * The two-phase counterparts. The kinetic energy carries the solid-fluid coupling
 * and the relative fluid motion, the strain energy the storage term of the pore
 * fluid, so neither coincides with the single-phase expression.
 */
inline constexpr std::array PoroelasticEnergies{
    EnergyDescriptor{.name = "poroelastic_kinetic_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "poroelastic",
                     .groupLabel = "Poroelastic mechanical energy:",
                     .shortLabel = "kinetic"},
    EnergyDescriptor{.name = "poroelastic_strain_energy",
                     .unit = EnergyUnit::Energy,
                     .group = "poroelastic",
                     .groupLabel = {},
                     .shortLabel = "strain"},
};

inline constexpr std::array DarcyEnergies{
    EnergyDescriptor{.name = "darcy_dissipation_rate",
                     .unit = EnergyUnit::Power,
                     .group = "darcy_dissipation",
                     .groupLabel = "Darcy dissipation rate:",
                     .shortLabel = {}},
};

/**
 * Specializations provide:
 *   Energies       -- constexpr std::array<EnergyDescriptor, N>, usually composed
 *                     from the fragments above via detail::concat
 *   EnergyCount    -- Energies.size(), never written out by hand
 *   EnergyData     -- per-cell data, see below
 *   Moments        -- per-cell moments beyond the ones EnergyOutput supplies
 *   initEnergyData -- builds EnergyData once, at setup
 *   computeMoments -- builds Moments for one cell from its degrees of freedom
 *   computeEnergies-- evaluates the energies for one cell and one simulation
 *   WeightColumn   -- optional: the column of the transported tensor that weighs
 *                     the trilinear moment; see EnergyWeightColumn
 *
 * computeEnergies receives three moments of the transported tensor I over the
 * reference element: \\int I_J, \\int I_I I_J and \\int w I_I I_J, the last
 * with w the column a material names as WeightColumn. For a solver whose flux
 * is linear in its state, I is that state.
 *
 * Output positions are looked up by name with detail::indexOf rather than
 * hard-coded, so reordering the list cannot silently misplace a value.
 *
 * EnergyData is *precomputed, time-independent* per-cell data -- the anisotropic
 * compliance matrix is the motivating case. It is deliberately **not** an
 * accumulator: computeEnergies takes it by const reference and is a pure function
 * of the current state.
 *
 * Consequence for dissipative materials: report the instantaneous dissipation
 * *rate* (EnergyUnit::Power), not the time-integrated dissipated energy. The
 * integral is a state that would have to be advanced every time step, inside
 * kernels that run on the device, which is out of scope here; integrating the
 * reported rate in postprocessing gives the same quantity to the accuracy of the
 * output interval -- as long as the rate evaluated at the output times represents
 * the time in between. That fails for a relaxation much faster than the time step,
 * such as Darcy friction at typical permeabilities: the state at an output time is
 * then out of equilibrium, and the sampled rate depends on the length of the last
 * time step (see docs/energy-output.rst).
 */
template <typename MaterialT>
struct EnergyCompute;

/// A material that names no column has no use for the trilinear moment, and
/// the energy output does not form it.
inline constexpr std::size_t NoEnergyWeight = static_cast<std::size_t>(-1);

/// The column of the transported quantities that weighs the trilinear moment of the energies of a
/// material (`ComputeT::WeightColumn`), or NoEnergyWeight where the material names none.
template <typename ComputeT, typename = void>
struct EnergyWeightColumn {
  static constexpr std::size_t Value = NoEnergyWeight;
};

template <typename ComputeT>
struct EnergyWeightColumn<ComputeT, std::void_t<decltype(ComputeT::WeightColumn)>> {
  static constexpr std::size_t Value = ComputeT::WeightColumn;
};

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_PHYSICS_ENERGYBASE_H_
