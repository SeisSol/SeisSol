// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSKIN_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSKIN_H_

#include "Alignment.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Typedefs.h"

#include <cmath>
#include <cstddef>

/**
 * A fault that holds back the pore fluid of the porous media on both sides, because its core lets
 * less of it through: a skin. The core is thin against the faces of the mesh, so that all that
 * counts of it is its hydraulic conductance k (m / (Pa s)): the permeability of the core over its
 * width and the viscosity of the fluid. The filtration velocity through the fault, from the plus to
 * the minus side as the normal, is k times the jump J = p+ - p- of the pore pressure.
 *
 * The friction solver has the traction t = (sigma_n, tau_1, tau_2, p) and the velocity
 * u = (v_n, v_1, v_2, q) at the fault, with the filtration velocity q along the normal, and the
 * admittances Y+ and Y- of both sides (see ImpedanceMatrices). The waves from the fault into both
 * sides leave there
 *
 *   u = u+ + Y+ (t_b+ - t+) = u- - Y- (t_b- - t-) ,   t_b+ = t_b- + J e_p .
 *
 * With eta = (Y+ + Y-)^-1, g = eta Y+ e_p, and the traction t* and the filtration q* of the same
 * fault without a skin, that is
 *
 *   t_b- = t* - J g ,   q = q* - a J ,   a = -e_p^T Y- g ,
 *
 * and as q = k J, J = q* / (k + a). The compliance a > 0 is what the pores of both sides take up
 * per Pa of the jump: the fault is as good as sealed if its conductance is far below a, and as good
 * as open far above. The frame of the media is isotropic, so that neither the shear tractions nor
 * the slip have a part in this.
 */
namespace seissol::dr {

/// The unknowns of one side of a fault at a point that move the pore fluid through it, in the
/// coordinates of the face.
template <typename T>
struct PoreFluidSide {
  /// (Pa), negative in compression
  T normalStress{};
  /// (Pa)
  T porePressure{};
  /// (m/s), of the frame
  T normalVelocity{};
  /// (m/s), the velocity of the fluid relative to the frame along the normal, times the porosity
  T filtration{};
};

/// The skin of a face of a fault, see the top of this file. A face between media without pores has
/// none.
template <typename Cfg, bool = HasPoreFluid<Cfg>>
struct FaultSkin {};

/// The skin of a face between porous media.
template <typename Cfg>
struct FaultSkin<Cfg, true> {
  using real = Real<Cfg>;

  /// whether the conductance is finite at any point of the face; if not, the face has no skin
  bool exists{false};
  /// the filtration q* that the jumps of the tractions drive (m / (Pa s)): a, per Pa that the pore
  /// pressure is higher on the plus side, and e_p^T Y- eta Y+ e_n, per Pa that the normal stress is
  /// higher on the minus side
  real pressureCompliance{};
  real stressCompliance{};
  /// what the jump J takes from the normal stress and from the pore pressure on the minus side, the
  /// first and the last component of g; they are also the weights of the velocities in q*
  real stressShare{};
  real pressureShare{};
  /// k (m / (Pa s)) per point, zero where the fault is sealed and infinite where it lets the fluid
  /// pass; with the skins that the regions of the mesh on both sides have at the face (see
  /// model::sideConductance)
  alignas(Alignment) real conductance[misc::NumPaddedPoints<Cfg>]{};

  /// The jump J of the pore pressure (Pa) across the fault at the point `pointIndex`, between the
  /// unknowns `plus` and `minus` of both sides.
  template <typename T>
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T pressureJump(
      std::size_t pointIndex, const PoreFluidSide<T>& plus, const PoreFluidSide<T>& minus) const {
    const T filtration = pressureCompliance * (plus.porePressure - minus.porePressure) +
                         stressCompliance * (minus.normalStress - plus.normalStress) +
                         stressShare * (plus.normalVelocity - minus.normalVelocity) +
                         plus.filtration + pressureShare * (minus.filtration - plus.filtration);
    return filtration / (conductance[pointIndex] + pressureCompliance);
  }
};

/// The pore pressure (Pa) that the strength of the fault takes after `rule` where it is `plus` and
/// `minus` on the two sides.
template <typename T>
[[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE T
    strengthPressure(misc::StrengthPorePressure rule, T plus, T minus) {
  const T mean = T{0.5} * (plus + minus);
  // the larger one, which the strength takes this part of the jump above the mean
  const T share = rule == misc::StrengthPorePressure::Maximum ? T{0.5} : T{0};
  return mean + share * std::abs(plus - minus);
}

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_FAULTSKIN_H_
