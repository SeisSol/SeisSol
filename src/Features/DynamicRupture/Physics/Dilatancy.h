// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_DILATANCY_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_DILATANCY_H_

#include "Core/Common/Marker.h"
#include "Core/Numerical/VectorMath.h"

/**
 * The pores of a shear zone open while it slips, after Segall and Rice (1995,
 * doi:10.1029/95JB02403): the porosity \f$\phi\f$ approaches a steady state that grows with the
 * slip rate \f$V\f$, over the slip \f$L_\phi\f$,
 * \f[ \frac{\partial \phi}{\partial t} = -\frac{V}{L_\phi} \left(\phi - \phi_{ss}\right), \qquad
 *     \phi_{ss} = \epsilon \ln \frac{V}{V_0}. \f]
 * It is counted from the porosity of the steady state at the slip rate \f$V_0\f$. While the pores
 * open faster than the fluid flows in, its pressure falls, and the fault gets stronger.
 */
namespace seissol::dr::friction_law::dilatancy {

/// The porosity of a point during a sub-step, over which the slip rate is constant.
template <typename T>
struct PorosityStep {
  /// the porosity when the sub-step begins
  T porosity{};
  /// \f$\epsilon\f$, the growth of the steady porosity where the slip rate grows by the factor e
  T coefficient{};
  /// \f$V_0\f$ (m/s)
  T referenceSlipRate{};
  /// \f$\Delta t / L_\phi\f$ (s/m), with the length of the sub-step
  T durationPerSlip{};

  /// The change of the porosity over the sub-step at the slip rate `slipRate` > 0 (m/s), which may
  /// be a number that carries its derivative. Added to the porosity, it has the steady state as an
  /// exact fixed point in any precision (see FastVelocityWeakeningLaw::stateVariableAt).
  template <typename S>
  [[nodiscard]] SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE S change(S slipRate) const {
    using vmath::expm1;
    using vmath::log;
    const S steady = coefficient * log(slipRate / referenceSlipRate);
    return (porosity - steady) * expm1(-slipRate * durationPerSlip);
  }
};

} // namespace seissol::dr::friction_law::dilatancy

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_PHYSICS_DILATANCY_H_
