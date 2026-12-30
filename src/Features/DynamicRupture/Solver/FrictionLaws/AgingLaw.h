// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_AGINGLAW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_AGINGLAW_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/SlowVelocityWeakeningLaw.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/// Rate-and-state friction with the aging law, once for the host and the device: the state
/// variable, a time (s), grows while the fault rests, and approaches L / V while it slips.
/// `PorePressureT` computes the pressure of the pore fluid (NoPorePressure, ThermalPressurization),
/// and `StrengthT` says how the strength follows the normal stress and the friction
/// (ImmediateNormalStress, RegularizedNormalStress, ViscousFlow).
template <typename Cfg, typename PorePressureT, typename StrengthT = ImmediateNormalStress<Cfg>>
class AgingLaw : public SlowVelocityWeakeningLaw<Cfg,
                                                 AgingLaw<Cfg, PorePressureT, StrengthT>,
                                                 PorePressureT,
                                                 StrengthT> {
  public:
  using real = Real<Cfg>;
  using Parameters = RateAndStateParameters<Cfg>;

  /**
   * Integrates the state variable ODE in time
   * \f[ \frac{\partial \Psi}{\partial t} = 1 - \frac{V}{L} \Psi \f]
   * Analytic solution:
   * \f[\Psi(t) = \frac{L}{V} + \left(\Psi_0 - \frac{L}{V}\right) \exp\left( -\frac{V}{L} \cdot t
   * \right). \f]
   * @param parameters the parameters of the law at the points of the face
   * @param pointIndex the index of the point in the face
   * @param stateVarReference \f$ \Psi_0 \f$
   * @param timeIncrement \f$ t \f$
   * @param localSlipRate \f$ V \f$
   * @return \f$ \Psi(t) \f$
   */
  /// generic over the scalar the slip rate arrives in; see SlowVelocityWeakeningLaw::StateScalar
  template <typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S stateVariableAt(const Parameters& parameters,
                                                                    std::uint32_t pointIndex,
                                                                    real stateVarReference,
                                                                    real timeIncrement,
                                                                    S localSlipRate) {
    using vmath::exp;
    const real localSl0 = parameters.sl0[pointIndex];
    const S preexp1 = -localSlipRate * (timeIncrement / localSl0);
    // (L / V) (1 - exp(-V t / L)) is t times the mean of the relaxation over the step. Stated that
    // way, neither L / V nor its derivative -L / V^2 appears: at the slip-rate floor the quotient
    // is 2e33 and multiplies a relaxation of 5e-38, and the derivative leaves single precision
    // outright, though the state itself is simply the time step there.
    const S weight = rs::relaxationWeight(-preexp1);
    // The relaxation towards L / V with a single exponential, psi0 + (L / V - psi0) (1 - exp(p)),
    // keeps L / V as its fixed point (see FastVelocityWeakeningLaw::stateVariableAt); with
    // 1 - exp(p) = -p weight, it reads psi0 + weight (t + psi0 p) and leaves L / V out as well.
    // With exp once the step relaxes more than half the way, since mu takes the logarithm of the
    // state and the form with expm1 alone may then round it to zero.
    if (valueOf(-preexp1 * weight) < static_cast<real>(0.5)) {
      return stateVarReference + weight * (timeIncrement + stateVarReference * preexp1);
    }
    return stateVarReference * exp(preexp1) + timeIncrement * weight;
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_AGINGLAW_H_
