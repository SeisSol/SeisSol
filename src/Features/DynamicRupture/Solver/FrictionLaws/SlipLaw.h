// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SLIPLAW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SLIPLAW_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/SlowVelocityWeakeningLaw.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/// Rate-and-state friction with the slip law, once for the host and the device: the state variable,
/// a time (s), only changes while the fault slips. `TPMethod` is the thermal pressurization (NoTP,
/// ThermalPressurization).
template <typename Cfg, typename TPMethod>
class SlipLaw : public SlowVelocityWeakeningLaw<Cfg, SlipLaw<Cfg, TPMethod>, TPMethod> {
  public:
  using real = Real<Cfg>;

  /**
   * Integrates the state variable ODE in time
   * \f[\frac{\partial \Psi}{\partial t} = - \frac{V}{L}\Psi \cdot \log\left( \frac{V}{L} \Psi
   * \right). \f]
   * Analytic solution
   * \f[ \Psi(t) = \frac{L}{V} \exp\left[ \log\left( \frac{V
   * \Psi_0}{L}\right) \exp\left( - \frac{V}{L} t\right)\right].\f]
   * @param parameters the parameters of the law at the points of the face
   * @param pointIndex the index of the point in the face
   * @param stateVarReference \f$ \Psi_0 \f$
   * @param timeIncrement \f$ t \f$
   * @param localSlipRate \f$ V \f$
   * @return \f$ \Psi(t) \f$
   */
  /// generic over the scalar the slip rate arrives in; see SlowVelocityWeakeningLaw::StateScalar
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      stateVariableAt(const RateAndStateParameters<Cfg, Type>& parameters,
                      std::uint32_t pointIndex,
                      real stateVarReference,
                      real timeIncrement,
                      S localSlipRate) {
    using vmath::exp;
    using vmath::expm1;
    using vmath::log;
    const real localSl0 = parameters.sl0[pointIndex];
    const S preexp1 = -localSlipRate * (timeIncrement / localSl0);
    const S exp1m = -expm1(preexp1);
    // (L / V) (V Psi / L)^e is the weighted geometric mean of L / V and Psi, with the weights
    // 1 - e and e, so it is an exponential of logarithms and nothing else. Formed that way the
    // large quotient and the small power beside it never meet. As a product they have to: each
    // factor's derivative is of the order L / V^2 while their product's is of the order t / V,
    // fourteen decades below it at a slip rate of a picometre a second, so in single precision the
    // derivative comes back as exactly zero for every slip rate under a millimetre a second and as
    // an infinity under 1e-22. Both the base and the exponent follow the slip rate, and here both
    // do so through the exponent.
    //
    // The mean is the state times the exponential of the change of its logarithm,
    // (1 - e) log(L / (V Psi)). As the sum of both logarithms, the exponent would carry the
    // logarithm of the state itself, some ten to thirty, and single precision would round away
    // every change of the state below a few parts in a million per step: much of the slow phase
    // before a rupture. The first weight goes through expm1, because 1 - exp(-z) cancels wherever
    // the relaxation is slight.
    const S logQuotient = vmath::log(localSl0) - log(localSlipRate);
    return stateVarReference * exp(exp1m * (logQuotient - vmath::log(stateVarReference)));
  }

  /// what follows from the slip rate of a time point alone (see stateVariableAt and
  /// SlowVelocityWeakeningLaw::coupledFriction)
  struct CoupledStateStep {
    /// log(V / V_0)
    real logRate{};
    /// exp(-V dt / L), 1 - exp(-V dt / L), V dt / L, and log(L / V)
    real decay{};
    real relaxation{};
    real slip{};
    real logQuotient{};
  };

  template <typename ParametersT>
  SEISSOL_HOSTDEVICE static CoupledStateStep
      coupledStateStep(const ParametersT& p, real slipRate, real timeIncrement) {
    using std::exp;
    using std::expm1;
    using std::log;
    const real preexp1 = -slipRate * (timeIncrement * p.invSl0);
    CoupledStateStep step{};
    step.logRate = log(slipRate * p.invSr0);
    step.decay = exp(preexp1);
    step.relaxation = -expm1(preexp1);
    step.slip = -preexp1;
    step.logQuotient = -log(p.invSteadyTime) - step.logRate;
    return step;
  }

  SEISSOL_HOSTDEVICE static real coupledState(const CoupledStateStep& step,
                                              real stateVarReference) {
    using std::exp;
    using std::log;
    return stateVarReference * exp(step.relaxation * (step.logQuotient - log(stateVarReference)));
  }

  SEISSOL_HOSTDEVICE static void coupledStateDerivatives(const CoupledStateStep& step,
                                                         real stateVarReference,
                                                         real stateVariable,
                                                         real& slope,
                                                         real& decay) {
    using std::log;
    // log Psi = (1 - e^{-D}) log(L / V) + e^{-D} log Psi_before, D = V dt / L
    decay = stateVariable * step.decay / stateVarReference;
    slope = stateVariable * (step.slip * step.decay * (step.logQuotient - log(stateVarReference)) -
                             step.relaxation);
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SLIPLAW_H_
