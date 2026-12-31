// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FASTVELOCITYWEAKENINGLAW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FASTVELOCITYWEAKENINGLAW_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/RateAndState.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>

namespace seissol::dr::friction_law {

/// Rate-and-state friction with fast velocity weakening, once for the host and the device: while
/// the fault slips, the state variable (without a unit) approaches its steady state, in which the
/// friction coefficient falls towards muW above the slip rate srW. `TPMethod` is the thermal
/// pressurization (NoTP, ThermalPressurization).
template <typename Cfg, typename TPMethod>
class FastVelocityWeakeningLaw
    : public RateAndState<Cfg, FastVelocityWeakeningLaw<Cfg, TPMethod>, TPMethod> {
  public:
  using real = Real<Cfg>;

  /// Points `data` at the variables of the layer that only this law has.
  static void copyLawStorageToLocal(FrictionLawData<Cfg>* data,
                                    DynamicRupture::Layer& layerData,
                                    seissol::initializer::AllocationPlace place) {
    data->srW = layerData.var<LTSRateAndStateFastVelocityWeakening::RsSrW>(Cfg(), place);
  }

  /// also the weakened friction coefficient and the slip rate where the fault weakens
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static RateAndStateParameters<Cfg, Type>
      loadParameters(const FrictionLawContext<Cfg, Type>& ctx) {
    auto parameters =
        RateAndState<Cfg, FastVelocityWeakeningLaw<Cfg, TPMethod>, TPMethod>::loadParameters(ctx);
    parameters.muW = pointParameter(ctx, ctx.data->muW);
    parameters.srW = pointParameter(ctx, ctx.data->srW);
    return parameters;
  }

  /// the precision the state variable of this law is stated in
  using StateScalar = real;

  /// the state variable is a closed-form function of the slip rate, so the inversion can carry it
  /// inside its own iteration instead of relaying it through a fixed point
  static constexpr bool FoldsStateVariable = true;

  /// the state variable of this law is about as large as a friction coefficient at all times
  static constexpr bool BuffersStateChange = true;

  /**
   * Integrates the state variable ODE in time
   * \f[\frac{\partial \Psi}{\partial t} = - \frac{V}{L}\left(\Psi - \Psi_{ss}(V) \right)\f]
   * with steady state variable \f$\Psi_{ss}\f$.
   * Assume \f$V\f$ is constant through the time interval, then the analytic solution is:
   * \f[ \Psi(t) = \Psi_0 \exp\left( -\frac{V}{L} t \right) + \Psi_{ss} \left( 1 - \exp\left(
   * - \frac{V}{L} t\right) \right).\f]
   * @param parameters the parameters of the law at the points of the face
   * @param pointIndex the index of the point in the face
   * @param stateVarReference \f$ \Psi_0 \f$
   * @param timeIncrement \f$ t \f$
   * @param localSlipRate \f$ V \f$
   * @return \f$ \Psi(t) - \Psi_0 \f$
   */
  /// generic over the scalar the slip rate arrives in, so that the inversion can differentiate
  /// the state variable by the very slip rate it is solving for
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      stateVariableChange(const RateAndStateParameters<Cfg, Type>& parameters,
                          std::uint32_t pointIndex,
                          real stateVarReference,
                          real timeIncrement,
                          S localSlipRate) {
    using vmath::expm1;
    using vmath::log;
    const real localMuW = parameters.muW[pointIndex];
    const real localSrW = parameters.srW[pointIndex];
    const real localA = parameters.a[pointIndex];
    const real localSl0 = parameters.sl0[pointIndex];

    // low-velocity steady state friction coefficient
    const S lowVelocityFriction =
        rs::positivePart(parameters.f0[pointIndex] -
                         (parameters.b[pointIndex] - localA) * log(localSlipRate / parameters.sr0));
    const S steadyStateFrictionCoefficient =
        localMuW +
        (lowVelocityFriction - localMuW) /
            eighthRoot(static_cast<real>(1.0) + misc::power<8>(localSlipRate / localSrW));
    // TODO: check again, if double precision is necessary here (earlier, there were cancellation
    // issues)
    // stated over V / (2 V_0) rather than under 2 V_0 / V: the reciprocal's derivative is
    // -2 V_0 / V^2, which at the slip-rate floor is 2e64 and leaves single precision, while the
    // state variable it belongs to is perfectly well behaved there
    const S steadyStateStateVariable =
        localA * rs::logsinhOver(localSlipRate * (static_cast<real>(0.5) / parameters.sr0),
                                 steadyStateFrictionCoefficient / localA);

    // Exact integration over the step with the slip rate held fixed. Written as psi0 + (psi_ss -
    // psi0) * (1 - exp(p)), it keeps psi_ss as its exact fixed point in any precision. The form
    // psi_ss * (1 - exp(p)) + psi0 * exp(p) rounds exp and expm1 independently, and their mismatch
    // moves the fixed point by L / (V dt) times as much, a few thousand here; in single precision
    // on a device, whose expf errs to one side, that biased the state variable of every sliding
    // point.
    const S preexp1 = -localSlipRate * (timeIncrement / localSl0);
    const S exp1m = -expm1(preexp1);
    return (steadyStateStateVariable - stateVarReference) * exp1m;
  }

  /// the state variable after the time increment
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      stateVariableAt(const RateAndStateParameters<Cfg, Type>& parameters,
                      std::uint32_t pointIndex,
                      real stateVarReference,
                      real timeIncrement,
                      S localSlipRate) {
    return stateVarReference +
           stateVariableChange(
               parameters, pointIndex, stateVarReference, timeIncrement, localSlipRate);
  }

  /// The friction coefficient at a slip rate, with the state variable evaluated at that very slip
  /// rate. Both dependencies travel through the scalar, so a dual number comes back carrying
  /// d(mu)/dV of the composition.
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      updateMuFolded(const RateAndStateParameters<Cfg, Type>& parameters,
                     std::uint32_t pointIndex,
                     S slipRate,
                     real stateVarReference,
                     real timeIncrement) {
    const auto stateVariable = stateVariableAt(
        parameters, pointIndex, stateVarReference, timeIncrement, dualCast<StateScalar>(slipRate));

    const S localStateVariable = dualCast<real>(stateVariable);
    const real localA = parameters.a[pointIndex];
    const S cExpLog = localStateVariable / localA;
    const real cLin = static_cast<real>(0.5) / parameters.sr0;
    return localA * rs::arsinhexp(cLin * slipRate, cExpLog, rs::computeCExp(cExpLog));
  }

  /// What the friction coefficient, a asinh(cLin V exp(cExpLog)), takes at the points of a range
  /// besides the slip rate V; cExp is exp(cExpLog) (see rs::computeCExp).
  template <common::RangeType Type>
  struct MuDetails {
    PointValues<Cfg, Type> a{};
    PointValues<Cfg, Type> cLin{};
    PointValues<Cfg, Type> cExpLog{};
    PointValues<Cfg, Type> cExp{};
  };

  /// the coefficients of mu precomputed from the state variable (ctx.stateVariableBuffer) of
  /// the points of the range
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static MuDetails<Type>
      getMuDetails(const FrictionLawContext<Cfg, Type>& ctx,
                   const RateAndStateParameters<Cfg, Type>& parameters) {
    MuDetails<Type> details{};
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      const real localStateVariable = ctx.stateVariableBuffer[pointIndex];
      const real localA = parameters.a[pointIndex];

      const real cLin = static_cast<real>(0.5) / parameters.sr0;
      const real cExpLog = localStateVariable / localA;
      const real cExp = rs::computeCExp(cExpLog);

      details.a[pointIndex] = localA;
      details.cLin[pointIndex] = cLin;
      details.cExpLog[pointIndex] = cExpLog;
      details.cExp[pointIndex] = cExp;
    });
    return details;
  }

  /**
   * Computes the friction coefficient from the state variable and slip rate
   * \f[\mu = a \cdot \sinh^{-1} \left( \frac{V}{2V_0} \cdot \exp
   * \left(\frac{\Psi}{a}\right)\right). \f]
   * @param pointIndex the index of the point in the face
   * @param localSlipRateMagnitude \f$ V \f$
   * @param details what getMuDetails() has computed from the state variable \f$ \Psi \f$
   * @return \f$ \mu \f$
   */
  /// generic over the scalar: a dual slip rate carries the derivative out with the value
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      updateMu(const RateAndStateParameters<Cfg, Type>& /*parameters*/,
               std::uint32_t pointIndex,
               S localSlipRateMagnitude,
               const MuDetails<Type>& details) {
    const S lx = details.cLin[pointIndex] * localSlipRateMagnitude;
    return details.a[pointIndex] *
           rs::arsinhexp(lx, details.cExpLog[pointIndex], details.cExp[pointIndex]);
  }

  // --- the interface of the coupled solve of the time points of a step (see CoupledTimeSolve.h):
  // stateVariableAt and updateMuFolded, split into what follows from the slip rate of a time point
  // alone, its state variable, and its friction coefficient, with the derivatives that the coupled
  // Newton step needs. Slopes by the slip rate are taken in log V (V times the derivative by V).
  // The logarithm of the slip rate serves the steady state and the friction coefficient, and where
  // the friction coefficient is large against a, neither needs another function.

  static constexpr bool SupportsCoupledTimeSolve = std::is_same_v<TPMethod, NoTP<Cfg>>;
  /// whether the state variable at the end of the step is resampled (see resampleStateVar)
  static constexpr bool ResamplesStateVariable = true;

  /// the parameters of a point
  struct CoupledParameters {
    real a{};
    real invA{};
    /// b - a
    real weakening{};
    real f0{};
    real muW{};
    /// 1 / V_w, 1 / L and 1 / V_0
    real invSrW{};
    real invSl0{};
    real invSr0{};
  };

  SEISSOL_HOSTDEVICE static CoupledParameters
      coupledParameters(const FrictionLawData<Cfg>& data, std::size_t ltsFace, std::uint32_t i) {
    constexpr auto One = static_cast<real>(1);
    CoupledParameters parameters{};
    parameters.a = data.a[ltsFace][i];
    parameters.invA = One / parameters.a;
    parameters.weakening = data.b[ltsFace][i] - parameters.a;
    parameters.f0 = data.f0[ltsFace][i];
    parameters.muW = data.muW[ltsFace][i];
    parameters.invSrW = One / data.srW[ltsFace][i];
    parameters.invSl0 = One / data.sl0[ltsFace][i];
    parameters.invSr0 = One / data.drParameters.rsSr0;
    return parameters;
  }

  /// what follows from the slip rate of a time point alone: the steady state of the state variable
  /// with its slope, and the relaxation over the interval
  struct CoupledStateStep {
    /// log(V / V_0)
    real logRate{};
    real steadyState{};
    real steadyStateSlope{};
    /// 1 - exp(-V dt / L), and V dt / L
    real relaxation{};
    real slip{};
  };

  SEISSOL_HOSTDEVICE static CoupledStateStep
      coupledStateStep(const CoupledParameters& p, real slipRate, real timeIncrement) {
    using std::expm1;
    using std::log;
    constexpr auto Zero = static_cast<real>(0);
    constexpr auto One = static_cast<real>(1);
    CoupledStateStep step{};
    step.logRate = log(slipRate * p.invSr0);
    // the steady-state friction mu_w + (f_LV - mu_w) (1 + (V / V_w)^8)^(-1/8), and its slope
    const real raw = p.f0 - p.weakening * step.logRate;
    // (bounded, so that the products with its reciprocal stay finite)
    constexpr real Largest =
        std::numeric_limits<real>::max() * std::numeric_limits<real>::epsilon();
    const real x8 = std::min(misc::power<8>(slipRate * p.invSrW), Largest);
    const real invRoot2 = rs::inverseSqrt(One + x8);
    const real invRoot8 = rs::inverseSqrt(rs::inverseSqrt(invRoot2));
    const real weakened = (std::max(raw, Zero) - p.muW) * invRoot8;
    const real friction = p.muW + weakened;
    // (x^8 / (1 + x^8) = 1 - 1 / (1 + x^8) loses digits where the fault does not weaken at all)
    const real frictionSlope =
        (raw > Zero ? -p.weakening * invRoot8 : Zero) - weakened * (x8 * (invRoot2 * invRoot2));
    // a log(2 V_0 / V sinh(f_ss / a)) = f_ss + a log(1 - exp(-2 f_ss / a)) - a log(V / V_0)
    const real c = friction * p.invA;
    step.steadyState = friction - p.a * step.logRate;
    step.steadyStateSlope = frictionSlope - p.a;
    if (c < rs::asymptoticExponent<real>()) {
      // (The friction of a fault that strengthens with the slip rate falls to zero at the lowest
      // ones, and the state variable of its steady state without bound. The bound leaves the
      // product with the relaxation, which vanishes there, a number.)
      const real difference = -expm1(static_cast<real>(-2) * c);
      step.steadyState += p.a * log(std::max(difference, std::numeric_limits<real>::min()));
      // coth(f_ss / a) = (2 - d) / d; the bound does not change with the slip rate, although the
      // friction rounds to zero while its slope, mu_w (V / V_w)^8 there, does not yet
      step.steadyStateSlope =
          (difference > Zero ? frictionSlope * ((static_cast<real>(2) - difference) / difference)
                             : Zero) -
          p.a;
    }
    step.slip = slipRate * (timeIncrement * p.invSl0);
    step.relaxation = -expm1(-step.slip);
    return step;
  }

  /// the change of the state variable up to the time point, from the one before it
  /// (stateVariableChange)
  SEISSOL_HOSTDEVICE static real coupledStateChange(const CoupledStateStep& step,
                                                    real stateVarReference) {
    return (step.steadyState - stateVarReference) * step.relaxation;
  }

  /// the state variable at the time point, from the one before it (stateVariableAt)
  SEISSOL_HOSTDEVICE static real coupledState(const CoupledStateStep& step,
                                              real stateVarReference) {
    return stateVarReference + coupledStateChange(step, stateVarReference);
  }

  /// V dPsi / dV and dPsi / dPsi_before at the time point
  SEISSOL_HOSTDEVICE static void coupledStateDerivatives(const CoupledStateStep& step,
                                                         real stateVarReference,
                                                         real /*stateVariable*/,
                                                         real& slope,
                                                         real& decay) {
    decay = static_cast<real>(1) - step.relaxation;
    slope = step.steadyStateSlope * step.relaxation +
            (step.steadyState - stateVarReference) * step.slip * decay;
  }

  /// the friction coefficient at the state variable of a time point (updateMuFolded there)
  SEISSOL_HOSTDEVICE static rs::FrictionAtPoint<real> coupledFriction(const CoupledParameters& p,
                                                                      const CoupledStateStep& step,
                                                                      real /*slipRate*/,
                                                                      real stateVariable) {
    rs::FrictionAtPoint<real> friction{};
    rs::arsinhOfExponent(
        p.a, stateVariable * p.invA + step.logRate, friction.mu, friction.stateSlope);
    friction.slope = p.a * friction.stateSlope;
    friction.terms = friction.stateSlope * (std::abs(stateVariable) + p.a * std::abs(step.logRate));
    return friction;
  }

  /**
   * Resample the change of the state variable over the step, so that the state variable lies in the
   * same polynomial space as the degrees of freedom (see resample), and add it.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void resampleStateVar(FrictionLawContext<Cfg, Type>& ctx) {
    const auto ltsFace = ctx.ltsFace;
    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> resampledDeltaStateVar{};
    resample(ctx, ctx.stateVariableBuffer, resampledDeltaStateVar);

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->stateVariable[ltsFace][pointIndex] += resampledDeltaStateVar[pointIndex];
    });
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FASTVELOCITYWEAKENINGLAW_H_
