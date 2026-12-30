// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SLOWVELOCITYWEAKENINGLAW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SLOWVELOCITYWEAKENINGLAW_H_

#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Numerical/VectorMath.h"
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/RateAndState.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/ThermalPressurization/NoTP.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace seissol::dr::friction_law {

/**
 * The rate-and-state laws with the logarithmic friction coefficient of the slow velocity weakening,
 * once for the host and the device; `Derived` (AgingLaw, SlipLaw) supplies the evolution of the
 * state variable (stateVariableAt).
 */
template <typename Cfg, typename Derived, typename TPMethod>
class SlowVelocityWeakeningLaw
    : public RateAndState<Cfg, SlowVelocityWeakeningLaw<Cfg, Derived, TPMethod>, TPMethod> {
  private:
  // only the CRTP subclass `Derived` constructs this base
  SlowVelocityWeakeningLaw() = default;
  friend Derived;

  public:
  using real = Real<Cfg>;

  static void copyLawStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                    DynamicRupture::Layer& /*layerData*/,
                                    seissol::initializer::AllocationPlace /*place*/) {}

  /// the precision the state variable of this law is stated in. The relaxation rate here is
  /// -expm1(-V dt / L) and grows with the slip rate, so wherever the state actually moves the step
  /// is far above a single-precision ulp: some 8e-3 of the state at a metre per second.
  using StateScalar = real;

  /// the state variable is a closed-form function of the slip rate, so the inversion can carry it
  /// inside its own iteration instead of relaying it through a fixed point
  static constexpr bool FoldsStateVariable = true;

  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      stateVariableAt(const RateAndStateParameters<Cfg, Type>& parameters,
                      std::uint32_t pointIndex,
                      real stateVarReference,
                      real timeIncrement,
                      S localSlipRate) {
    return Derived::stateVariableAt(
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
    using vmath::log;
    const auto stateVariable = Derived::stateVariableAt(
        parameters, pointIndex, stateVarReference, timeIncrement, dualCast<StateScalar>(slipRate));

    const S localStateVariable = dualCast<real>(stateVariable);
    const real localA = parameters.a[pointIndex];
    const real localSl0 = parameters.sl0[pointIndex];
    const S log1 = log(parameters.sr0 * localStateVariable / localSl0);
    const S cExpLog = (parameters.f0[pointIndex] + parameters.b[pointIndex] * log1) / localA;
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
      const real localSl0 = parameters.sl0[pointIndex];
      const real log1 = vmath::log(parameters.sr0 * localStateVariable / localSl0);
      const real localF0 = parameters.f0[pointIndex];
      const real localB = parameters.b[pointIndex];

      const real cLin = static_cast<real>(0.5) / parameters.sr0;
      const real cExpLog = (localF0 + localB * log1) / localA;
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
   * \f[\mu = a \cdot \sinh^{-1} \left( \frac{V}{2V_0} \cdot \exp \left(\frac{f_0 + b \log(V_0\Psi
   * / L)}{a} \right)\right).\f]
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

  // --- the interface of the coupled solve of the time points of a step (see CoupledTimeSolve.h;
  // FastVelocityWeakeningLaw explains it): the friction coefficient here, the state variable in
  // the law (Derived::coupledStateStep and the functions next to it)

  static constexpr bool SupportsCoupledTimeSolve = std::is_same_v<TPMethod, NoTP<Cfg>>;
  static constexpr bool ResamplesStateVariable = false;

  /// the parameters of a point
  struct CoupledParameters {
    real a{};
    real invA{};
    real b{};
    real f0{};
    real sl0{};
    /// 1 / L, 1 / V_0, and V_0 / L
    real invSl0{};
    real invSr0{};
    real invSteadyTime{};
  };

  SEISSOL_HOSTDEVICE static CoupledParameters
      coupledParameters(const FrictionLawData<Cfg>& data, std::size_t ltsFace, std::uint32_t i) {
    constexpr auto One = static_cast<real>(1);
    CoupledParameters parameters{};
    parameters.a = data.a[ltsFace][i];
    parameters.invA = One / parameters.a;
    parameters.b = data.b[ltsFace][i];
    parameters.f0 = data.f0[ltsFace][i];
    parameters.sl0 = data.sl0[ltsFace][i];
    parameters.invSl0 = One / parameters.sl0;
    parameters.invSr0 = One / data.drParameters.rsSr0;
    parameters.invSteadyTime = data.drParameters.rsSr0 * parameters.invSl0;
    return parameters;
  }

  /// the friction coefficient at the state variable of a time point (updateMuFolded there);
  /// `step.logRate` is log(V / V_0)
  template <typename CoupledStateStepT>
  SEISSOL_HOSTDEVICE static rs::FrictionAtPoint<real> coupledFriction(const CoupledParameters& p,
                                                                      const CoupledStateStepT& step,
                                                                      real /*slipRate*/,
                                                                      real stateVariable) {
    using std::log;
    const real evolution = p.b * log(p.invSteadyTime * stateVariable);
    rs::FrictionAtPoint<real> friction{};
    real q{};
    rs::arsinhOfExponent(p.a, (p.f0 + evolution) * p.invA + step.logRate, friction.mu, q);
    friction.slope = p.a * q;
    friction.stateSlope = q * p.b / stateVariable;
    friction.terms = q * (p.f0 + std::abs(evolution) + p.a * std::abs(step.logRate));
    return friction;
  }

  /**
   * Resample the state variable. For Slow Velocity Weakening Laws, we just copy the buffer into the
   * member variable.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void resampleStateVar(FrictionLawContext<Cfg, Type>& ctx) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->stateVariable[ctx.ltsFace][pointIndex] = ctx.stateVariableBuffer[pointIndex];
    });
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SLOWVELOCITYWEAKENINGLAW_H_
