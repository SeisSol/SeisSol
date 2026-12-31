// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SEVEREVELOCITYWEAKENINGLAW_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SEVEREVELOCITYWEAKENINGLAW_H_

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
 * Rate-and-state friction with severe velocity weakening, once for the host and the device, after
 * Ampuero and Ben-Zion (2008), whose equation 1 has a typo. The friction coefficient is
 * \f[ \mu = f_0 + a \frac{V}{V + V_0} - b \frac{\Psi}{\Psi + L}, \f]
 * and the state variable, a slip (m), follows
 * \f[ \frac{\partial \Psi}{\partial t} = V - \frac{V_0}{L} \Psi. \f]
 * In the steady state, \f$ \mu = f_0 + (a - b) \frac{V}{V + V_0} \f$, which comes to
 * \f$ f_0 + a - b \f$ at high slip rates. The time \f$ L / V_0 \f$ tunes between weakening with the
 * slip and weakening with the slip rate. The parameters a, b, and L are not equivalent to those of
 * AgingLaw and SlipLaw. `TPMethod` is the thermal pressurization (NoTP, ThermalPressurization).
 */
template <typename Cfg, typename TPMethod>
class SevereVelocityWeakeningLaw
    : public RateAndState<Cfg, SevereVelocityWeakeningLaw<Cfg, TPMethod>, TPMethod> {
  public:
  using real = Real<Cfg>;

  static void copyLawStorageToLocal(FrictionLawData<Cfg>* /*data*/,
                                    DynamicRupture::Layer& /*layerData*/,
                                    seissol::initializer::AllocationPlace /*place*/) {}

  /// the precision the state variable of this law is stated in. Unlike the other laws the
  /// relaxation rate here is -expm1(-V0 dt / L): it follows the reference slip rate rather than
  /// the actual one, so a step moves the state by some 2.5e-8 of itself whatever the fault is
  /// doing, which is below a single-precision ulp at every slip rate.
  using StateScalar = double;

  /// the state variable is a closed-form function of the slip rate, so the inversion can carry it
  /// inside its own iteration instead of relaying it through a fixed point
  static constexpr bool FoldsStateVariable = true;

  // Note that we need double precision here, since single precision led to NaNs.
  /// generic over the scalar the slip rate arrives in, so that the inversion can differentiate
  /// the state variable by the very slip rate it is solving for
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      stateVariableAt(const RateAndStateParameters<Cfg, Type>& parameters,
                      std::uint32_t pointIndex,
                      double stateVarReference,
                      double timeIncrement,
                      S localSlipRate) {
    const double localSl0 = parameters.sl0[pointIndex];

    const S steadyStateStateVariable = localSlipRate * (localSl0 / parameters.sr0);

    const double preexp1 = -parameters.sr0 * (timeIncrement / localSl0);
    const double exp1m = -vmath::expm1(preexp1);
    // the relaxation towards the steady state with expm1 alone, which keeps it as its exact fixed
    // point (see FastVelocityWeakeningLaw::stateVariableAt)
    return stateVarReference + (steadyStateStateVariable - stateVarReference) * exp1m;
  }

  // --- the interface of the coupled solve of the time points of a step (see CoupledTimeSolve.h;
  // FastVelocityWeakeningLaw explains it). The state variable is formed in double precision, as
  // stateVariableAt forms it.

  static constexpr bool SupportsCoupledTimeSolve = std::is_same_v<TPMethod, NoTP<Cfg>>;
  static constexpr bool ResamplesStateVariable = false;

  /// the parameters of a point
  struct CoupledParameters {
    real a{};
    real b{};
    real f0{};
    real sl0{};
    real sr0{};
  };

  SEISSOL_HOSTDEVICE static CoupledParameters
      coupledParameters(const FrictionLawData<Cfg>& data, std::size_t ltsFace, std::uint32_t i) {
    CoupledParameters parameters{};
    parameters.a = data.a[ltsFace][i];
    parameters.b = data.b[ltsFace][i];
    parameters.f0 = data.f0[ltsFace][i];
    parameters.sl0 = data.sl0[ltsFace][i];
    parameters.sr0 = data.drParameters.rsSr0;
    return parameters;
  }

  /// the steady state that follows from the slip rate of a time point, and the relaxation over the
  /// interval, which does not depend on it
  struct CoupledStateStep {
    double steadyState{};
    double relaxation{};
  };

  SEISSOL_HOSTDEVICE static CoupledStateStep
      coupledStateStep(const CoupledParameters& p, real slipRate, real timeIncrement) {
    const double localSl0 = p.sl0;
    const double sr0 = p.sr0;
    CoupledStateStep step{};
    step.steadyState = static_cast<double>(slipRate) * (localSl0 / sr0);
    step.relaxation = -std::expm1(-sr0 * (static_cast<double>(timeIncrement) / localSl0));
    return step;
  }

  SEISSOL_HOSTDEVICE static real coupledState(const CoupledStateStep& step,
                                              real stateVarReference) {
    const double reference = stateVarReference;
    return static_cast<real>(reference + (step.steadyState - reference) * step.relaxation);
  }

  SEISSOL_HOSTDEVICE static void coupledStateDerivatives(const CoupledStateStep& step,
                                                         real /*stateVarReference*/,
                                                         real /*stateVariable*/,
                                                         real& slope,
                                                         real& decay) {
    decay = static_cast<real>(1.0 - step.relaxation);
    slope = static_cast<real>(step.steadyState * step.relaxation);
  }

  /// the friction coefficient at the state variable of a time point (updateMuFolded there)
  SEISSOL_HOSTDEVICE static rs::FrictionAtPoint<real>
      coupledFriction(const CoupledParameters& p,
                      const CoupledStateStep& /*step*/,
                      real slipRate,
                      real stateVariable) {
    const real invRateSum = static_cast<real>(1) / (slipRate + p.sr0);
    const real invStateSum = static_cast<real>(1) / (stateVariable + p.sl0);
    const real direct = p.a * (slipRate * invRateSum);
    const real evolution = p.b * (stateVariable * invStateSum);
    rs::FrictionAtPoint<real> friction{};
    friction.mu = p.f0 + direct - evolution;
    friction.slope = direct * (p.sr0 * invRateSum);
    friction.stateSlope = -p.b * (p.sl0 * invStateSum) * invStateSum;
    friction.terms = p.f0 + direct + std::abs(evolution);
    return friction;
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
    const auto stateVariable = stateVariableAt(parameters,
                                               pointIndex,
                                               static_cast<double>(stateVarReference),
                                               static_cast<double>(timeIncrement),
                                               dualCast<StateScalar>(slipRate));

    const S localStateVariable = dualCast<real>(stateVariable);
    const real localSl0 = parameters.sl0[pointIndex];
    const S c = parameters.b[pointIndex] * localStateVariable / (localStateVariable + localSl0);
    return parameters.f0[pointIndex] +
           parameters.a[pointIndex] * slipRate / (slipRate + parameters.sr0) - c;
  }

  /// What the friction coefficient, f0 + a V / (V + V_0) - c, takes at the points of a range
  /// besides the slip rate V; the state variable is in c.
  template <common::RangeType Type>
  struct MuDetails {
    PointValues<Cfg, Type> a{};
    PointValues<Cfg, Type> c{};
    PointValues<Cfg, Type> f0{};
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
      const real c =
          parameters.b[pointIndex] * localStateVariable / (localStateVariable + localSl0);

      details.a[pointIndex] = localA;
      details.c[pointIndex] = c;
      details.f0[pointIndex] = parameters.f0[pointIndex];
    });
    return details;
  }

  /// generic over the scalar: a dual slip rate carries the derivative out with the value
  template <typename S, common::RangeType Type>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      updateMu(const RateAndStateParameters<Cfg, Type>& parameters,
               std::uint32_t pointIndex,
               S localSlipRateMagnitude,
               const MuDetails<Type>& details) {
    return details.f0[pointIndex] +
           details.a[pointIndex] * localSlipRateMagnitude /
               (localSlipRateMagnitude + parameters.sr0) -
           details.c[pointIndex];
  }

  /// Keeps the state variable of the last sub-step for the next step, without resampling it.
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void resampleStateVar(FrictionLawContext<Cfg, Type>& ctx) {
    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->stateVariable[ctx.ltsFace][pointIndex] = ctx.stateVariableBuffer[pointIndex];
    });
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_SEVEREVELOCITYWEAKENINGLAW_H_
