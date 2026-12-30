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
#include "Features/DynamicRupture/Physics/Dual.h"
#include "Features/DynamicRupture/Physics/RateAndStateCommon.h"
#include "Features/DynamicRupture/Physics/SteadyStateFriction.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawContext.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionLawData.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolverCommon.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/NormalStress.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/RateAndState.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <cstdint>

namespace seissol::dr::friction_law {

/// Rate-and-state friction with fast velocity weakening, once for the host and the device: while
/// the fault slips, the state variable (without a unit) approaches its steady state, in which the
/// friction coefficient falls towards muW above the slip rate srW. `PorePressureT` computes the
/// pressure of the pore fluid (NoPorePressure, ThermalPressurization), and `StrengthT` says how
/// the strength follows the normal stress and the friction (ImmediateNormalStress,
/// RegularizedNormalStress, ViscousFlow). Where `PorePressureT` knows the temperature of the shear
/// zone, srW falls with it, if the parameters say so (rs::FlashTemperature).
template <typename Cfg, typename PorePressureT, typename StrengthT = ImmediateNormalStress<Cfg>>
class FastVelocityWeakeningLaw
    : public RateAndState<Cfg,
                          FastVelocityWeakeningLaw<Cfg, PorePressureT, StrengthT>,
                          PorePressureT,
                          StrengthT> {
  public:
  using real = Real<Cfg>;

  /// Points `data` at the variables of the layer that only this law has.
  static void copyLawStorageToLocal(FrictionLawData<Cfg>* data,
                                    DynamicRupture::Layer& layerData,
                                    seissol::initializer::AllocationPlace place) {
    data->srW = layerData.var<LTSRateAndStateFastVelocityWeakening::RsSrW>(Cfg(), place);
  }

  /// also the weakened friction coefficient, the slip rate where the fault weakens and the exponent
  /// with which it does so
  struct Parameters : public RateAndStateParameters<Cfg> {
    const real* __restrict muW;
    const real* __restrict srW;
    real weakeningExponent;
    rs::FlashTemperature<real> flashTemperature;

    template <common::RangeType Type>
    SEISSOL_HOSTDEVICE explicit Parameters(const FrictionLawContext<Cfg, Type>& ctx)
        : RateAndStateParameters<Cfg>(ctx), muW(ctx.data->muW[ctx.ltsFace]),
          srW(ctx.data->srW[ctx.ltsFace]),
          weakeningExponent(ctx.data->drParameters.weakeningExponent),
          flashTemperature{.initial = ctx.data->drParameters.initialTemperature,
                           .inverseRange = ctx.data->drParameters.inverseFlashRange} {}
  };

  /// the precision the state variable of this law is stated in
  using StateScalar = real;

  /// the state variable is a closed-form function of the slip rate, so the inversion can carry it
  /// inside its own iteration instead of relaying it through a fixed point
  static constexpr bool FoldsStateVariable = true;

  /// the state variable of this law is about as large as a friction coefficient at all times
  static constexpr bool BuffersStateChange = true;

  /// for the slip rate where the fault weakens
  static constexpr bool TakesTemperature = PorePressureT::HasTemperature;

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
   * @param temperature the temperature of the shear zone, if the law takes it (TakesTemperature)
   * @return \f$ \Psi(t) - \Psi_0 \f$
   */
  /// generic over the scalar the slip rate arrives in, so that the inversion can differentiate
  /// the state variable by the very slip rate it is solving for
  template <typename S, typename... TemperatureT>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      stateVariableChange(const Parameters& parameters,
                          std::uint32_t pointIndex,
                          real stateVarReference,
                          real timeIncrement,
                          S localSlipRate,
                          TemperatureT... temperature) {
    using vmath::expm1;
    const real localA = parameters.a[pointIndex];
    const real localSl0 = parameters.sl0[pointIndex];

    const rs::FlashHeatingCurve<real> steadyStateFriction{.a = localA,
                                                          .b = parameters.b[pointIndex],
                                                          .sr0 = parameters.sr0,
                                                          .f0 = parameters.f0[pointIndex],
                                                          .srW = parameters.srW[pointIndex],
                                                          .muW = parameters.muW[pointIndex],
                                                          .exponent = parameters.weakeningExponent};
    const S steadyStateFrictionCoefficient =
        frictionOf(steadyStateFriction, parameters, localSlipRate, temperature...);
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

  /// the state variable after the time increment, with the arguments of stateVariableChange
  template <typename S, typename... TemperatureT>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S stateVariableAt(const Parameters& parameters,
                                                                    std::uint32_t pointIndex,
                                                                    real stateVarReference,
                                                                    real timeIncrement,
                                                                    S localSlipRate,
                                                                    TemperatureT... temperature) {
    return stateVarReference + stateVariableChange(parameters,
                                                   pointIndex,
                                                   stateVarReference,
                                                   timeIncrement,
                                                   localSlipRate,
                                                   temperature...);
  }

  /// The friction coefficient at a slip rate, with the state variable evaluated at that very slip
  /// rate. Both dependencies travel through the scalar, so a dual number comes back carrying
  /// d(mu)/dV of the composition; so does the temperature, if the law takes it.
  template <typename S, typename... TemperatureT>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S updateMuFolded(const Parameters& parameters,
                                                                   std::uint32_t pointIndex,
                                                                   S slipRate,
                                                                   real stateVarReference,
                                                                   real timeIncrement,
                                                                   TemperatureT... temperature) {
    const auto stateVariable = stateVariableAt(parameters,
                                               pointIndex,
                                               stateVarReference,
                                               timeIncrement,
                                               dualCast<StateScalar>(slipRate),
                                               temperature...);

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
  SEISSOL_HOSTDEVICE static MuDetails<Type> getMuDetails(const FrictionLawContext<Cfg, Type>& ctx,
                                                         const Parameters& parameters) {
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
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S updateMu(const Parameters& /*parameters*/,
                                                             std::uint32_t pointIndex,
                                                             S localSlipRateMagnitude,
                                                             const MuDetails<Type>& details) {
    const S lx = details.cLin[pointIndex] * localSlipRateMagnitude;
    return details.a[pointIndex] *
           rs::arsinhexp(lx, details.cExpLog[pointIndex], details.cExp[pointIndex]);
  }

  /**
   * Resample the change of the state variable over the step, so that the state variable lies in the
   * same polynomial space as the degrees of freedom (see resample), and add it; or add it as it is
   * with stateresampling = 'none'.
   */
  template <common::RangeType Type>
  SEISSOL_HOSTDEVICE static void resampleStateVar(FrictionLawContext<Cfg, Type>& ctx) {
    const auto ltsFace = ctx.ltsFace;
    if (!ctx.data->drParameters.resampleState) {
      forEachPoint(ctx, [&](std::uint32_t pointIndex) {
        ctx.data->stateVariable[ltsFace][pointIndex] += ctx.stateVariableBuffer[pointIndex];
      });
      return;
    }

    alignas(pointAlignment<Cfg, Type>()) PointValues<Cfg, Type> resampledDeltaStateVar{};
    resample(ctx, ctx.stateVariableBuffer, resampledDeltaStateVar);

    forEachPoint(ctx, [&](std::uint32_t pointIndex) {
      ctx.data->stateVariable[ltsFace][pointIndex] += resampledDeltaStateVar[pointIndex];
    });
  }

  private:
  /// the friction coefficient of the steady state `curve` at the slip rate `slipRate` (m/s)
  template <typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S frictionOf(
      const rs::FlashHeatingCurve<real>& curve, const Parameters& /*parameters*/, S slipRate) {
    static_assert(!TakesTemperature, "the law needs the temperature of the shear zone");
    return curve(slipRate);
  }

  /// the same with the shear zone at the temperature `temperature` (K)
  template <typename S>
  SEISSOL_HOSTDEVICE SEISSOL_ALWAYS_INLINE static S
      frictionOf(const rs::FlashHeatingCurve<real>& curve,
                 const Parameters& parameters,
                 S slipRate,
                 S temperature) {
    return curve.at(slipRate,
                    parameters.flashTemperature.weakeningSlipRate(curve.srW, temperature));
  }
};

} // namespace seissol::dr::friction_law

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SOLVER_FRICTIONLAWS_FASTVELOCITYWEAKENINGLAW_H_
