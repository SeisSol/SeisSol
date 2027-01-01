// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_RATEANDSTATE_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_RATEANDSTATE_H_

#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/GpuImpl/BaseFrictionSolver.h"
#include "DynamicRupture/FrictionLaws/GpuImpl/FrictionSolverInterface.h"
#include "DynamicRupture/FrictionLaws/RateAndStateCommon.h"
#include "Memory/Descriptor/DynamicRupture.h"

#include <cmath>
#include <limits>

namespace seissol::dr::friction_law::gpu {
/**
 * General implementation of a rate and state solver
 * Methods are inherited via CRTP and must be implemented in the child class.
 */
template <typename Cfg, class Derived, class TPMethod>
class RateAndStateBase : public BaseFrictionSolver<Cfg, RateAndStateBase<Cfg, Derived, TPMethod>> {
  private:
  // only the CRTP subclass `Derived` constructs this base
  explicit RateAndStateBase(const FrictionLawParameters<Real<Cfg>>& drParameters)
      : BaseFrictionSolver<Cfg, RateAndStateBase<Cfg, Derived, TPMethod>>::BaseFrictionSolver(
            drParameters) {}
  friend Derived;

  public:
  using real = Real<Cfg>;

  // the slip rate of a sub-step is the one the friction solve finds at its time point
  static constexpr bool SlipRateAtIntervalEnds = false;

  /// whether the buffer of a step holds the change of the state variable since the start of the
  /// step instead of the state variable itself, see cpu::RateAndStateBase
  static constexpr bool BuffersStateChange = false;

  ~RateAndStateBase() override = default;

  static void copySpecificStorageDataToLocal(FrictionLawData<Cfg>* data,
                                             DynamicRupture::Layer& layerData) {

    constexpr auto Place = seissol::initializer::AllocationPlace::Device;

    data->a = layerData.var<LTSRateAndState::RsA>(Cfg(), Place);
    data->sl0 = layerData.var<LTSRateAndState::RsSl0>(Cfg(), Place);
    data->stateVariable = layerData.var<LTSRateAndState::StateVariable>(Cfg(), Place);
    data->f0 = layerData.var<LTSRateAndState::RsF0>(Cfg(), Place);
    data->muW = layerData.var<LTSRateAndState::RsMuW>(Cfg(), Place);
    data->b = layerData.var<LTSRateAndState::RsB>(Cfg(), Place);
    data->convergenceInner = layerData.var<LTSRateAndState::ConvergenceInner>(Cfg(), Place);
    data->convergenceOuter = layerData.var<LTSRateAndState::ConvergenceOuter>(Cfg(), Place);

    Derived::copySpecificStorageDataToLocal(data, layerData);
    TPMethod::copyStorageToLocal(data, layerData);
  }

  SEISSOL_DEVICE static void updateFrictionAndSlip(FrictionLawContext<Cfg>& __restrict ctx,
                                                   uint32_t timeIndex) {
    // compute initial slip rate and reference values
    Derived::calcInitialVariables(ctx);

    updateStateVariableIterative(ctx, timeIndex);

    TPMethod::finalizeFluidPressure(ctx, shearHeating(ctx), timeIndex);
    updateDirectionAndProjections(ctx);
    updateNormalStress(ctx);
    calcSlipRateAndTraction(ctx, timeIndex);
  }

  SEISSOL_DEVICE static void preHook(FrictionLawContext<Cfg>& __restrict ctx) {
    // copy state variable from last time step, unless its change is buffered: that is zero yet
    if constexpr (Derived::BuffersStateChange) {
      ctx.stateVariableBuffer = 0;
    } else {
      ctx.stateVariableBuffer = ctx.data->stateVariable[ctx.ltsFace][ctx.pointIndex];
    }
  }

  SEISSOL_DEVICE static void postHook(FrictionLawContext<Cfg>& __restrict ctx) {
    Derived::resampleStateVar(ctx);
  }

  /*
   * Compute shear stress magnitude, localSlipRate, effective normal stress, reference state
   * variable. Also sets slipRateMagnitude member to reference value.
   */
  SEISSOL_DEVICE static void calcInitialVariables(FrictionLawContext<Cfg>& __restrict ctx) {
    ctx.initialVariables.stateVarReference = ctx.stateVariableBuffer;
    if constexpr (Derived::BuffersStateChange) {
      ctx.initialVariables.stateVarReference +=
          ctx.data->stateVariable[ctx.ltsFace][ctx.pointIndex];
    }

    const real totalTraction1 = ctx.initialStress.traction1 + ctx.faultStresses.traction1;

    const real totalTraction2 = ctx.initialStress.traction2 + ctx.faultStresses.traction2;

    ctx.initialVariables.absoluteShearTraction = misc::magnitude(totalTraction1, totalTraction2);

    ctx.initialVariables.etaNormal =
        common::projectEtaNormal<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                      ctx.data->impedanceMatrices[ctx.ltsFace],
                                      totalTraction1,
                                      totalTraction2,
                                      ctx.initialVariables.absoluteShearTraction);

    // initial slip direction: the trial traction. For isotropy this stays exact.
    const real invAbsolute = misc::inverseMagnitude(ctx.initialVariables.absoluteShearTraction);
    ctx.initialVariables.slipDirection1 = totalTraction1 * invAbsolute;
    ctx.initialVariables.slipDirection2 = totalTraction2 * invAbsolute;

    auto localSlipRateMagnitude = misc::magnitude(ctx.data->slipRate1[ctx.ltsFace][ctx.pointIndex],
                                                  ctx.data->slipRate2[ctx.ltsFace][ctx.pointIndex]);

    localSlipRateMagnitude = std::max(rs::almostZero<real>(), localSlipRateMagnitude);
    ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex] = localSlipRateMagnitude;
    ctx.initialVariables.localSlipRate = localSlipRateMagnitude;

    // after the slip rate is set: updateNormalStress reads it (and etaNormal)
    updateNormalStress(ctx);
  }

  /**
   * Anisotropy: sweeps the slip direction, and with it every direction dependent projection of the
   * impedance. A no-op for isotropy, where the slip is exactly parallel to the trial traction.
   *
   * The exact condition is tau0 = (S I + V eta_ss) n with |n| = 1, see common::updateSlipDirection.
   * The strength belonging to the current slip rate is recovered as S = n^T tau0 - V * eta_proj,
   * so no additional friction law evaluation is needed. Riding along with the existing outer
   * fixed-point loop makes the sweep essentially free.
   *
   * @returns 1 / eta_proj for the (possibly updated) direction
   */
  SEISSOL_DEVICE static real
      updateDirectionAndProjections(FrictionLawContext<Cfg>& __restrict ctx) {
    const real totalTraction1 = ctx.initialStress.traction1 + ctx.faultStresses.traction1;

    const real totalTraction2 = ctx.initialStress.traction2 + ctx.faultStresses.traction2;

    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
      const auto [etaProj, unusedInv] =
          common::projectEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                  ctx.data->impedanceMatrices[ctx.ltsFace],
                                  ctx.initialVariables.slipDirection1,
                                  ctx.initialVariables.slipDirection2,
                                  static_cast<real>(1.0));

      const real slipRate = ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex];
      const real strength = ctx.initialVariables.absoluteShearTraction - slipRate * etaProj;

      const auto [n1, n2] =
          common::updateSlipDirection<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                           ctx.data->impedanceMatrices[ctx.ltsFace],
                                           strength,
                                           slipRate,
                                           totalTraction1,
                                           totalTraction2,
                                           misc::magnitude(totalTraction1, totalTraction2));

      ctx.initialVariables.slipDirection1 = n1;
      ctx.initialVariables.slipDirection2 = n2;
      ctx.initialVariables.absoluteShearTraction = n1 * totalTraction1 + n2 * totalTraction2;
      ctx.initialVariables.etaNormal =
          common::projectEtaNormal<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                        ctx.data->impedanceMatrices[ctx.ltsFace],
                                        n1,
                                        n2,
                                        static_cast<real>(1.0));

      const auto [unusedNewEta, newInvEta] =
          common::projectEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                  ctx.data->impedanceMatrices[ctx.ltsFace],
                                  n1,
                                  n2,
                                  static_cast<real>(1.0));
      return newInvEta;
    } else {
      const auto [unusedEta, invEta] =
          common::projectEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                  ctx.data->impedanceMatrices[ctx.ltsFace],
                                  totalTraction1,
                                  totalTraction2,
                                  ctx.initialVariables.absoluteShearTraction);
      return invEta;
    }
  }

  SEISSOL_DEVICE static void updateStateVariableIterative(FrictionLawContext<Cfg>& __restrict ctx,
                                                          uint32_t timeIndex) {
    static_assert(Derived::FoldsStateVariable || !Derived::BuffersStateChange,
                  "a change has to be added to the buffer once per sub-step, not per iteration");

    bool hasConvergedOuter = false;
    bool hasConvergedInner = true;

    // The pressurization of this step is affine in the shear heating, so one walk over the
    // wavenumber grid covers every iteration below. They need no pressure of their own: the inner
    // solve takes the one that the shear heating at its trial slip rate leaves.
    TPMethod::prepareFluidPressure(ctx, timeIndex);

    for (uint32_t j = 0; j < ctx.data->drParameters.rsNumberStateVariableUpdates; j++) {

      const auto dt{ctx.args->deltaT[timeIndex]};
      if constexpr (!Derived::FoldsStateVariable) {
        Derived::updateStateVariable(ctx, dt);
      }
      const real invEta = updateDirectionAndProjections(ctx);

      const auto localStateVariable = ctx.stateVariableBuffer;
      const auto normalStressStick = ctx.initialVariables.normalStressStick;
      const auto absoluteShearStress = ctx.initialVariables.absoluteShearTraction;
      const auto localSlipRateMagnitude = ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex];

      real slipRateTest{0};
      real exportMu{0};

      const bool hasConvergedLocal =
          RateAndStateBase::invertSlipRateIterative(ctx,
                                                    slipRateTest,
                                                    localStateVariable,
                                                    normalStressStick,
                                                    ctx.initialVariables.etaNormal,
                                                    absoluteShearStress,
                                                    localSlipRateMagnitude,
                                                    dt,
                                                    invEta,
                                                    exportMu);

      hasConvergedInner &= hasConvergedLocal;

      ctx.initialVariables.localSlipRate = (localSlipRateMagnitude + slipRateTest) / 2;
      ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex] = slipRateTest;
      ctx.data->mu[ctx.ltsFace][ctx.pointIndex] = exportMu;

      // Relative, like the criterion of the inner solve: the slip rates this loop walks through
      // span twenty decades, and a fixed step in m/s is a different demand at every one of them --
      // no requirement at all where a point creeps, and more precision than the inner solve
      // resolves where it slips fast. The tolerance is raised to a few ulp, since no nonzero
      // relative step is smaller.
      const auto stateTolerance =
          std::max(static_cast<real>(ctx.data->drParameters.rsStateTolerance),
                   static_cast<real>(4.0) * std::numeric_limits<real>::epsilon());
      hasConvergedOuter = std::abs(localSlipRateMagnitude - slipRateTest) <=
                          stateTolerance * std::abs(slipRateTest);

      // exit early and prevent thread/load data divergence
      deviceWarpBarrier(ctx);
      if (deviceWarpAll(ctx, hasConvergedOuter)) {
        break;
      }
    }
    deviceBarrier(ctx);
    ctx.data->convergenceOuter[ctx.ltsFace][ctx.pointIndex] &= hasConvergedOuter;
    ctx.data->convergenceInner[ctx.ltsFace][ctx.pointIndex] &= hasConvergedInner;
  }

  SEISSOL_DEVICE static void calcSlipRateAndTraction(FrictionLawContext<Cfg>& __restrict ctx,
                                                     uint32_t timeIndex) {
    const auto deltaTime{ctx.args->deltaT[timeIndex]};

    Derived::updateStateVariable(ctx, deltaTime);

    const auto localStateVariable = ctx.stateVariableBuffer;
    const auto slipRateMagnitude = ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex];

    // the only mu calculation left, outside of the fixed-point loop
    real mu{};
    if constexpr (Derived::FoldsStateVariable) {
      mu = Derived::updateMuFolded(ctx, slipRateMagnitude, deltaTime);
    } else {
      const auto details = Derived::getMuDetails(ctx, localStateVariable);
      mu = Derived::updateMu(ctx, slipRateMagnitude, details);
    }

    ctx.data->mu[ctx.ltsFace][ctx.pointIndex] = mu;

    const real strength = -mu * ctx.initialVariables.normalStress;

    const auto savedTraction1 = ctx.faultStresses.traction1;
    const auto savedTraction2 = ctx.faultStresses.traction2;

    // Compute slip
    ctx.data->accumulatedSlipMagnitude[ctx.ltsFace][ctx.pointIndex] +=
        slipRateMagnitude * deltaTime;

    // the direction along which the slip rate is decomposed; scaled such that dividing by
    // `divisor` yields the unit slip direction. For isotropy slipDirection is the normalized trial
    // traction and absoluteShearTraction its magnitude, so this is the previous expression.
    const real dirTraction1 =
        ctx.initialVariables.slipDirection1 * ctx.initialVariables.absoluteShearTraction;
    const real dirTraction2 =
        ctx.initialVariables.slipDirection2 * ctx.initialVariables.absoluteShearTraction;

    const auto [etaS, _] = common::projectEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                                   ctx.data->impedanceMatrices[ctx.ltsFace],
                                                   ctx.initialVariables.slipDirection1,
                                                   ctx.initialVariables.slipDirection2,
                                                   static_cast<real>(1.0));

    // Update slip rate
    const auto divisor = strength + etaS * slipRateMagnitude;
    const auto slipRate1 = slipRateMagnitude * dirTraction1 / divisor;
    const auto slipRate2 = slipRateMagnitude * dirTraction2 / divisor;

    const auto [tU1, tU2] = common::matmulEta<Cfg>(ctx.data->impAndEta[ctx.ltsFace],
                                                   ctx.data->impedanceMatrices[ctx.ltsFace],
                                                   slipRate1,
                                                   slipRate2);

    // calculate traction
    const auto traction1 = savedTraction1 - tU1;
    const auto traction2 = savedTraction2 - tU2;

    // Save traction for flux computation
    ctx.data->traction1[ctx.ltsFace][ctx.pointIndex] = traction1;
    ctx.data->traction2[ctx.ltsFace][ctx.pointIndex] = traction2;

    // update directional slip
    ctx.data->slip1[ctx.ltsFace][ctx.pointIndex] += slipRate1 * deltaTime;
    ctx.data->slip2[ctx.ltsFace][ctx.pointIndex] += slipRate2 * deltaTime;

    // update traction
    // note that the normal stress written here is the *dynamic* normal traction, i.e. in the same
    // space as faultStresses/qInterpolated -- not the effective normal stress used for the friction
    // strength above (which additionally carries the initial stress, the initial pressure, thermal
    // pressurization and the min(., 0) clamp).
    ctx.tractionResults.normalStress =
        ctx.faultStresses.normalStress - slipRateMagnitude * ctx.initialVariables.etaNormal;
    ctx.tractionResults.traction1 = traction1;
    ctx.tractionResults.traction2 = traction2;

    // update slip rate
    ctx.data->slipRate1[ctx.ltsFace][ctx.pointIndex] = slipRate1;
    ctx.data->slipRate2[ctx.ltsFace][ctx.pointIndex] = slipRate2;
  }

  //! the friction coefficient, whose falling to the weakened one is the dynamic stress time
  SEISSOL_DEVICE static real dynamicStressQuantity(FrictionLawContext<Cfg>& __restrict ctx) {
    return ctx.data->mu[ctx.ltsFace][ctx.pointIndex];
  }

  /*
   * output time when the friction coefficient has fallen to the weakened one after the rupture
   * arrived, interpolated between the time points of the previous and the current evaluation (see
   * common::crossingTime), and not before the rupture time
   */
  SEISSOL_DEVICE static void saveDynamicStressOutput(FrictionLawContext<Cfg>& __restrict ctx,
                                                     real previousMu,
                                                     const common::SubStepTimes<Cfg>& times) {
    const auto muW{ctx.data->muW[ctx.ltsFace][ctx.pointIndex]};
    const auto rsF0{ctx.data->f0[ctx.ltsFace][ctx.pointIndex]};
    const real threshold = muW + static_cast<real>(0.05) * (rsF0 - muW);
    const real mu = ctx.data->mu[ctx.ltsFace][ctx.pointIndex];

    const auto localRuptureTime = ctx.data->ruptureTime[ctx.ltsFace][ctx.pointIndex];
    if (localRuptureTime > static_cast<real>(0.0) && localRuptureTime <= times.point &&
        ctx.data->dynStressTimePending[ctx.ltsFace][ctx.pointIndex] && mu <= threshold) {
      ctx.data->dynStressTime[ctx.ltsFace][ctx.pointIndex] = std::max(
          localRuptureTime,
          common::crossingTime<Cfg>(previousMu, mu, threshold, times.previousPoint, times.point));
      ctx.data->dynStressTimePending[ctx.ltsFace][ctx.pointIndex] = false;
    }
  }

  /// tau * V, the shear heating of this step at the slip rate that the solve has found: under the
  /// normal stress that this heating leaves, as in the solve.
  SEISSOL_DEVICE static real shearHeating(FrictionLawContext<Cfg>& __restrict ctx) {
    const real slipRate = ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex];
    const real mu = ctx.data->mu[ctx.ltsFace][ctx.pointIndex];
    return -mu *
           normalStressAt(ctx,
                          ctx.initialVariables.normalStressStick,
                          ctx.initialVariables.etaNormal,
                          slipRate,
                          mu) *
           slipRate;
  }

  /// The effective normal stress at the slip rate `slipRate` with the friction coefficient `mu`,
  /// with the pressure of the shear heating of this step.
  template <typename S>
  SEISSOL_DEVICE static S normalStressAt(FrictionLawContext<Cfg>& __restrict ctx,
                                         real normalStressStick,
                                         real etaNormal,
                                         S slipRate,
                                         S mu) {
    return rs::effectiveNormalStress(
        stickAt(normalStressStick, etaNormal, TPMethod::fluidPressureOffset(ctx), slipRate),
        TPMethod::fluidPressureSlope(ctx),
        slipRate,
        mu);
  }

  /**
   * The normal stress a trial slip rate belongs to, before the pressurization of this step: the
   * stick, less the pore pressure the step reaches without shear heating (pressureOffset), and less
   * the normal traction the slip moves through the anisotropic coupling, which vanishes for every
   * other material. rs::effectiveNormalStress adds the pressurization by the shear heating of the
   * trial slip rate. The effective normal stress of updateNormalStress is no stick here: it already
   * holds the pressure of a shear heating.
   */
  template <typename S>
  SEISSOL_DEVICE static S
      stickAt(real normalStressStick, real etaNormal, real pressureOffset, S slipRate) {
    return S(normalStressStick - pressureOffset) - slipRate * S(etaNormal);
  }

  /// the coefficients of mu precomputed from a frozen state variable; empty for a law that folds
  /// its state variable into the residual, as there is no frozen one to precompute them from
  /// (deduced, as the law is incomplete where its base is)
  SEISSOL_DEVICE static auto frozenMuDetails(FrictionLawContext<Cfg>& __restrict ctx,
                                             real localStateVariable) {
    if constexpr (!Derived::FoldsStateVariable) {
      return Derived::getMuDetails(ctx, localStateVariable);
    } else {
      return typename Derived::MuDetails{};
    }
  }

  SEISSOL_DEVICE static bool invertSlipRateIterative(FrictionLawContext<Cfg>& __restrict ctx,
                                                     real& slipRateTest,
                                                     real localStateVariable,
                                                     real normalStressStick,
                                                     real etaNormal,
                                                     real absoluteShearStress,
                                                     real slipRateMagnitude,
                                                     real timeIncrement,
                                                     real invEtaS,
                                                     real& exportMu) {
    // Solve  g(V) = -invEtaS * (|sigma(V)| * mu(V) - tau) - V = 0   for V = slipRateTest,
    // with sigma following the slip rate through the anisotropic normal coupling. The bracket is
    // closed-form and survives that coupling: it only needs mu(0) = 0, mu >= 0, |sigma| >= 0
    // (no search, endpoints not evaluated):
    //   g(0+)          = invEtaS * tau             > 0
    //   g(tau*invEtaS) = -invEtaS*|sigma(.)|*mu(.) <= 0
    // The root need not be unique, and for a law that folds its state variable it usually is not:
    // the state weakens with the slip rate, so d(mu)/dV changes sign once it travels inside the
    // residual -- around a metre per second for the fast law -- and dG rises towards zero with it.
    // The coupling weakens dG further (cf. below). Bisection converges to a root in the bracket
    // either way, so the solver does not rest on uniqueness, but which root it reaches is decided
    // by where it starts: hence the warm start below matters for more than speed.
    // rtsafe: Newton while it stays in the bracket and outruns bisection, else bisect.
    // The bracket is non-increasing and loses half of its decades on every fallback => the
    // iterate settles and termination is relative in V-space (|dV| < xacc * V), with two floors
    // that keep the test reachable in finite precision: xacc clamped to a few ulp, and a residual
    // that has sunk into the rounding noise of its own evaluation.

    // Where the law can state its state variable as a function of the slip rate, the residual
    // evaluates it at the trial slip rate rather than at one the outer fixed point supplies, and
    // the coefficients that would be precomputed from a frozen state have no meaning here.
    const auto details = frozenMuDetails(ctx, localStateVariable);
    const real tau = absoluteShearStress;

    real xLow = friction_law::rs::almostZero<real>();
    real xHigh = std::max(xLow, tau * invEtaS); // tau~0 => collapses to ~0, root ~0
    real x = std::min(std::max(slipRateMagnitude, xLow), xHigh); // warm start, clamped
    real dx = xHigh - xLow;                                      // becomes dxOld on first iteration

    // Number of roundings that enter one residual evaluation; used to size both floors below.
    constexpr real NoiseFactor = 4;
    constexpr real Eps = std::numeric_limits<real>::epsilon();

    // rsSlipRateTolerance is a RELATIVE step tolerance. A nonzero step is at least one ulp of the
    // iterate, so a tolerance below Eps cannot be met at all and would leave the exact-fixed-point
    // guard as the only way out. Clamp it to a few ulp.
    const real xacc =
        std::max(static_cast<real>(ctx.data->drParameters.rsSlipRateTolerance), NoiseFactor * Eps);

    real muF{0};
    bool converged = false;

    // A point that carries no normal stress at the free-slip limit has its root exactly there:
    // |sigma| vanishes, g is the line tau * invEtaS - V, and g(xHigh) = 0. That is worth taking
    // directly, because it is the one root rtsafe cannot approach: a root on the bracket boundary
    // leaves the Newton step the same size as the previous one, so the guard falls back to
    // bisection on every iteration and the solve spends its whole budget halving.
    if (stickAt(normalStressStick, etaNormal, TPMethod::fluidPressureOffset(ctx), xHigh) >=
        static_cast<real>(0.0)) {
      x = xHigh;
      converged = true;
    }

    for (uint32_t i = 0; i < ctx.data->drParameters.rsMaxNumberSlipRateUpdates; i++) {
      const bool active = !converged;

      // >>> precision knob: evaluate muF/g/dG in double (promote sigma, tau, x) to drop the
      //     noise floor AND make the sign below exact. Needs a double mu() evaluation.
      // one pass through mu() yields the value and its derivative; the friction law is written
      // once and instantiated for a dual number here
      const Dual<real> trial(x, static_cast<real>(1.0));
      Dual<real> mu{};
      if constexpr (Derived::FoldsStateVariable) {
        mu = Derived::updateMuFolded(ctx, trial, timeIncrement);
      } else {
        mu = Derived::updateMu(ctx, trial, details);
      }
      muF = mu.value;
      const real dMuF = mu.derivative;
      // sigma follows the trial slip rate, so it is evaluated at x rather than taken frozen: that
      // moves the normal coupling and the pressurization out of the outer fixed point and into
      // this Newton. The dual carries d|sigma|/dV of the whole composition, including the part
      // that reaches through mu.
      const auto absSigmaDual = abs(normalStressAt(ctx, normalStressStick, etaNormal, trial, mu));
      const real absSigma = absSigmaDual.value;
      const real dAbsSigma = absSigmaDual.derivative;
      const real g = -invEtaS * (absSigma * muF - tau) - x;
      const real dGFrozen = -invEtaS * (absSigma * dMuF) - static_cast<real>(1);
      const real dGCoupled = -invEtaS * (absSigma * dMuF + dAbsSigma * muF) - static_cast<real>(1);
      // A fault that loses normal stress as it slips (etaNormal < 0) is the only case in which the
      // coupling can weaken g. It stays strictly decreasing as long as
      // |etaNormal| * mu < eta_proj + |sigma| * mu', which is NOT a comfortable margin: a locked
      // point at |etaNormal| = eta_proj already peaks at dGCoupled = -0.06 over the bracket and
      // turns positive slightly above that ratio, a slipping one holds out to roughly three times
      // eta_proj. Positive definiteness bounds the ratio by sqrt(eta_nn / eta_proj), so a strongly
      // anisotropic material lands close to the edge. Past it g has several roots in the bracket
      // and the solve returns one of them, which is why the bracket rather than the derivative
      // carries the robustness. dGFrozen is negative by construction, which keeps the Newton step
      // pointing into the bracket.
      const real dG = (dGCoupled < static_cast<real>(0)) ? dGCoupled : dGFrozen;

      // |sigma| * mu and tau cancel at the root, so the rounding error of g does not shrink with
      // the iterate: it stays at Eps times the magnitude of the two cancelling terms. Below that
      // level the sign of g -- and with it the bracket update -- carries no information.
      const real gNoise = NoiseFactor * Eps * invEtaS * (absSigma * muF + tau);

      // maintain the straddling bracket from sign(g) (g decreasing):
      //   g > 0 => root at larger  V => raise lower bound
      //   g < 0 => root at smaller V => lower upper bound
      const bool gPos = g > static_cast<real>(0);
      xLow = (active && gPos) ? x : xLow;
      xHigh = (active && !gPos) ? x : xHigh;

      const real dxOld = dx;
      // Which variable the residual is closer to linear in is written in dG itself: it carries
      // the strength term and the -1 of the radiation damping. Where the strength term wins, mu
      // is in its logarithmic branch and g is nearly linear in log V; where the damping wins, g
      // is nearly linear in V. The two are equal at dG = -2.
      //
      // The log step is Newton on h(u) = g(exp(u)), h'(u) = dG * V, hence multiplicative. The
      // clamp keeps exp() inside the range before the bracket test gets to reject the step, and a
      // multiplicative step cannot leave the positive axis.
      real xNewton{};
      if (dG < static_cast<real>(-2.0)) {
        const real du =
            std::min(std::max(-g / (dG * x), static_cast<real>(-60.0)), static_cast<real>(60.0));
        xNewton = x * std::exp(du);
      } else {
        xNewton = x - g / dG;
      }
      // Bisect geometrically. The bracket spans the whole admissible range of slip rates, from
      // almostZero() up to the free-slip limit tau/eta_s, so its arithmetic midpoint sits many
      // orders of magnitude above the root of a locked or creeping point, and a fallback would
      // then need one halving per factor of two to walk back down. The geometric midpoint halves
      // the number of decades instead, which is the scale the root lives on. The two square roots
      // keep the product from underflowing for the smallest brackets.
      const real xBisect = std::sqrt(xLow) * std::sqrt(xHigh);

      // bisect if Newton leaves the bracket or does not outrun bisection
      const bool useBisect = (xNewton <= xLow) || (xNewton >= xHigh) ||
                             (std::abs(static_cast<real>(2) * g) > std::abs(dxOld * dG));
      const real xUpdated = useBisect ? xBisect : xNewton;
      dx = xUpdated - x;

      // V-space convergence, residual-noise floor, and the no-representable-change guard
      // => cannot livelock
      const bool nowConverged =
          (std::abs(dx) < xacc * std::abs(x)) || (std::abs(g) <= gNoise) || (xUpdated == x);

      // advance active, not-yet-converged lanes; freeze at the converged point so that
      // slipRateTest and exportMu are the mu-consistent pair at that point
      converged |= nowConverged;
      x = converged ? x : xUpdated;

      deviceWarpBarrier(ctx);
      if (deviceWarpAll(ctx, converged)) {
        break;
      }
    }

    slipRateTest = x;
    if constexpr (Derived::FoldsStateVariable) {
      exportMu = Derived::updateMuFolded(ctx, x, timeIncrement);
    } else {
      exportMu = Derived::updateMu(ctx, x, details);
    }
    return converged;
  }

  /**
   * Effective normal stress, including the anisotropic normal/shear coupling.
   *
   * With the 3x3 impedance eta, shear slip changes the fault-normal traction:
   *   sigma(V) = sigma_stick - V * etaNormal,   etaNormal = (eta * n)_n
   * For every isotropic material etaNormal is zero and this reduces to the previous formula.
   *
   * The slip rate is taken from slipRateMagnitude, i.e. from the previous time step or, after the
   * solve, from this one, and so is the pressure of the pore fluid. normalStressStick keeps the
   * part that does not depend on them, so that the Newton solve can follow sigma(V) itself.
   */
  SEISSOL_DEVICE static void updateNormalStress(FrictionLawContext<Cfg>& __restrict ctx) {
    // the stick keeps what does not follow this step's shear heating; the pressurization enters
    // where sigma is formed, so that the solve can resolve it instead of lagging it
    ctx.initialVariables.normalStressStick =
        ctx.faultStresses.normalStress + ctx.initialStress.normalStress +
        ctx.faultStresses.fluidPressure + ctx.initialStress.fluidPressure;
    ctx.initialVariables.normalStress =
        std::min(static_cast<real>(0.0),
                 ctx.initialVariables.normalStressStick - TPMethod::getFluidPressure(ctx) -
                     ctx.data->slipRateMagnitude[ctx.ltsFace][ctx.pointIndex] *
                         ctx.initialVariables.etaNormal);
  }
};

} // namespace seissol::dr::friction_law::gpu

#endif // SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_GPUIMPL_RATEANDSTATE_H_
