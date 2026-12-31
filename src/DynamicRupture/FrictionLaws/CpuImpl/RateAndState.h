// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_CPUIMPL_RATEANDSTATE_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_CPUIMPL_RATEANDSTATE_H_

#include "BaseFrictionLaw.h"
#include "Common/Real.h"
#include "DynamicRupture/FrictionLaws/RateAndStateCommon.h"
#include "Memory/Descriptor/DynamicRupture.h"

#include <cmath>
#include <limits>

#ifdef __INTEL_LLVM_COMPILER
#if __INTEL_LLVM_COMPILER >= 20250000
#define SEISSOL_INTEL_SIMD_EXCEPTION
// icpx 2026.0 still crashes in its vectorizer (vplan-vec) in single precision, on the strength
// and slip rate loop of calcSlipRateAndTraction and on the loops of invertSlipRateIterative; they
// stay scalar for it in either precision. Re-check with newer releases.
#if __INTEL_LLVM_COMPILER < 20260100
#define SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
#endif
#endif
#endif // __INTEL_LLVM_COMPILER

namespace seissol::dr::friction_law::cpu {
/**
 * General implementation of a rate and state solver
 * Methods are inherited via CRTP and must be implemented in the child class.
 */
template <typename Cfg, class Derived, class TPMethod>
class RateAndStateBase : public BaseFrictionLaw<Cfg, RateAndStateBase<Cfg, Derived, TPMethod>> {
  private:
  // only the CRTP subclass `Derived` constructs this base
  explicit RateAndStateBase(const FrictionLawParameters<Real<Cfg>>& drParameters)
      : BaseFrictionLaw<Cfg, RateAndStateBase<Cfg, Derived, TPMethod>>::BaseFrictionLaw(
            drParameters),
        tpMethod_(TPMethod(drParameters)) {}
  friend Derived;

  public:
  using real = Real<Cfg>;

  // the slip rate of a sub-step is the one the friction solve finds at its time point
  static constexpr bool SlipRateAtIntervalEnds = false;

  /// Whether the buffer of a step holds the change of the state variable since the start of the
  /// step, to be added to it once at the end, instead of the state variable itself. The changes
  /// over the sub-steps are small against the state variable, and every addition to it cuts off
  /// what lies below its last digit, which single precision notices. It takes a law whose state
  /// variable stays of the same magnitude over a step: where it falls by decades, the change would
  /// keep the rounding error of the state variable that the step started from.
  static constexpr bool BuffersStateChange = false;

  void updateFrictionAndSlip(const FaultStresses<Cfg, Executor::Host>& faultStresses,
                             const FaultStresses<Cfg, Executor::Host>& initialStress,
                             TractionResults<Cfg, Executor::Host>& tractionResults,
                             std::array<real, misc::NumPaddedPoints<Cfg>>& stateVariableBuffer,
                             std::array<real, misc::NumPaddedPoints<Cfg>>& /*strengthBuffer*/,
                             std::size_t ltsFace,
                             uint32_t timeIndex) {
    bool hasConverged = false;

    // compute initial slip rate and reference values
    auto initialVariables = static_cast<Derived*>(this)->calcInitialVariables(
        faultStresses, initialStress, stateVariableBuffer, ltsFace);
    // these three are direction dependent and are swept along with the state variable below
    auto absoluteShearStress = std::move(initialVariables.absoluteShearTraction);
    auto etaInv = std::move(initialVariables.etaInv);
    auto etaNormal = std::move(initialVariables.etaNormal);
    auto slipDirection1 = std::move(initialVariables.slipDirection1);
    auto slipDirection2 = std::move(initialVariables.slipDirection2);
    auto localSlipRate = std::move(initialVariables.localSlipRate);
    auto normalStress = std::move(initialVariables.normalStress);
    auto normalStressStick = std::move(initialVariables.normalStressStick);
    const auto stateVarReference = std::move(initialVariables.stateVarReference);
    // the pressurization of this step of this face; local, as the threads share tpMethod_
    typename TPMethod::StepCoefficients tpStep{};
    // compute slip rates by solving non-linear system of equations
    this->updateStateVariableIterative(hasConverged,
                                       stateVarReference,
                                       localSlipRate,
                                       stateVariableBuffer,
                                       normalStressStick,
                                       absoluteShearStress,
                                       faultStresses,
                                       initialStress,
                                       etaInv,
                                       etaNormal,
                                       slipDirection1,
                                       slipDirection2,
                                       tpStep,
                                       timeIndex,
                                       ltsFace);

    // compute final thermal pressure and normalStress
    tpMethod_.finalizeFluidPressure(shearHeating(normalStressStick, etaNormal, tpStep, ltsFace),
                                    this->deltaT_[timeIndex],
                                    ltsFace,
                                    tpStep);
    updateDirectionAndProjections(slipDirection1,
                                  slipDirection2,
                                  absoluteShearStress,
                                  etaInv,
                                  etaNormal,
                                  faultStresses,
                                  initialStress,
                                  ltsFace);
    updateNormalStress(
        normalStress, normalStressStick, faultStresses, initialStress, etaNormal, ltsFace);
    // compute final slip rates and traction from average of the iterative solution and initial
    // guess
    this->calcSlipRateAndTraction(stateVarReference,
                                  localSlipRate,
                                  stateVariableBuffer,
                                  normalStress,
                                  absoluteShearStress,
                                  faultStresses,
                                  tractionResults,
                                  etaNormal,
                                  slipDirection1,
                                  slipDirection2,
                                  timeIndex,
                                  ltsFace);
  }

  void preHook(std::array<real, misc::NumPaddedPoints<Cfg>>& stateVariableBuffer,
               std::size_t ltsFace) {
    // copy state variable from last time step, unless its change is buffered: that is zero yet
    if constexpr (Derived::BuffersStateChange) {
      stateVariableBuffer.fill(0);
    } else {
#pragma omp simd
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
        stateVariableBuffer[pointIndex] = this->stateVariable_[ltsFace][pointIndex];
      }
    }
  }

  void postHook(std::array<real, misc::NumPaddedPoints<Cfg>>& stateVariableBuffer,
                std::size_t ltsFace) {
    static_cast<Derived*>(this)->resampleStateVar(stateVariableBuffer, ltsFace);
  }

  void copyStorageToLocal(DynamicRupture::Layer& layerData) {
    a_ = layerData.var<LTSRateAndState::RsA>(Cfg());
    sl0_ = layerData.var<LTSRateAndState::RsSl0>(Cfg());
    f0_ = layerData.var<LTSRateAndState::RsF0>(Cfg());
    muW_ = layerData.var<LTSRateAndState::RsMuW>(Cfg());
    b_ = layerData.var<LTSRateAndState::RsB>(Cfg());
    convergenceInner_ = layerData.var<LTSRateAndState::ConvergenceInner>(Cfg());
    convergenceOuter_ = layerData.var<LTSRateAndState::ConvergenceOuter>(Cfg());
    stateVariable_ = layerData.var<LTSRateAndState::StateVariable>(Cfg());
    static_cast<Derived*>(this)->copyStorageToLocal(layerData);
    tpMethod_.copyStorageToLocal(layerData);
  }

  /**
   * Contains all the variables, which are to be computed initially in each timestep.
   */
  struct InitialVariables {
    std::array<real, misc::NumPaddedPoints<Cfg>> absoluteShearTraction{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> localSlipRate{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> normalStress{0};
    /// the same, before the slip rate dependent part and the clamp; the Newton solve needs it to
    /// evaluate sigma(V) itself
    std::array<real, misc::NumPaddedPoints<Cfg>> normalStressStick{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> stateVarReference{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> etaInv{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> etaNormal{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> slipDirection1{0};
    std::array<real, misc::NumPaddedPoints<Cfg>> slipDirection2{0};
  };

  /*
   * Compute shear stress magnitude, localSlipRate, effective normal stress, reference state
   * variable. Also sets slipRateMagnitude member to reference value.
   */
  InitialVariables
      calcInitialVariables(const FaultStresses<Cfg, Executor::Host>& faultStresses,
                           const FaultStresses<Cfg, Executor::Host>& initialStress,
                           const std::array<real, misc::NumPaddedPoints<Cfg>>& stateVariableBuffer,
                           std::size_t ltsFace) {
    // Careful, the state variable must always be corrected using stateVarReference and not the
    // buffer, which moves on to the end of the sub-step!
    std::array<real, misc::NumPaddedPoints<Cfg>> stateVarReference{};
#pragma omp simd
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      stateVarReference[pointIndex] = stateVariableBuffer[pointIndex];
      if constexpr (Derived::BuffersStateChange) {
        stateVarReference[pointIndex] += this->stateVariable_[ltsFace][pointIndex];
      }
    }

    std::array<real, misc::NumPaddedPoints<Cfg>> absoluteTraction{};
    std::array<real, misc::NumPaddedPoints<Cfg>> normalStress{};
    std::array<real, misc::NumPaddedPoints<Cfg>> normalStressStick{};
    std::array<real, misc::NumPaddedPoints<Cfg>> temporarySlipRate{};
    std::array<real, misc::NumPaddedPoints<Cfg>> etaInv{};
    std::array<real, misc::NumPaddedPoints<Cfg>> etaNormal{};
    std::array<real, misc::NumPaddedPoints<Cfg>> slipDirection1{};
    std::array<real, misc::NumPaddedPoints<Cfg>> slipDirection2{};

#pragma omp simd
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      // calculate absolute value of stress in Y and Z direction
      const real totalTraction1 =
          initialStress.traction1[pointIndex] + faultStresses.traction1[pointIndex];
      const real totalTraction2 =
          initialStress.traction2[pointIndex] + faultStresses.traction2[pointIndex];
      absoluteTraction[pointIndex] = misc::magnitude(totalTraction1, totalTraction2);

      const auto [_, invEta] = common::projectEta<Cfg>(this->impAndEta_[ltsFace],
                                                       this->impedanceMatrices_[ltsFace],
                                                       totalTraction1,
                                                       totalTraction2,
                                                       absoluteTraction[pointIndex]);

      etaInv[pointIndex] = invEta;

      etaNormal[pointIndex] = common::projectEtaNormal<Cfg>(this->impAndEta_[ltsFace],
                                                            this->impedanceMatrices_[ltsFace],
                                                            totalTraction1,
                                                            totalTraction2,
                                                            absoluteTraction[pointIndex]);

      // initial slip direction: the trial traction. For isotropy this stays exact.
      const real invAbsolute = misc::inverseMagnitude(absoluteTraction[pointIndex]);
      slipDirection1[pointIndex] = totalTraction1 * invAbsolute;
      slipDirection2[pointIndex] = totalTraction2 * invAbsolute;

      // The following process is adapted from that described by Kaneko et al. (2008)
      this->slipRateMagnitude_[ltsFace][pointIndex] = misc::magnitude(
          this->slipRate1_[ltsFace][pointIndex], this->slipRate2_[ltsFace][pointIndex]);
      this->slipRateMagnitude_[ltsFace][pointIndex] =
          std::max(rs::almostZero<real>(), this->slipRateMagnitude_[ltsFace][pointIndex]);
      temporarySlipRate[pointIndex] = this->slipRateMagnitude_[ltsFace][pointIndex];
    } // End of pointIndex-loop

    // after the loop: updateNormalStress reads slipRateMagnitude_, which is only set above
    updateNormalStress(
        normalStress, normalStressStick, faultStresses, initialStress, etaNormal, ltsFace);

    return {absoluteTraction,
            temporarySlipRate,
            normalStress,
            normalStressStick,
            stateVarReference,
            etaInv,
            etaNormal,
            slipDirection1,
            slipDirection2};
  }

  /**
   * Anisotropy: sweeps the slip direction, and with it every direction dependent projection of the
   * impedance. A no-op for isotropy, where the slip is exactly parallel to the trial traction.
   *
   * The exact condition is tau0 = (S I + V eta_ss) n with |n| = 1, see common::updateSlipDirection.
   * The strength belonging to the current slip rate is recovered as S = n^T tau0 - V * eta_proj,
   * so no additional friction law evaluation is needed here. Riding along with the existing outer
   * fixed-point loop makes the sweep essentially free.
   */
  void updateDirectionAndProjections(
      [[maybe_unused]] std::array<real, misc::NumPaddedPoints<Cfg>>& slipDirection1,
      [[maybe_unused]] std::array<real, misc::NumPaddedPoints<Cfg>>& slipDirection2,
      [[maybe_unused]] std::array<real, misc::NumPaddedPoints<Cfg>>& absoluteShearTraction,
      [[maybe_unused]] std::array<real, misc::NumPaddedPoints<Cfg>>& etaInv,
      [[maybe_unused]] std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
      [[maybe_unused]] const FaultStresses<Cfg, Executor::Host>& faultStresses,
      [[maybe_unused]] const FaultStresses<Cfg, Executor::Host>& initialStress,
      [[maybe_unused]] std::size_t ltsFace) {
    if constexpr (model::MaterialOf<Cfg>::Type == model::MaterialType::Anisotropic) {
#pragma omp simd
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
        const real totalTraction1 =
            initialStress.traction1[pointIndex] + faultStresses.traction1[pointIndex];
        const real totalTraction2 =
            initialStress.traction2[pointIndex] + faultStresses.traction2[pointIndex];
        const real trialMagnitude = misc::magnitude(totalTraction1, totalTraction2);
        const real slipRate = this->slipRateMagnitude_[ltsFace][pointIndex];

        const auto [etaProj, unusedInv] = common::projectEta<Cfg>(this->impAndEta_[ltsFace],
                                                                  this->impedanceMatrices_[ltsFace],
                                                                  slipDirection1[pointIndex],
                                                                  slipDirection2[pointIndex],
                                                                  static_cast<real>(1.0));

        const real strength = absoluteShearTraction[pointIndex] - slipRate * etaProj;

        const auto [n1, n2] = common::updateSlipDirection<Cfg>(this->impAndEta_[ltsFace],
                                                               this->impedanceMatrices_[ltsFace],
                                                               strength,
                                                               slipRate,
                                                               totalTraction1,
                                                               totalTraction2,
                                                               trialMagnitude);
        slipDirection1[pointIndex] = n1;
        slipDirection2[pointIndex] = n2;

        absoluteShearTraction[pointIndex] = n1 * totalTraction1 + n2 * totalTraction2;

        const auto [etaUnused, invEta] = common::projectEta<Cfg>(this->impAndEta_[ltsFace],
                                                                 this->impedanceMatrices_[ltsFace],
                                                                 n1,
                                                                 n2,
                                                                 static_cast<real>(1.0));
        etaInv[pointIndex] = invEta;
        etaNormal[pointIndex] = common::projectEtaNormal<Cfg>(this->impAndEta_[ltsFace],
                                                              this->impedanceMatrices_[ltsFace],
                                                              n1,
                                                              n2,
                                                              static_cast<real>(1.0));
      }
    }
  }

  void updateStateVariableIterative(
      bool& hasConverged,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& stateVarReference,
      std::array<real, misc::NumPaddedPoints<Cfg>>& localSlipRate,
      std::array<real, misc::NumPaddedPoints<Cfg>>& localStateVariable,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStressStick,
      std::array<real, misc::NumPaddedPoints<Cfg>>& absoluteShearStress,
      const FaultStresses<Cfg, Executor::Host>& faultStresses,
      const FaultStresses<Cfg, Executor::Host>& initialStress,
      std::array<real, misc::NumPaddedPoints<Cfg>>& etaInv,
      std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
      std::array<real, misc::NumPaddedPoints<Cfg>>& slipDirection1,
      std::array<real, misc::NumPaddedPoints<Cfg>>& slipDirection2,
      TPMethod::StepCoefficients& tpStep,
      uint32_t timeIndex,
      std::size_t ltsFace) {
    static_assert(Derived::FoldsStateVariable || !Derived::BuffersStateChange,
                  "a change has to be added to the buffer once per sub-step, not per iteration");

    std::array<real, misc::NumPaddedPoints<Cfg>> testSlipRate{};
    std::array<bool, misc::NumPaddedPoints<Cfg>> convergenceOuterPre{};

    // use:
    // - (inner loop) Newton-Raphson to find the fixed point slip rate with a _fixed_ state and
    // stress
    // - (outer loop) fixed-point iteration to find the fixed point slip rate with varying state and
    // stress; using the previous Newton-Raphson step (why not combine? Mainly because: thermal
    // pressurization might happen which could be a bit expensive to differentiate (though it's
    // doable; just only take all code paths that have tauV in them). Maybe the state can be
    // combined in; however that might need some more nonlinear function evaluations per step, and
    // thus could be slower). The fixed-point iteration is "regularized" by averging it with the
    // previous estimate. I.e. we compute x_(n+1) = (x_n + f(x_n)) / 2. Any fixed point we find is a
    // fixed point of f.

    // procedure source: Kaneko 2008; doi:10.1029/2007JB005154 . Section 2.3. But extended for a
    // virtually unlimited number of outer fixed point iterations.

    // The pressurization of this step is affine in the shear heating, so one walk over the
    // wavenumber grid covers every iteration below. They need no pressure of their own: the inner
    // solve takes the one that the shear heating at its trial slip rate leaves.
    tpMethod_.prepareFluidPressure(this->deltaT_[timeIndex], ltsFace, tpStep);

    for (uint32_t j = 0; j < this->drParameters_.rsNumberStateVariableUpdates; j++) {
      if constexpr (!Derived::FoldsStateVariable) {
#pragma omp simd
        for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
          // fault strength using friction coefficient and fluid pressure from previous
          // timestep/iteration update state variable using sliprate from the previous time step
          localStateVariable[pointIndex] = static_cast<Derived*>(this)->updateStateVariable(
              pointIndex,
              ltsFace,
              stateVarReference[pointIndex],
              this->deltaT_[timeIndex],
              static_cast<Derived::StateScalar>(localSlipRate[pointIndex]));
        }
      }

      updateDirectionAndProjections(slipDirection1,
                                    slipDirection2,
                                    absoluteShearStress,
                                    etaInv,
                                    etaNormal,
                                    faultStresses,
                                    initialStress,
                                    ltsFace);

      // solve for new slip rate
      hasConverged = this->invertSlipRateIterative(ltsFace,
                                                   localStateVariable,
                                                   stateVarReference,
                                                   this->deltaT_[timeIndex],
                                                   normalStressStick,
                                                   etaNormal,
                                                   absoluteShearStress,
                                                   etaInv,
                                                   tpStep,
                                                   testSlipRate);

#pragma omp simd
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
        // update local slip rate, now using V=(Vnew+Vold)/2
        // For the next SV update, use the mean slip rate between the initial guess and the one
        // found (Kaneko 2008, step 6)
        localSlipRate[pointIndex] =
            static_cast<real>(0.5) *
            (this->slipRateMagnitude_[ltsFace][pointIndex] + testSlipRate[pointIndex]);

        // Relative, like the criterion of the inner solve: the slip rates this loop walks
        // through span twenty decades, and a fixed step in m/s is a different demand at every
        // one of them -- no requirement at all where a point creeps, and more precision than
        // the inner solve resolves where it slips fast. The tolerance is raised to a few ulp,
        // since no nonzero relative step is smaller.
        const auto stateTolerance =
            std::max(static_cast<real>(this->drParameters_.rsStateTolerance),
                     static_cast<real>(4.0) * std::numeric_limits<real>::epsilon());
        const auto pointConverged =
            std::abs(testSlipRate[pointIndex] - this->slipRateMagnitude_[ltsFace][pointIndex]) <=
            stateTolerance * std::abs(testSlipRate[pointIndex]);

        convergenceOuterPre[pointIndex] = pointConverged;

        // solve again for Vnew
        this->slipRateMagnitude_[ltsFace][pointIndex] = testSlipRate[pointIndex];
      } // End of pointIndex-loop

      // Not as a reduction of an integer in the loop above: for SVE with vectors of 256 bits
      // (-mcpu=neoverse-v1), GCC 13 computes such a one wrongly, and the iteration ends after its
      // first or only after its last round.
      const bool allConverged = std::all_of(convergenceOuterPre.begin(),
                                            convergenceOuterPre.end(),
                                            [](bool converged) { return converged; });
      if (allConverged) {
        break;
      }
    }

    // update (outer) (non-)convergence
#pragma omp simd
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      convergenceOuter_[ltsFace][pointIndex] &= convergenceOuterPre[pointIndex];
    }
  }

  void
      calcSlipRateAndTraction(const std::array<real, misc::NumPaddedPoints<Cfg>>& stateVarReference,
                              const std::array<real, misc::NumPaddedPoints<Cfg>>& localSlipRate,
                              std::array<real, misc::NumPaddedPoints<Cfg>>& localStateVariable,
                              const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStress,
                              const std::array<real, misc::NumPaddedPoints<Cfg>>& absoluteTraction,
                              const FaultStresses<Cfg, Executor::Host>& faultStresses,
                              TractionResults<Cfg, Executor::Host>& tractionResults,
                              const std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
                              const std::array<real, misc::NumPaddedPoints<Cfg>>& slipDirection1,
                              const std::array<real, misc::NumPaddedPoints<Cfg>>& slipDirection2,
                              uint32_t timeIndex,
                              std::size_t ltsFace) {

#pragma omp simd
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      // SV from mean slip rate in tmp
      const auto meanSlipRate = static_cast<Derived::StateScalar>(localSlipRate[pointIndex]);
      if constexpr (Derived::BuffersStateChange) {
        localStateVariable[pointIndex] +=
            static_cast<Derived*>(this)->stateVariableChange(pointIndex,
                                                             ltsFace,
                                                             stateVarReference[pointIndex],
                                                             this->deltaT_[timeIndex],
                                                             meanSlipRate);
      } else {
        localStateVariable[pointIndex] =
            static_cast<Derived*>(this)->updateStateVariable(pointIndex,
                                                             ltsFace,
                                                             stateVarReference[pointIndex],
                                                             this->deltaT_[timeIndex],
                                                             meanSlipRate);
      }
    }

    // Where the law can state its state variable as a function of the slip rate, the friction
    // coefficient follows the accepted slip rate directly and the coefficients that would be
    // precomputed from a supplied state have no meaning here.
    const auto details = [&]() -> typename Derived::MuDetails {
      if constexpr (!Derived::FoldsStateVariable) {
        return static_cast<Derived*>(this)->getMuDetails(ltsFace, localStateVariable);
      } else {
        return {};
      }
    }();

#ifndef SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
#pragma omp simd
#endif
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      // update LocMu for next strength determination, only needed for last update
      if constexpr (Derived::FoldsStateVariable) {
        this->mu_[ltsFace][pointIndex] = static_cast<Derived*>(this)->updateMuFolded(
            ltsFace,
            pointIndex,
            this->slipRateMagnitude_[ltsFace][pointIndex],
            stateVarReference[pointIndex],
            this->deltaT_[timeIndex]);
      } else {
        this->mu_[ltsFace][pointIndex] = static_cast<Derived*>(this)->updateMu(
            pointIndex, this->slipRateMagnitude_[ltsFace][pointIndex], details);
      }
      const real strength = -this->mu_[ltsFace][pointIndex] * normalStress[pointIndex];

      // the direction along which the slip rate is decomposed; scaled such that dividing by
      // `divisor` yields the unit slip direction. For isotropy slipDirection is the (normalized)
      // trial traction and absoluteTraction is its magnitude.
      const real dirTraction1 = slipDirection1[pointIndex] * absoluteTraction[pointIndex];
      const real dirTraction2 = slipDirection2[pointIndex] * absoluteTraction[pointIndex];

      const auto [eta, _] = common::projectEta<Cfg>(this->impAndEta_[ltsFace],
                                                    this->impedanceMatrices_[ltsFace],
                                                    slipDirection1[pointIndex],
                                                    slipDirection2[pointIndex],
                                                    static_cast<real>(1.0));

      const auto divisor = strength + eta * this->slipRateMagnitude_[ltsFace][pointIndex];
      this->slipRate1_[ltsFace][pointIndex] =
          this->slipRateMagnitude_[ltsFace][pointIndex] * dirTraction1 / divisor;
      this->slipRate2_[ltsFace][pointIndex] =
          this->slipRateMagnitude_[ltsFace][pointIndex] * dirTraction2 / divisor;

      const auto [tU1, tU2] = common::matmulEta<Cfg>(this->impAndEta_[ltsFace],
                                                     this->impedanceMatrices_[ltsFace],
                                                     this->slipRate1_[ltsFace][pointIndex],
                                                     this->slipRate2_[ltsFace][pointIndex]);

      // calculate traction
      // note that the normal stress written here is the *dynamic* normal traction, i.e. in the
      // same space as faultStresses/qInterpolated -- not the effective normal stress used for the
      // friction strength above (which additionally carries the initial stress, the initial
      // pressure, thermal pressurization and the min(., 0) clamp).
      tractionResults.normalStress[pointIndex] =
          faultStresses.normalStress[pointIndex] -
          this->slipRateMagnitude_[ltsFace][pointIndex] * etaNormal[pointIndex];
      tractionResults.traction1[pointIndex] = faultStresses.traction1[pointIndex] - tU1;
      tractionResults.traction2[pointIndex] = faultStresses.traction2[pointIndex] - tU2;
      this->traction1_[ltsFace][pointIndex] = tractionResults.traction1[pointIndex];
      this->traction2_[ltsFace][pointIndex] = tractionResults.traction2[pointIndex];

      // Compute slip
      // ABS of locSlipRate removed as it would be the accumulated slip that is usually not needed
      // in the solver, see linear slip weakening
      this->accumulatedSlipMagnitude_[ltsFace][pointIndex] +=
          this->slipRateMagnitude_[ltsFace][pointIndex] * this->deltaT_[timeIndex];

      // update directional slip
      this->slip1_[ltsFace][pointIndex] +=
          this->slipRate1_[ltsFace][pointIndex] * this->deltaT_[timeIndex];
      this->slip2_[ltsFace][pointIndex] +=
          this->slipRate2_[ltsFace][pointIndex] * this->deltaT_[timeIndex];
    }
  }

  //! the friction coefficient, whose falling to the weakened one is the dynamic stress time
  [[nodiscard]] const real* dynamicStressQuantity(std::size_t faceIndex) const {
    return this->mu_[faceIndex];
  }

  /**
   * output time when the friction coefficient has fallen to the weakened one after the rupture
   * arrived, interpolated between the time points of the previous and the current evaluation (see
   * common::crossingTime), and not before the rupture time
   */
  void saveDynamicStressOutput(std::size_t faceIndex,
                               const real previousMu[misc::NumPaddedPoints<Cfg>],
                               const common::SubStepTimes<Cfg>& times) {
#pragma omp simd
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      const real ruptureTime = this->ruptureTime_[faceIndex][pointIndex];
      const real threshold = this->muW_[faceIndex][pointIndex] +
                             static_cast<real>(0.05) * (this->f0_[faceIndex][pointIndex] -
                                                        this->muW_[faceIndex][pointIndex]);
      const real mu = this->mu_[faceIndex][pointIndex];
      if (ruptureTime > static_cast<real>(0.0) && ruptureTime <= times.point &&
          this->dynStressTimePending_[faceIndex][pointIndex] && mu <= threshold) {
        this->dynStressTime_[faceIndex][pointIndex] =
            std::max(ruptureTime,
                     common::crossingTime<Cfg>(
                         previousMu[pointIndex], mu, threshold, times.previousPoint, times.point));
        this->dynStressTimePending_[faceIndex][pointIndex] = false;
      }
    }
  }

  /**
   * Solve for new slip rate (\f$\hat{s}\f$) with a bracketed Newton (rtsafe). \f$\hat{s}\f$ solves
   * \f[g := -\frac{1}{\eta}(|\sigma(\hat{s})|\,\mu(\hat{s}) - \Theta) - \hat{s} = 0,\f]
   * c.f. Carsten Uphoff's dissertation eq. (4.57), with \f$\eta\f$ projected onto the fault plane
   * per point and \f$\sigma\f$ following the slip rate through the anisotropic normal coupling.
   * The root is bracketed in closed form, and the bracket survives that coupling because it only
   * needs \f$\mu(0)=0\f$, \f$\mu\ge0\f$ and \f$|\sigma|\ge0\f$ (endpoints are NOT evaluated):
   *   g(0+)           = +invEta * Theta            > 0
   *   g(Theta*invEta) = -invEta * |sigma| * mu    <= 0.
   * The root need not be unique, and for a law that folds its state variable it usually is not. The
   * state variable weakens with the slip rate, so once it travels inside the residual
   * \f$\partial\mu/\partial V\f$ changes sign -- around a metre per second for the fast law --
   * and \f$g'\f$ rises towards zero with it: a plain isotropic fault at 50 MPa reaches
   * \f$g' = -0.72\f$ there, and stepping rupture histories through the fast law leaves 471 of 3240
   * inversions with more than one root inside the bracket. The anisotropic normal coupling weakens
   * \f$g'\f$ further (cf. the derivative below). Bisection converges to a root in the bracket
   * either way, so the solver does not rest on uniqueness -- but which root it converges to is
   * decided by where it starts, which is why the warm start below matters for more than speed:
   * started at the previous step 2 of those 3240 land on a different root than a bisection from the
   * whole bracket would, started at the free-slip limit 469 of them do.
   * We take Newton while it stays in the bracket and outruns bisection, else bisect. The bracket
   * is non-increasing and loses half of its decades on every fallback, so the iterate settles and
   * termination is relative in SLIP-RATE space (|dV| < xacc * V). Two floors keep that test
   * reachable in finite precision: xacc is clamped to a few ulp, and an iterate whose residual has
   * sunk into the rounding noise of its own evaluation counts as converged, because no further step
   * can be told from noise.
   */
  bool invertSlipRateIterative(
      std::size_t ltsFace,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& localStateVariable,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& stateVarReference,
      real timeIncrement,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStressStick,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& absoluteShearStress,
      const std::array<real, misc::NumPaddedPoints<Cfg>>& invEta,
      const TPMethod::StepCoefficients& tpStep,
      std::array<real, misc::NumPaddedPoints<Cfg>>& slipRateTest) {

    real muF[misc::NumPaddedPoints<Cfg>]{};
    real g[misc::NumPaddedPoints<Cfg>]{};
    real xLow[misc::NumPaddedPoints<Cfg>]{};
    real xHigh[misc::NumPaddedPoints<Cfg>]{};
    real dxOld[misc::NumPaddedPoints<Cfg>]{};     // previous step, for the "outrun bisection" test
    real gNoise[misc::NumPaddedPoints<Cfg>]{};    // rounding noise of the residual, per point
    real dMuF[misc::NumPaddedPoints<Cfg>]{};      // d(mu)/dV, from the same pass as mu itself
    real absSigma[misc::NumPaddedPoints<Cfg>]{};  // |sigma| at the trial slip rate
    real dAbsSigma[misc::NumPaddedPoints<Cfg>]{}; // and its derivative, from the same pass
    // int not bool: keeps ICX SIMD happy (cf. below)
    int32_t converged[misc::NumPaddedPoints<Cfg>]{};

    // Number of roundings that enter one residual evaluation; used to size both floors below.
    constexpr real NoiseFactor = 4;
    constexpr real Eps = std::numeric_limits<real>::epsilon();

    // rsSlipRateTolerance is a RELATIVE step tolerance. A nonzero step is at least one ulp of the
    // iterate, so a tolerance below Eps cannot be met at all and would leave the exact-fixed-point
    // guard as the only way out. Clamp it to a few ulp.
    const real xacc = std::max(this->drParameters_.rsSlipRateTolerance, NoiseFactor * Eps);

    // Where the law can state its state variable as a function of the slip rate, the residual
    // evaluates it at the trial slip rate rather than at one the outer fixed point supplies, and
    // the coefficients that would be precomputed from a frozen state have no meaning here.
    const auto details = [&]() -> typename Derived::MuDetails {
      if constexpr (!Derived::FoldsStateVariable) {
        return static_cast<Derived*>(this)->getMuDetails(ltsFace, localStateVariable);
      } else {
        return {};
      }
    }();

    // closed-form bracket + warm start (clamped previous-step V); no endpoint evaluations
#ifndef SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
#pragma omp simd
#endif
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      const real lo = rs::almostZero<real>();
      const real hi = std::max(lo, absoluteShearStress[pointIndex] * invEta[pointIndex]);
      // A point that carries no normal stress at the free-slip limit has its root exactly there:
      // |sigma| vanishes, g is the line Theta * invEta - V, and g(hi) = 0. That is worth taking
      // directly, because it is the one root rtsafe cannot approach: a root on the bracket
      // boundary leaves the Newton step the same size as the previous one, so the guard falls
      // back to bisection on every iteration and the solve spends its whole budget halving.
      const bool openAtLimit = stickAt(normalStressStick,
                                       etaNormal,
                                       TPMethod::fluidPressureOffset(tpStep, pointIndex),
                                       hi,
                                       pointIndex) >= static_cast<real>(0.0);
      xLow[pointIndex] = lo;
      xHigh[pointIndex] = hi;
      slipRateTest[pointIndex] =
          openAtLimit ? hi
                      : std::min(std::max(this->slipRateMagnitude_[ltsFace][pointIndex], lo), hi);
      dxOld[pointIndex] = hi - lo;
      converged[pointIndex] = openAtLimit ? 1 : 0;
    }

    bool allConverged = false;
    for (uint32_t i = 0; i < this->drParameters_.rsMaxNumberSlipRateUpdates; i++) {

      // residual + bracket maintenance. Transcendental mu() eval stays vectorized and unmasked;
      // converged lanes' brackets are simply never read again, so no mask is needed here.
      // >>> precision knob: evaluate muF/g (and dG below) in double -- promote |sigma| and Theta
      //     (lossless float->double) -- to drop the noise floor AND make the sign(g) test exact.
#ifndef SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
#pragma omp simd
#endif
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
        const real x = slipRateTest[pointIndex];
        // one pass through mu() yields the value and its derivative; the friction law is written
        // once and instantiated for a dual number here. Where the state variable is folded in, the
        // derivative that comes back is the one of the composition mu(V, psi(V)).
        const Dual<real> trial(x, static_cast<real>(1.0));
        Dual<real> mu{};
        if constexpr (Derived::FoldsStateVariable) {
          mu = static_cast<Derived*>(this)->updateMuFolded(
              ltsFace, pointIndex, trial, stateVarReference[pointIndex], timeIncrement);
        } else {
          mu = static_cast<Derived*>(this)->updateMu(pointIndex, trial, details);
        }
        muF[pointIndex] = mu.value;
        dMuF[pointIndex] = mu.derivative;
        // sigma follows the trial slip rate, so it is evaluated at x rather than taken frozen:
        // that moves the normal coupling and the pressurization out of the outer fixed point and
        // into this Newton. The dual carries d|sigma|/dV of the whole composition, including the
        // part that reaches through mu.
        const auto absSigmaDual =
            abs(normalStressAt(normalStressStick, etaNormal, tpStep, pointIndex, trial, mu));
        absSigma[pointIndex] = absSigmaDual.value;
        dAbsSigma[pointIndex] = absSigmaDual.derivative;
        g[pointIndex] = -invEta[pointIndex] * (absSigma[pointIndex] * muF[pointIndex] -
                                               absoluteShearStress[pointIndex]) -
                        x;
        // |sigma| * mu and tau cancel at the root, so the rounding error of g does not shrink
        // with the iterate: it stays at Eps times the magnitude of the two cancelling terms. Below
        // that level the sign of g -- and with it the bracket update -- carries no information.
        gNoise[pointIndex] =
            NoiseFactor * Eps * invEta[pointIndex] *
            (absSigma[pointIndex] * muF[pointIndex] + absoluteShearStress[pointIndex]);
        const bool gPos = g[pointIndex] > static_cast<real>(0); // g decreasing: g>0 => root above x
        xLow[pointIndex] = gPos ? x : xLow[pointIndex];
        xHigh[pointIndex] = !gPos ? x : xHigh[pointIndex];
      }

      // Newton-or-bisect select (contains the division: guarded by the *non-strict* ICX macro).
#ifndef SEISSOL_INTEL_SIMD_EXCEPTION
#pragma omp simd
#endif
      for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
        const real x = slipRateTest[pointIndex];

        const real dGFrozen = -invEta[pointIndex] * (absSigma[pointIndex] * dMuF[pointIndex]) -
                              static_cast<real>(1.0);
        const real dGCoupled = -invEta[pointIndex] * (absSigma[pointIndex] * dMuF[pointIndex] +
                                                      dAbsSigma[pointIndex] * muF[pointIndex]) -
                               static_cast<real>(1.0);
        // A fault that loses normal stress as it slips (etaNormal < 0) is the only case in which
        // the coupling can weaken g. It stays strictly decreasing as long as
        //   |etaNormal| * mu < eta_proj + |sigma| * mu' ,
        // which is NOT a comfortable margin: scanning dGCoupled over the whole bracket, a locked
        // point at |etaNormal| = eta_proj already peaks at dGCoupled = -0.06, and turns positive
        // slightly above that ratio; a slipping or nearly open point holds out to roughly three
        // times eta_proj. Positive definiteness of the 3x3 impedance bounds the ratio by
        // sqrt(eta_nn / eta_proj), so a strongly anisotropic material lands close to the edge.
        // Past it g has several roots in the bracket and the solve returns one of them -- still a
        // solution of the discrete problem, but not necessarily the intended branch. This is why
        // the bracket, rather than the derivative, carries the robustness here.
        // For etaNormal > 0 the coupled derivative is the better conditioned of the two. dGFrozen
        // is negative by construction, which keeps the Newton step pointing into the bracket even
        // when the coupled one would not.
        const real dG = (dGCoupled < static_cast<real>(0.0)) ? dGCoupled : dGFrozen;

        // Which variable the residual is closer to linear in is written in dG itself: it carries
        // the strength term and the -1 of the radiation damping. Where the strength term wins,
        // mu is in its logarithmic branch and g is nearly linear in log V; where the damping
        // wins, g is nearly linear in V. The two are equal at dG = -2.
        //
        // The log step is Newton on h(u) = g(exp(u)), h'(u) = dG * V, hence multiplicative. The
        // clamp keeps exp() inside the range before the bracket test gets to reject the step, and
        // a multiplicative step cannot leave the positive axis.
        real xNewton{};
        if (dG < static_cast<real>(-2.0)) {
          const real du = std::min(std::max(-g[pointIndex] / (dG * x), static_cast<real>(-60.0)),
                                   static_cast<real>(60.0));
          xNewton = x * std::exp(du);
        } else {
          xNewton = x - g[pointIndex] / dG;
        }
        // Bisect geometrically. The bracket spans the whole admissible range of slip rates,
        // from almostZero() up to the free-slip limit tau/eta_s, so its arithmetic midpoint sits
        // many orders of magnitude above the root of a locked or creeping point, and a fallback
        // would then need one halving per factor of two to walk back down. The geometric midpoint
        // halves the number of decades instead, which is the scale the root lives on. The two
        // square roots keep the product from underflowing for the smallest brackets.
        const real xBisect = std::sqrt(xLow[pointIndex]) * std::sqrt(xHigh[pointIndex]);
        const bool useBisect =
            (xNewton <= xLow[pointIndex]) || (xNewton >= xHigh[pointIndex]) ||
            (std::abs(static_cast<real>(2.0) * g[pointIndex]) > std::abs(dxOld[pointIndex] * dG));
        const real xUpdated = useBisect ? xBisect : xNewton;
        const real step = xUpdated - x;

        const bool laneConv = (std::abs(step) < xacc * std::abs(x)) ||
                              (std::abs(g[pointIndex]) <= gNoise[pointIndex]) || (xUpdated == x);
        const int32_t nowConv = (converged[pointIndex] != 0 || laneConv) ? 1 : 0;
        converged[pointIndex] = nowConv;

        // freeze converged lanes at the accepted point (so muF stays the consistent pair);
        // advance the rest
        slipRateTest[pointIndex] = (nowConv != 0) ? x : xUpdated;
        dxOld[pointIndex] = step;
      }

      allConverged =
          std::all_of(std::begin(converged), std::end(converged), [](int32_t v) { return v != 0; });
      if (allConverged) {
        break;
      }
    }

    // publish mu consistent with the accepted slip rate
    // in case of non-convergence, flag the offending lanes -- but now
    // keyed on the x-criterion, consistent with the termination test above
#ifndef SEISSOL_INTEL_SIMD_EXCEPTION_STRICT
#pragma omp simd
#endif
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      if constexpr (Derived::FoldsStateVariable) {
        this->mu_[ltsFace][pointIndex] =
            static_cast<Derived*>(this)->updateMuFolded(ltsFace,
                                                        pointIndex,
                                                        slipRateTest[pointIndex],
                                                        stateVarReference[pointIndex],
                                                        timeIncrement);
      } else {
        this->mu_[ltsFace][pointIndex] =
            static_cast<Derived*>(this)->updateMu(pointIndex, slipRateTest[pointIndex], details);
      }
      convergenceInner_[ltsFace][pointIndex] &= (converged[pointIndex] != 0);
    }

    return allConverged;
  }

  /**
   * Effective normal stress, including the anisotropic normal/shear coupling.
   *
   * With the 3x3 impedance eta, shear slip changes the fault-normal traction:
   *   sigma(V) = sigma_stick - V * etaNormal,   etaNormal = (eta * n)_n
   * For every isotropic material etaNormal is zero and this reduces to the previous formula.
   *
   * The slip rate is taken from slipRateMagnitude_, i.e. from the previous time step or, after the
   * solve, from this one, and so is the pressure of the pore fluid. normalStressStick keeps the
   * part that does not depend on them, so that the Newton solve can follow sigma(V) itself.
   */
  void updateNormalStress(std::array<real, misc::NumPaddedPoints<Cfg>>& normalStress,
                          std::array<real, misc::NumPaddedPoints<Cfg>>& normalStressStick,
                          const FaultStresses<Cfg, Executor::Host>& faultStresses,
                          const FaultStresses<Cfg, Executor::Host>& initialStress,
                          const std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
                          size_t ltsFace) {
    // Todo(SW): consider poroelastic materials together with thermal pressurization
#pragma omp simd
    for (uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      // the stick keeps what does not follow this step's shear heating; the pressurization
      // enters where sigma is formed, so that the solve can resolve it instead of lagging it
      normalStressStick[pointIndex] =
          faultStresses.normalStress[pointIndex] + initialStress.normalStress[pointIndex] +
          faultStresses.fluidPressure[pointIndex] + initialStress.fluidPressure[pointIndex];
      normalStress[pointIndex] =
          std::min(static_cast<real>(0.0),
                   normalStressStick[pointIndex] - tpMethod_.getFluidPressure(ltsFace, pointIndex) -
                       this->slipRateMagnitude_[ltsFace][pointIndex] * etaNormal[pointIndex]);
    }
  }

  /// tau * V, the shear heating of this step at the slip rate that the solve has found: under the
  /// normal stress that this heating leaves, as in the solve.
  [[nodiscard]] std::array<real, misc::NumPaddedPoints<Cfg>>
      shearHeating(const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStressStick,
                   const std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
                   const TPMethod::StepCoefficients& tpStep,
                   std::size_t ltsFace) const {
    std::array<real, misc::NumPaddedPoints<Cfg>> tauV{};
#pragma omp simd
    for (std::uint32_t pointIndex = 0; pointIndex < misc::NumPaddedPoints<Cfg>; pointIndex++) {
      const real slipRate = this->slipRateMagnitude_[ltsFace][pointIndex];
      const real mu = this->mu_[ltsFace][pointIndex];
      tauV[pointIndex] =
          -mu * normalStressAt(normalStressStick, etaNormal, tpStep, pointIndex, slipRate, mu) *
          slipRate;
    }
    return tauV;
  }

  /// The effective normal stress at the slip rate `slipRate` with the friction coefficient `mu`,
  /// with the pressure of the shear heating of this step.
  template <typename S>
  static S normalStressAt(const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStressStick,
                          const std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
                          const TPMethod::StepCoefficients& tpStep,
                          std::uint32_t pointIndex,
                          S slipRate,
                          S mu) {
    return rs::effectiveNormalStress(stickAt(normalStressStick,
                                             etaNormal,
                                             TPMethod::fluidPressureOffset(tpStep, pointIndex),
                                             slipRate,
                                             pointIndex),
                                     TPMethod::fluidPressureSlope(tpStep, pointIndex),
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
  static S stickAt(const std::array<real, misc::NumPaddedPoints<Cfg>>& normalStressStick,
                   const std::array<real, misc::NumPaddedPoints<Cfg>>& etaNormal,
                   real pressureOffset,
                   S slipRate,
                   std::uint32_t pointIndex) {
    return (normalStressStick[pointIndex] - pressureOffset) - slipRate * etaNormal[pointIndex];
  }

  protected:
  // Attributes
  real (*__restrict a_)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict sl0_)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict stateVariable_)[misc::NumPaddedPoints<Cfg>]{};

  real (*__restrict f0_)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict muW_)[misc::NumPaddedPoints<Cfg>]{};
  real (*__restrict b_)[misc::NumPaddedPoints<Cfg>]{};

  bool (*__restrict convergenceInner_)[misc::NumPaddedPoints<Cfg>]{};
  bool (*__restrict convergenceOuter_)[misc::NumPaddedPoints<Cfg>]{};

  TPMethod tpMethod_;
};

} // namespace seissol::dr::friction_law::cpu

#endif // SEISSOL_SRC_DYNAMICRUPTURE_FRICTIONLAWS_CPUIMPL_RATEANDSTATE_H_
