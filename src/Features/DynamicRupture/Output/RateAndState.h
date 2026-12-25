// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_RATEANDSTATE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_RATEANDSTATE_H_

#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Output/ReceiverBasedOutput.h"
#include "Features/DynamicRupture/Solver/Storage.h"

namespace seissol::dr::output {
/**
  The output of the rate-and-state friction laws, for `Derived`, which may record more (CRTP).
 */
template <typename Derived>
class RateAndStateImpl : public ReceiverOutputImpl<Derived> {
  private:
  // only the CRTP subclass `Derived` constructs this base
  RateAndStateImpl() = default;
  friend Derived;

  public:
  template <typename Cfg>
  using LocalInfo = ReceiverOutputImpl<Derived>::template LocalInfo<Cfg>;

  template <typename Cfg>
  double computeLocalStrength(LocalInfo<Cfg>& local) {
    const auto effectiveNormalStress =
        local.transientNormalTraction + local.iniNormalTraction - local.fluidPressure;
    return -1.0 * local.frictionCoefficient * std::min(effectiveNormalStress, 0.0);
  }

  template <typename Cfg>
  double computeLocalStrengthSlope(LocalInfo<Cfg>& local) {
    const auto effectiveNormalStress =
        local.transientNormalTraction + local.iniNormalTraction - local.fluidPressure;
    return effectiveNormalStress < 0 ? local.frictionCoefficient : 0.0;
  }

  template <typename Cfg>
  double computeStateVariable(LocalInfo<Cfg>& local) {
    return this->template stateAt<LTSRateAndState::StateVariable>(local, local.gpIndex);
  }

  /// The tractions as the strength leaves them, and the slip rate as the friction law has found it.
  /// Taken from the tractions, the slip rate of a fault that hardly moves would be their rounding:
  /// in single precision, up to 1e-5 m/s on a fault that creeps at 1e-12 m/s.
  template <typename Cfg>
  void updateLocalTractions(LocalInfo<Cfg>& local, double strength, double strengthSlope) {
    ReceiverOutputImpl<Derived>::updateLocalTractions(local, strength, strengthSlope);
    local.slipRateTangent1 =
        this->template stateAt<DynamicRupture::SlipRate1>(local, local.gpIndex);
    local.slipRateTangent2 =
        this->template stateAt<DynamicRupture::SlipRate2>(local, local.gpIndex);
  }

  template <typename Cfg>
  void handleNonConvergence(LocalInfo<Cfg>& local) {
    const auto* inner = this->template getCellData<LTSRateAndState::ConvergenceInner>(local);
    const auto* outer = this->template getCellData<LTSRateAndState::ConvergenceOuter>(local);
    std::vector<std::size_t> failuresInner;
    std::vector<std::size_t> failuresOuter;
    for (std::size_t i = 0; i < misc::NumBoundaryGaussPoints<Cfg>; ++i) {
      const auto index = i * Cfg::NumSimulations + local.fusedIndex;
      if (!inner[index]) {
        failuresInner.push_back(i);
      }
      if (!outer[index]) {
        failuresOuter.push_back(i);
      }
    }

    if (!(failuresInner.empty() && failuresOuter.empty())) {
      const auto& point = local.state->receivers[local.index].global;
      auto& printWarning = *local.printWarning;
      if (!printWarning) {
        logWarning(true)
            << "A rate and state cell failed to converge at the given settings; at the cell around"
            << point << "at simulation time" << local.time
            << "s. PointIDs of failure (inner, outer loop failures):" << failuresInner
            << failuresOuter;
        printWarning = true;
      }
    }
  }

  [[nodiscard]] std::vector<std::size_t> getOutputVariables() const override {
    auto baseVector = ReceiverOutput::getOutputVariables();
    baseVector.push_back(this->drStorage_->template info<LTSRateAndState::StateVariable>().index);
    baseVector.push_back(
        this->drStorage_->template info<LTSRateAndState::ConvergenceInner>().index);
    baseVector.push_back(
        this->drStorage_->template info<LTSRateAndState::ConvergenceOuter>().index);
    // for the slip rate (see updateLocalTractions)
    baseVector.push_back(this->drStorage_->template info<DynamicRupture::SlipRate1>().index);
    baseVector.push_back(this->drStorage_->template info<DynamicRupture::SlipRate2>().index);
    return baseVector;
  }
};

class RateAndState : public RateAndStateImpl<RateAndState> {};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_RATEANDSTATE_H_
