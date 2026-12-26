// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENINGBIMATERIAL_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENINGBIMATERIAL_H_

#include "Features/DynamicRupture/Output/ReceiverBasedOutput.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <algorithm>
#include <cmath>

namespace seissol::dr::output {
/// The output of linear slip weakening with the Prakash-Clifton regularization: the strength is the
/// regularized one, which the friction law keeps.
class LinearSlipWeakeningBimaterial : public ReceiverOutputImpl<LinearSlipWeakeningBimaterial> {
  public:
  template <typename Cfg>
  double computeLocalStrength(LocalInfo<Cfg>& local) {
    return stateAt<LTSLinearSlipWeakeningBimaterial::RegularizedStrength>(local, local.gpIndex);
  }

  template <typename Cfg>
  double computeLocalStrengthSlope(LocalInfo<Cfg>& local) {
    // The Prakash-Clifton regularization low-passes the strength, so only the fraction
    // -expm1(-(V + vStar) dt / prakashLength) of a normal stress change arrives instantaneously --
    // evaluated with the slip rate and the sub time step of the friction solve that produced the
    // stored regularized strength. It scales the slope of the unregularized law.
    const auto slipRateMagnitude = stateAt<DynamicRupture::SlipRateMagnitude>(local, local.gpIndex);
    const auto effectiveNormalStress =
        local.transientNormalTraction + local.iniNormalTraction - local.fluidPressure;
    if (effectiveNormalStress >= 0) {
      return 0.0;
    }

    const auto expval = -(std::max(0.0, slipRateMagnitude) + drParameters_->vStar) * local.deltaT /
                        drParameters_->prakashLength;
    return local.frictionCoefficient * -std::expm1(expval);
  }

  [[nodiscard]] std::vector<std::size_t> getOutputVariables() const override {
    auto baseVector = ReceiverOutputImpl::getOutputVariables();
    baseVector.push_back(
        drStorage_->info<LTSLinearSlipWeakeningBimaterial::RegularizedStrength>().index);
    // for the slope of the strength (on GPUs, the output reads only these from the device)
    baseVector.push_back(drStorage_->info<DynamicRupture::SlipRateMagnitude>().index);
    return baseVector;
  }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENINGBIMATERIAL_H_
