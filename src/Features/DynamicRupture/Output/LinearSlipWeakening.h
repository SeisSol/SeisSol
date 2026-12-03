// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENING_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENING_H_

#include "Features/DynamicRupture/Output/ReceiverBasedOutput.h"

namespace seissol::dr::output {
class LinearSlipWeakening : public ReceiverOutput {
  protected:
  real computeLocalStrength(LocalInfo& local) override {
    const auto* const cohesions = local.layer->var<LTSLinearSlipWeakening::Cohesion>();
    const auto cohesion = cohesions[local.ltsId][local.gpIndex];

    const auto effectiveNormalStress =
        local.transientNormalTraction + local.iniNormalTraction - local.fluidPressure;
    return -1.0 * local.frictionCoefficient *
               std::min(effectiveNormalStress, static_cast<real>(0.0)) -
           cohesion;
  }

  real computeLocalStrengthSlope(LocalInfo& local) override {
    const auto effectiveNormalStress =
        local.transientNormalTraction + local.iniNormalTraction - local.fluidPressure;
    return effectiveNormalStress < 0 ? local.frictionCoefficient : static_cast<real>(0.0);
  }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENING_H_
