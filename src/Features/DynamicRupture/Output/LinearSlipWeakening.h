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
/// The output of linear slip weakening, also with the proxy of thermal pressurization: the strength
/// comes from the friction coefficient, the effective normal stress and the cohesion.
class LinearSlipWeakening : public ReceiverOutputImpl<LinearSlipWeakening> {
  public:
  template <typename Cfg>
  double computeLocalStrength(LocalInfo<Cfg>& local) {
    const auto* const cohesions =
        local.layer->template var<LTSLinearSlipWeakening::Cohesion>(Cfg());
    const double cohesion = cohesions[local.ltsId][local.gpIndex];

    return -1.0 * local.frictionCoefficient * std::min(local.effectiveNormalStress(), 0.0) -
           cohesion;
  }

  template <typename Cfg>
  double computeLocalStrengthSlope(LocalInfo<Cfg>& local) {
    return local.effectiveNormalStress() < 0 ? local.frictionCoefficient : 0.0;
  }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_LINEARSLIPWEAKENING_H_
