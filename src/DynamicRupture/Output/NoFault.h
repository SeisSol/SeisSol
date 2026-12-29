// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_NOFAULT_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_NOFAULT_H_

#include "Common/Real.h"
#include "DynamicRupture/Output/ReceiverBasedOutput.h"

namespace seissol::dr::output {
/// The output of faults without a friction law: they hold, whatever their tractions are.
class NoFault : public ReceiverOutputImpl<NoFault> {
  public:
  template <typename Cfg>
  Real<Cfg> computeLocalStrength(LocalInfo<Cfg>& /*local*/) {
    return 0.0;
  }

  /// The tractions of the waves, without any slip; no strength limits them.
  template <typename Cfg>
  void updateLocalTractions(LocalInfo<Cfg>& local,
                            Real<Cfg> /*strength*/,
                            Real<Cfg> /*strengthSlope*/) {
    applySlipRate(local, static_cast<Real<Cfg>>(0), static_cast<Real<Cfg>>(0));
  }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_NOFAULT_H_
