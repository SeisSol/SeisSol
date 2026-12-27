// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_NOFAULT_H_
#define SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_NOFAULT_H_

#include "DynamicRupture/Output/ReceiverBasedOutput.h"

#include <limits>

namespace seissol::dr::output {
/// The output of faults without a friction law: they hold, whatever their tractions are.
class NoFault : public ReceiverOutput {
  protected:
  real computeLocalStrength(LocalInfo& /*local*/) override {
    return std::numeric_limits<real>::max();
  }
};
} // namespace seissol::dr::output

#endif // SEISSOL_SRC_DYNAMICRUPTURE_OUTPUT_NOFAULT_H_
