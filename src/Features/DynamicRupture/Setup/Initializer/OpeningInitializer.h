// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_OPENINGINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_OPENINGINITIALIZER_H_

#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/// What faults that may open (see dr::friction_law::opening) add to the initializer of a friction
/// law. They go with every law that has a strength, so that BaseDRInitializer calls it for all of
/// them.
class OpeningInitializer {
  public:
  /**
   * Sets what the parameters that `faultParameterNames` lacks follow from, refuses values that the
   * opening is not defined for, and faults in a porous medium. At first, the two sides touch.
   */
  static void
      deriveInitialState(DynamicRupture::Storage& drStorage,
                         const seissol::initializer::FaultParameterNames& faultParameterNames);

  /**
   * Adds the parameters of the opening that the fault files provide, all of which are optional:
   * tensile_strength (zero without it), tensile_dc (the slip distance of the friction law), and
   * gap_pressureLoss with gap_pressureLossWidth (no loss).
   */
  static void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer,
                              const seissol::initializer::FaultParameterNames& faultParameterNames);
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_OPENINGINITIALIZER_H_
