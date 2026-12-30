// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_REGULARIZEDNORMALSTRESSINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_REGULARIZEDNORMALSTRESSINITIALIZER_H_

#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/// What the regularization after Prakash and Clifton adds to the initializer of a law of rate and
/// state (see InitializerWithTerms).
class RegularizedNormalStressInitializer {
  public:
  /**
   * The regularized normal stress starts as the effective normal stress at the beginning of the
   * simulation, that is, as if that had been there for long.
   */
  static void
      deriveInitialState(DynamicRupture::Storage& drStorage,
                         const seissol::initializer::parameters::DRParameters& drParameters);

  /// There are no parameters that vary along the fault.
  static void addAdditionalParameters(
      std::unordered_map<std::string, void*>& /*parameterToStorageMap*/,
      DynamicRupture::Layer& /*layer*/,
      const seissol::initializer::FaultParameterNames& /*faultParameterNames*/) {}
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_REGULARIZEDNORMALSTRESSINITIALIZER_H_
