// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_ROUGHNESSDRAGINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_ROUGHNESSDRAGINITIALIZER_H_

#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/// What the drag of the roughness of the faults (see dr::friction_law::drag::RoughnessDrag) adds to
/// the initializer of a friction law. It goes with every law that has a strength, so that
/// BaseDRInitializer calls it for all of them.
class RoughnessDragInitializer {
  public:
  /**
   * Refuses parameters that the drag is not defined for. It has no state of its own: it follows the
   * slip.
   */
  static void deriveInitialState(DynamicRupture::Storage& drStorage);

  /**
   * Adds the parameters drag_stiffness and, if the fault files provide it, drag_limit; without it,
   * the drag has no limit.
   */
  static void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer,
                              const seissol::initializer::FaultParameterNames& faultParameterNames);
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_ROUGHNESSDRAGINITIALIZER_H_
