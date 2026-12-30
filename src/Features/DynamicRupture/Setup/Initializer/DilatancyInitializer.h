// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_DILATANCYINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_DILATANCYINITIALIZER_H_

#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/// What the dilatancy of the shear zone adds to the initializer of a friction law (see
/// InitializerWithTerms).
class DilatancyInitializer {
  public:
  /**
   * Sets the porosity to zero, from which it is counted, and checks the parameters.
   */
  static void
      deriveInitialState(DynamicRupture::Storage& drStorage,
                         const seissol::initializer::parameters::DRParameters& drParameters);

  /**
   * Adds the parameters dil_coefficient and dil_slipScale.
   */
  static void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer,
                              const seissol::initializer::FaultParameterNames& faultParameterNames);
};

/// What the drainage of a shear zone (see dr::friction_law::DrainedDilatancy) adds to the
/// initializer of a friction law.
class DrainageInitializer {
  public:
  /**
   * Sets the change of the pressure to zero, and checks the time of the drainage.
   */
  static void
      deriveInitialState(DynamicRupture::Storage& drStorage,
                         const seissol::initializer::parameters::DRParameters& drParameters);

  /**
   * Adds the parameter dil_drainageTime.
   */
  static void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer,
                              const seissol::initializer::FaultParameterNames& faultParameterNames);
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_DILATANCYINITIALIZER_H_
