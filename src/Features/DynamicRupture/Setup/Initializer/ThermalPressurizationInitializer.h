// SPDX-FileCopyrightText: 2022 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_THERMALPRESSURIZATIONINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_THERMALPRESSURIZATIONINITIALIZER_H_

#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/// What the thermal pressurization adds to the initializer of a friction law (see
/// InitializerWithTerms).
class ThermalPressurizationInitializer {
  public:
  /**
   * Initializes the temperature and the pressure, and sets the spectral state to zero.
   */
  static void
      deriveInitialState(DynamicRupture::Storage& drStorage,
                         const seissol::initializer::parameters::DRParameters& drParameters);

  /**
   * Adds the parameters tp_halfWidthShearZone and tp_hydraulicDiffusivity.
   */
  static void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer,
                              const seissol::initializer::FaultParameterNames& faultParameterNames);
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_THERMALPRESSURIZATIONINITIALIZER_H_
