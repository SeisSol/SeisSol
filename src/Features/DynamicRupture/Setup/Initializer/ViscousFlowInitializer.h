// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_VISCOUSFLOWINITIALIZER_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_VISCOUSFLOWINITIALIZER_H_

#include "Features/DynamicRupture/Setup/FaultParameterDB.h"
#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/// What the flow of the shear zone (see dr::friction_law::viscous_flow) adds to the initializer of
/// a law of rate and state. The state variable that the fault starts with depends on it, so that
/// RateAndStateInitializer calls it.
class ViscousFlowInitializer {
  public:
  /**
   * Refuses parameters that no shear zone flows with, and turns the exponents, which have been read
   * into LTSViscousFlow::InverseExponent, into their inverse. To be called once, before the state
   * variable is computed.
   */
  static void prepare(DynamicRupture::Storage& drStorage);

  /**
   * Adds the parameters flow_stress and, if the fault files provide it, flow_exponent; without it,
   * the shear zone is a Newtonian fluid.
   */
  static void
      addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                              DynamicRupture::Layer& layer,
                              const seissol::initializer::FaultParameterNames& faultParameterNames);
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_VISCOUSFLOWINITIALIZER_H_
