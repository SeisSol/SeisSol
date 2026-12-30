// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_INITIALIZERWITHTERMS_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_INITIALIZERWITHTERMS_H_

#include "Features/DynamicRupture/Solver/Storage.h"

#include <string>
#include <unordered_map>

namespace seissol::dr::initializer {

/**
 * The initializer `LawT` of a friction law together with those of the terms `TermTs` that add to
 * the law (e.g. ThermalPressurizationInitializer); the counterpart of LTSWithTerms. Each term
 * supplies
 *   addAdditionalParameters(parameterToStorageMap, layer, faultParameterNames),
 *   deriveInitialState(drStorage, drParameters),
 * which run after those of the law, in the order of the terms.
 */
template <typename LawT, typename... TermTs>
class InitializerWithTerms : public LawT {
  public:
  using LawT::LawT;

  void deriveInitialState(DynamicRupture::Storage& drStorage) override {
    LawT::deriveInitialState(drStorage);
    (TermTs::deriveInitialState(drStorage, *this->drParameters_), ...);
  }

  protected:
  void addAdditionalParameters(std::unordered_map<std::string, void*>& parameterToStorageMap,
                               DynamicRupture::Layer& layer) override {
    LawT::addAdditionalParameters(parameterToStorageMap, layer);
    (TermTs::addAdditionalParameters(parameterToStorageMap, layer, this->faultParameterNames_),
     ...);
  }
};

} // namespace seissol::dr::initializer

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_INITIALIZER_INITIALIZERWITHTERMS_H_
