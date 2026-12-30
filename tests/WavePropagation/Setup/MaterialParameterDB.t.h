// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "doctest.h"

#include "Config.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/acoustic/Datastructures.h"
#include "WavePropagation/Physics/elastic/Datastructures.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"

#include <set>
#include <string>
#include <type_traits>
#include <vector>

namespace seissol::unit_test {

namespace materialparameterdb {

template <typename MaterialT>
std::set<std::string> parametersOf() {
  std::set<std::string> names;
  for (const auto& [name, pointer] : MaterialT::ParameterMap) {
    names.insert(name);
  }
  return names;
}

} // namespace materialparameterdb

// Without its last parameter, a material file was taken for one of an elastic or acoustic material,
// and the rest of what it says about the material was lost.
TEST_CASE_TEMPLATE("A material file that lacks one parameter of its material misses it",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using MaterialT = model::MaterialOf<Cfg>;
  const auto all = materialparameterdb::parametersOf<MaterialT>();
  CHECK(initializer::missingMaterialParameters<MaterialT>(all).empty());
  for (const auto& name : all) {
    CAPTURE(name);
    auto supplied = all;
    supplied.erase(name);
    // an elastic material without a shear modulus is an acoustic one, and so is an acoustic
    // material that attenuates without its quality factor
    const bool isAcoustic =
        std::is_constructible_v<MaterialT, model::AcousticMaterial> &&
        supplied == materialparameterdb::parametersOf<model::AcousticMaterial>();
    const auto expected = isAcoustic ? std::vector<std::string>{} : std::vector<std::string>{name};
    CHECK(initializer::missingMaterialParameters<MaterialT>(supplied) == expected);
  }
}

TEST_CASE_TEMPLATE("A material file of an elastic or acoustic material does for the others",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using MaterialT = model::MaterialOf<Cfg>;
  // what other models need may be there as well
  auto elastic = materialparameterdb::parametersOf<model::ElasticMaterial>();
  elastic.insert("plastCo");
  if constexpr (std::is_constructible_v<MaterialT, model::ElasticMaterial>) {
    CHECK(initializer::missingMaterialParameters<MaterialT>(elastic).empty());
  }
  if constexpr (std::is_constructible_v<MaterialT, model::AcousticMaterial>) {
    CHECK(initializer::missingMaterialParameters<MaterialT>(
              materialparameterdb::parametersOf<model::AcousticMaterial>())
              .empty());
  }
}

TEST_CASE_TEMPLATE("A material file gives relaxation mechanisms instead of quality factors",
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using MaterialT = model::MaterialOf<Cfg>;
  CHECK_FALSE(
      initializer::hasTooManyMechanisms<MaterialT>(materialparameterdb::parametersOf<MaterialT>()));
  if constexpr (requires { MaterialT::mechanisms; }) {
    using Mechanisms = decltype(MaterialT::mechanisms);
    const auto missing = [](const std::set<std::string>& supplied) {
      return initializer::missingMaterialParameters<MaterialT>(supplied);
    };
    auto supplied = materialparameterdb::parametersOf<MaterialT>();
    supplied.erase("Qp");
    supplied.erase("Qs");
    // the coefficients come after the frequencies, and are enough
    const auto names = Mechanisms::names();
    const auto coefficients = names.begin() + MaterialT::Mechanisms;
    supplied.insert(coefficients, names.end());
    CHECK(missing(supplied).empty());
    CHECK(initializer::suppliedOptionalParameters<MaterialT>(supplied).empty());

    // each of them is needed, as is each frequency with one of them
    auto incomplete = supplied;
    incomplete.erase(names.back());
    CHECK(missing(incomplete) == std::vector{names.back()});
    auto withFrequencies = supplied;
    withFrequencies.insert(names.front());
    CHECK(missing(withFrequencies) == std::vector<std::string>(names.begin() + 1, coefficients));
    withFrequencies.insert(names.begin(), coefficients);
    CHECK(missing(withFrequencies).empty());

    // quality factors can be there as well
    supplied.insert("Qp");
    CHECK(missing(supplied).empty());
    CHECK(initializer::suppliedOptionalParameters<MaterialT>(supplied) ==
          std::vector<std::string>{"Qp"});

    // no mechanism goes unnoticed
    CHECK_FALSE(initializer::hasTooManyMechanisms<MaterialT>(withFrequencies));
    supplied.insert("Yp_" + std::to_string(MaterialT::Mechanisms + 1));
    CHECK(initializer::hasTooManyMechanisms<MaterialT>(supplied));
  }
}

} // namespace seissol::unit_test
