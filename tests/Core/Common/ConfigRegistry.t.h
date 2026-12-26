// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Common/Typedefs.h"
#include "Features/DynamicRupture/Misc.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "Simulation/ConfigLayout.h"
#include "TestHelper.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace seissol::unit_test {

using namespace seissol;

TEST_CASE("Built configurations" * doctest::test_suite("common")) {
  REQUIRE(builtConfigCount() > 0);
  CHECK(defaultConfig() < builtConfigCount());

  SUBCASE("Every configuration of the generated code is built under its id") {
    forEachConfig([](auto cfg) {
      using Cfg = decltype(cfg);
      const auto id = configIdOf<Cfg>();
      CAPTURE(id);
      CHECK(configValue(id) == Cfg::Value);
      CHECK(findConfig(Cfg::Value) == id);
      CHECK(findConfig(configName(Cfg::Value)) == id);
    });
  }

  SUBCASE("Nothing else is found") {
    auto other = configValue(defaultConfig());
    other.convergenceOrder += 10;
    CHECK_FALSE(findConfig(other).has_value());
    CHECK_FALSE(findConfig(configName(other)).has_value());
    CHECK_FALSE(findConfig("not-a-configuration").has_value());
  }

  SUBCASE("The layout matches the generated code") {
    forEachConfig([](auto cfg) {
      using Cfg = decltype(cfg);
      CAPTURE(configIdOf<Cfg>());
      const auto& layout = configLayout(configIdOf<Cfg>());
      const auto order = Cfg::ConvergenceOrder;
      CHECK(layout.config == Cfg::Value);
      CHECK(layout.solver == Cfg::Solver);
      CHECK(configSolver(configIdOf<Cfg>()) == Cfg::Solver);
      CHECK(layout.numQuantities == model::MaterialOf<Cfg>::NumQuantities);
      CHECK(layout.velocityOffset == model::MaterialOf<Cfg>::VelocityOffset);
      CHECK(layout.numBasisFunctions == order * (order + 1) * (order + 2) / 6);
      CHECK(layout.basisFunctionDimension == multisim::BasisDim<Cfg>);
      CHECK(layout.dofsSize == tensor::Q<Cfg>::size());
      // (the unknowns of a cell may hold fewer quantities than the material, e.g. when a solver
      // stores the anelastic ones apart)
      const auto storedQuantities = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg> + 1];
      CHECK(storedQuantities <= layout.numQuantities);
      CHECK(layout.dofsSize >= layout.numBasisFunctions * storedQuantities * Cfg::NumSimulations);
      CHECK(layout.drNumPoints == dr::misc::NumBoundaryGaussPoints<Cfg>);
      CHECK(layout.drNumPaddedPoints == dr::misc::NumPaddedPoints<Cfg>);
      CHECK(layout.drNumPaddedPoints >= layout.drNumPoints * Cfg::NumSimulations);
      CHECK(layout.drNumQuantities == dr::misc::NumQuantities<Cfg>);
      CHECK(layout.drNumTimePoints == dr::misc::TimeSteps<Cfg>);
    });
  }

  SUBCASE("Every layout agrees with the kernels of its id in runtime.h") {
    for (std::size_t other = 0; other < builtConfigCount(); ++other) {
      const auto config = static_cast<ConfigId>(other);
      CAPTURE(config);
      const auto& layout = configLayout(config);

      const auto* dofs = runtime::init::Q::descriptor(config);
      REQUIRE(dofs != nullptr);
      CHECK(yateto::sizeOf(dofs->datatype) == sizeOfRealType(layout.config.precision));
      CHECK(dofs->size == layout.dofsSize);
      CHECK(dofs->shape[layout.basisFunctionDimension] == layout.numBasisFunctions);

      const auto* face = runtime::init::QInterpolated::descriptor(config);
      REQUIRE(face != nullptr);
      CHECK(face->shape[layout.basisFunctionDimension] == layout.drNumPoints);
      CHECK(face->shape[layout.basisFunctionDimension + 1] == layout.drNumQuantities);
      // a layout rule pads the tensor as a whole as well, beyond its last column
      CHECK(face->size >= layout.drNumPaddedPoints * layout.drNumQuantities);
    }
  }

  SUBCASE("Every built configuration is described, and what they share") {
    const auto description = describeBuiltConfigs();
    for (std::size_t other = 0; other < builtConfigCount(); ++other) {
      CHECK(description.find(configName(configValue(static_cast<ConfigId>(other)))) !=
            std::string::npos);
    }
    CHECK(description.find(std::string(drQuadRuleName(builtDRQuadRule()))) != std::string::npos);
    CHECK(description.find(std::string(basisName(builtBasis()))) != std::string::npos);
  }

  SUBCASE("Configurations of one material share their solver") {
    for (std::size_t first = 0; first < builtConfigCount(); ++first) {
      for (std::size_t second = 0; second < builtConfigCount(); ++second) {
        const auto& lhs = configLayout(static_cast<ConfigId>(first));
        const auto& rhs = configLayout(static_cast<ConfigId>(second));
        if (lhs.config.materialType == rhs.config.materialType) {
          CHECK(lhs.solver == rhs.solver);
        }
      }
    }
  }
}

TEST_CASE(
    "The default configuration is the one SEISSOL_CONFIGURATION names and otherwise the first" *
    doctest::test_suite("common")) {
  const auto last = static_cast<ConfigId>(builtConfigCount() - 1);

  SUBCASE("named, spelled as in a parameter file") {
    auto name = configName(configValue(last));
    for (auto& character : name) {
      character = static_cast<char>(std::toupper(static_cast<unsigned char>(character)));
    }
    const ScopedEnvironment environment("SEISSOL_CONFIGURATION", " " + name + " ");
    CHECK(environmentConfig() == last);
    CHECK(defaultConfig() == last);
  }

  SUBCASE("not set") {
    const ScopedEnvironment environment("SEISSOL_CONFIGURATION", std::nullopt);
    CHECK_FALSE(environmentConfig().has_value());
    CHECK(defaultConfig() == 0);
  }
}

TEST_CASE("The companions of a configuration and the configuration of a cell" *
          doctest::test_suite("common")) {
  for (ConfigId id = 0; id < builtConfigCount(); ++id) {
    const auto& value = configValue(id);
    CAPTURE(configName(value));
    const auto base = baseConfig(id);
    CHECK(configValue(base).variant == OperatorVariant::Standard);
    CHECK(baseConfig(base) == base);
    auto ofBase = value;
    ofBase.variant = OperatorVariant::Standard;
    CHECK(configValue(base) == ofBase);

    // the companions, each found under its variant and with the fields of its base
    for (const auto variant :
         {OperatorVariant::Standard, OperatorVariant::Nodal, OperatorVariant::Curved}) {
      const auto companion = findCompanion(id, variant);
      if (variant == OperatorVariant::Standard) {
        CHECK(companion == base);
      }
      if (companion.has_value()) {
        auto expected = ofBase;
        expected.variant = variant;
        CHECK(configValue(companion.value()) == expected);
        CHECK(baseConfig(companion.value()) == base);
      }
    }

    // a cell takes the companion of what it needs, or the next one that forms the operator at the
    // samples as well; the base where it needs none
    const auto nodal = findCompanion(base, OperatorVariant::Nodal);
    const auto curved = findCompanion(base, OperatorVariant::Curved);
    CHECK(variantConfig(base, OperatorVariant::Standard) == base);
    CHECK(variantConfig(base, OperatorVariant::Nodal) == nodal.value_or(curved.value_or(base)));
    CHECK(variantConfig(base, OperatorVariant::Curved) == curved.value_or(nodal.value_or(base)));

    // a mesh group of the configuration: what its cells compute in, and every configuration they
    // may compute in, the configuration first; a companion named for a group is the least its
    // cells compute in
    initializer::parameters::RunConfigs runConfigs;
    runConfigs.config = id;
    const auto all = runConfigs.configsWithCompanions();
    REQUIRE_FALSE(all.empty());
    CHECK(all.front() == id);
    for (const auto variant :
         {OperatorVariant::Standard, OperatorVariant::Nodal, OperatorVariant::Curved}) {
      const auto cell = runConfigs.configOfCell(0, static_cast<std::uint8_t>(variant));
      CHECK(cell == variantConfig(base, std::max(variant, value.variant)));
      CHECK(std::ranges::find(all, cell) != all.end());
    }
    CHECK(runConfigs.configOfCell(0, 0) == id);
    for (std::size_t i = 0; i < all.size(); ++i) {
      CHECK(baseConfig(all[i]) == base);
      for (std::size_t j = 0; j < i; ++j) {
        CHECK(all[i] != all[j]);
      }
    }
  }
}

TEST_CASE("A cell finds the configurations of the lower orders of a run" *
          doctest::test_suite("common")) {
  for (ConfigId id = 0; id < builtConfigCount(); ++id) {
    const auto& value = configValue(id);
    CAPTURE(configName(value));
    CHECK(findOrder(id, value.convergenceOrder) == id);

    // the run names the orders from the highest to the lowest, and higher ones as well
    initializer::parameters::RunConfigs runConfigs;
    runConfigs.config = id;
    CHECK(runConfigs.lowerConfigs(id).empty());
    std::vector<ConfigId> expected;
    for (std::size_t order = 12; order > 0; --order) {
      const auto found = findOrder(id, order);
      if (!found.has_value()) {
        continue;
      }
      auto ofOrder = value;
      ofOrder.convergenceOrder = order;
      CHECK(configValue(found.value()) == ofOrder);
      runConfigs.lowerOrders.orders.push_back(order);
      // one without a companion that the configuration has cannot take all of its cells
      const bool complete = std::ranges::all_of(
          std::array{OperatorVariant::Nodal, OperatorVariant::Curved}, [&](auto variant) {
            return findCompanion(found.value(), variant).has_value() ||
                   !findCompanion(id, variant).has_value();
          });
      if (order < value.convergenceOrder && complete) {
        expected.insert(expected.begin(), found.value());
      }
    }
    CHECK(runConfigs.lowerConfigs(id) == expected);

    // the cells of a lower order take the companion they need of that one
    const auto all = runConfigs.configsWithCompanions();
    const auto chosen = runConfigs.configs();
    CHECK(chosen.front() == id);
    CHECK(chosen.size() == expected.size() + 1);
    for (const auto lower : expected) {
      const auto order = static_cast<std::uint8_t>(configValue(lower).convergenceOrder);
      CHECK(runConfigs.configOfCell(0, 0, order) == lower);
      CHECK(std::ranges::find(chosen, lower) != chosen.end());
      for (const auto variant : {OperatorVariant::Nodal, OperatorVariant::Curved}) {
        const auto cell = runConfigs.configOfCell(0, static_cast<std::uint8_t>(variant), order);
        CHECK(cell == variantConfig(baseConfig(lower), std::max(variant, value.variant)));
        CHECK(std::ranges::find(all, cell) != all.end());
      }
    }
  }
}

} // namespace seissol::unit_test
