// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_WAVEPROPAGATION_SETUP_MATERIALVARIATION_T_H_
#define SEISSOL_TESTS_WAVEPROPAGATION_SETUP_MATERIALVARIATION_T_H_

// Which cells take the operators for a material that varies inside them: those in which any of the
// parameters does, whatever its unit is.

#include <doctest.h>

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Data/DataReader.h"
#include "Core/Data/DataTable.h"
#include "Core/Geometry/CellToVertexArray.h"
#include "Core/TimeStepping/LtsParameters.h"
#include "TestConfigs.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/MaterialParameterDB.h"
#include "WavePropagation/Setup/Timesteps.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <type_traits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace materialvariation {

/// A value of the parameter `name` as rocks and the fluids in them have it.
inline double valueOf(const std::string& name) {
  static const std::unordered_map<std::string, double> Values{
      {"rho", 2700.0},    {"mu", 3.2e10},          {"lambda", 3.1e10},   {"Qp", 120.0},
      {"Qs", 60.0},       {"rho_fluid", 1040.0},   {"bulk_solid", 8e10}, {"bulk_fluid", 2.5e9},
      {"porosity", 0.2},  {"permeability", 6e-13}, {"viscosity", 1e-3},  {"tortuosity", 3.0},
      {"c11", 9.5e10},    {"c22", 9.5e10},         {"c33", 9.5e10},      {"c44", 3.2e10},
      {"c55", 3.2e10},    {"c66", 3.2e10},         {"c12", 3.1e10},      {"c13", 3.1e10},
      {"c23", 3.1e10},    {"lambda0", 3.1e10},     {"mu0", 3.2e10},      {"gammaR", 3.6e10},
      {"xi0", -0.75},     {"Cd", 1e-10},           {"eps_xx0", -3e-4},   {"eps_yy0", -2e-4},
      {"eps_zz0", -4e-4}, {"eps_xy0", 5e-5},       {"eps_yz0", 4e-5},    {"eps_xz0", 3e-5}};
  const auto found = Values.find(name);
  return found == Values.end() ? 0.0 : found->second;
}

/// A material file for the MaterialT, in which the parameter `varying` grows by `relative` over a
/// unit of length in the direction x, and which is uniform otherwise.
template <typename MaterialT>
class VaryingModel : public data::DataReader {
  public:
  VaryingModel(std::string varying, double relative)
      : varying_(std::move(varying)), relative_(relative) {
    for (const auto& [name, member] : MaterialT::ParameterMap) {
      outputs_.push_back(name);
    }
  }
  const std::vector<std::string>& inputVars() override { return inputs_; }
  const std::vector<std::string>& outputVars() override { return outputs_; }
  void prepare(const data::DataTable& /*table*/) override {}
  void call(const data::DataTable& table) override {
    std::vector<double> places(table.numPoints());
    for (const auto& entry : table.dataEntries()) {
      if (entry.name == "x") {
        for (std::size_t i = 0; i < table.numPoints(); ++i) {
          places[i] = entry.template getValueAs<double>(i);
        }
      }
    }
    for (const auto& entry : table.dataEntries()) {
      if (entry.direction != data::Direction::In) {
        const double value = valueOf(entry.name);
        const double slope = entry.name == varying_ ? relative_ : 0.0;
        for (std::size_t i = 0; i < table.numPoints(); ++i) {
          entry.setValueAs(i, value * (1.0 + slope * places[i]));
        }
      }
    }
  }

  private:
  std::string varying_;
  double relative_;
  std::vector<std::string> inputs_{"x", "y", "z"};
  std::vector<std::string> outputs_;
};

} // namespace materialvariation

TEST_CASE_TEMPLATE("Two materials differ in any of their parameters, but not by rounding" *
                       doctest::test_suite("initializer"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  using MaterialT = model::MaterialOf<Cfg>;
  // from a permeability in m^2 to a modulus in Pa
  for (const double value : {1e-18, 1e-13, 1e-3, 1.0, 1e11}) {
    CAPTURE(value);
    for (const auto& parameter : MaterialT::ParameterMap) {
      // (a structured binding cannot be captured with Clang 18)
      const auto& name = parameter.first;
      const auto member = parameter.second;
      CAPTURE(name);
      MaterialT first;
      for (const auto& other : MaterialT::ParameterMap) {
        first.*other.second = value;
      }
      auto second = first;
      CHECK_FALSE(initializer::differingParameter(first, second).has_value());
      second.*member = value * (1.0 + 1e-15);
      CHECK_FALSE(initializer::differingParameter(first, second).has_value());
      second.*member = value * (1.0 + 1e-6);
      CHECK(initializer::differingParameter(first, second) == name);
      CHECK(initializer::differingParameter(second, first) == name);
      second.*member = 0.0;
      CHECK(initializer::differingParameter(first, second) == name);
    }
  }
}

TEST_CASE_TEMPLATE("A cell takes the operators for a material in it if one parameter varies" *
                       doctest::test_suite("initializer"),
                   Cfg,
                   SEISSOL_CONFIG_TYPES) {
  // a run names a configuration, whose cells take its companions where they need them
  if (configIdOf<Cfg>() != baseConfig(configIdOf<Cfg>())) {
    return;
  }
  if constexpr (!std::is_void_v<CompanionOf<Cfg, OperatorVariant::Nodal>>) {
    using MaterialT = model::MaterialOf<Cfg>;
    using namespace materialvariation;

    initializer::parameters::RunConfigs runConfigs;
    runConfigs.config = configIdOf<Cfg>();
    initializer::parameters::WavePropagationParameters wavePropagation{};
    wavePropagation.materialNodal = true;
    const std::vector<std::array<std::array<double, Cell::Dim>, Cell::NumVertices>> vertices{
        {{{0.0, 0.0, 0.0}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}}};

    // the variant that the cell needs, and whether its material varies (GlobalTimestep::variants)
    const auto needed = [&](const std::string& varying, double relative) {
      const data::ModelLoader models = [&](const std::string& /*path*/,
                                           const std::vector<std::string>& /*inputs*/) {
        return std::make_unique<VaryingModel<MaterialT>>(varying, relative);
      };
      const auto timesteps = initializer::computeTimesteps(
          initializer::CellToVertexArray::fromVectors(vertices, std::vector<int>{0}),
          runConfigs,
          wavePropagation,
          initializer::parameters::TimeSteppingParameters{},
          false,
          {"varying"},
          models);
      return std::pair(timesteps.variants.at(0) & 3U, (timesteps.variants.at(0) & 4U) != 0);
    };
    const auto standard = static_cast<std::uint8_t>(OperatorVariant::Standard);
    const auto nodal = static_cast<std::uint8_t>(OperatorVariant::Nodal);

    CHECK(needed("none", 0.0) == std::pair<unsigned, bool>(standard, false));
    for (const auto& parameter : MaterialT::ParameterMap) {
      const auto& name = parameter.first;
      CAPTURE(name);
      if (valueOf(name) != 0.0) {
        CHECK(needed(name, 0.01) == std::pair<unsigned, bool>(nodal, true));
        CHECK(needed(name, 1e-15) == std::pair<unsigned, bool>(standard, false));
      }
    }
  }
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_WAVEPROPAGATION_SETUP_MATERIALVARIATION_T_H_
