// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Equations/Datastructures.h"
#include "Expr/Backend.h"
#include "Expr/Program.h"
#include "Expr/SderivFrontend.h"
#include "Initializer/MaterialCheck.h"
#include "Initializer/ParameterDB.h"
#include "Model/MaterialType.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <random>
#include <set>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::unit_test::material_check {

/// A table of `count` points, x of the point i being i + 0.25 and its group 10 i, as a material is
/// evaluated at; `rho` as an output, which the message leaves to the material.
inline reader::scripting::DataTable points(std::size_t count, std::vector<double>& rho) {
  reader::scripting::DataTable table(count);
  table.bindComputed("x", [](std::size_t point) { return static_cast<double>(point) + 0.25; });
  table.bindConstant("y", 4760209.9364);
  table.bindConstant("z", -1000.0);
  table.bindComputed("group",
                     [](std::size_t point) { return 10 * static_cast<std::int32_t>(point); });
  table.bindConstant("sim", std::int32_t{0});
  rho.resize(count);
  table.bindView("rho", reader::scripting::Direction::Out, rho.data());
  return table;
}

TEST_CASE("Material check: the message about an elastic material" *
          doctest::test_suite("initializer")) {
  std::vector<double> rho;
  const auto table = points(6, rho);

  std::vector<model::ElasticMaterial> materials(6,
                                                model::ElasticMaterial({2700.0, 3.0e10, 3.2e10}));
  CHECK(initializer::describeViolation(materials, table, "material.yaml").empty());

  // the first one is described, all are counted, whatever condition they do not meet
  materials[2].rho = -21640.0;
  materials[4].mu = std::numeric_limits<double>::quiet_NaN();
  materials[5].rho = 0.0;
  CHECK(initializer::describeViolation(materials, table, "material.yaml") ==
        "The material file material.yaml gives no valid elastic material at x = 2.25, "
        "y = 4760209.936, z = -1000, group = 20: 0 < rho < inf does not hold for rho = -21640, "
        "mu = 3e+10, lambda = 3.2e+10. 3 of the 6 points of this rank have no valid material.");

  // three cells of two points each
  materials.resize(3);
  CHECK(initializer::describeViolation(materials, table, "material.yaml", 2) ==
        "The material file material.yaml gives no valid elastic material on average over the cell "
        "with the point x = 4.25, y = 4760209.936, z = -1000, group = 40: 0 < rho < inf does not "
        "hold for rho = -21640, mu = 3e+10, lambda = 3.2e+10. 1 of the 3 cells of this rank have "
        "no valid material.");

  CHECK(
      initializer::describeViolation(std::vector<model::ElasticMaterial>{}, table, "material.yaml")
          .empty());
}

TEST_CASE("Material check: the message names the parameters a file may leave out" *
          doctest::test_suite("initializer")) {
  std::vector<double> rho;
  const auto table = points(1, rho);
  std::vector<model::PoroElasticMaterial> materials{model::PoroElasticMaterial(
      std::vector<double>{2.0e10, 2080.0, 5.28e9, 6.40e9, 0.4, 6.0e-13, 2.0, 2.5e9, 1040.0, 0.0})};
  CHECK(initializer::describeViolation(materials, table, "material.yaml").empty());

  materials[0].interfaceConductance = -1.0;
  const auto message = initializer::describeViolation(materials, table, "material.yaml");
  CAPTURE(message);
  CHECK(message.find("no valid poroelastic material at x = 0.25") != std::string::npos);
  CHECK(message.find(": 0 <= interface_conductance does not hold for rho = 2080") !=
        std::string::npos);
  CHECK(message.find(", interface_conductance = -1. 1 of the 1 points") != std::string::npos);
}

/// The parameters of `MaterialT` in a material file, those it may leave out last.
template <typename MaterialT>
std::vector<std::pair<std::string, double MaterialT::*>> parametersOf() {
  std::vector<std::pair<std::string, double MaterialT::*>> parameters;
  parameters.reserve(MaterialT::ParameterList.size());
  for (const auto& parameter : MaterialT::ParameterList) {
    parameters.emplace_back(parameter.first, parameter.second);
  }
  if constexpr (requires { MaterialT::OptionalParameterMap; }) {
    for (const auto& parameter : MaterialT::OptionalParameterMap) {
      parameters.emplace_back(parameter.first, parameter.second);
    }
  }
  return parameters;
}

/// Compares the checks addConditions() gives a program with the conditions of the material: for
/// `count` materials, `typical` with some parameters replaced, the first check that does not hold
/// is the condition that is violated.
template <typename MaterialT>
void checkConditions(const MaterialT& typical, std::size_t count) {
  constexpr double Infinity = std::numeric_limits<double>::infinity();
  const std::string onlyRun = "real wave speeds in all directions";
  const auto parameters = parametersOf<MaterialT>();

  std::string inputs;
  std::string outputs;
  for (std::size_t i = 0; i < parameters.size(); ++i) {
    inputs += (i == 0 ? "in a" : ", a") + std::to_string(i);
    outputs += "out " + parameters[i].first + " = a" + std::to_string(i) + "\n";
  }
  auto program = expr::compileSderivModule(inputs + "\n" + outputs);
  CHECK(initializer::addConditions(program, MaterialT::Type) ==
        (MaterialT::Type != model::MaterialType::Anisotropic));

  // the values a condition may turn at
  std::mt19937 random(MaterialT::Quantities.size() + parameters.size());
  const auto below = [&](std::size_t bound) { return random() % bound; };
  std::vector<double> special{0.0,
                              -0.0,
                              1.0,
                              std::nextafter(1.0, 2.0),
                              -1.0,
                              Infinity,
                              -Infinity,
                              std::numeric_limits<double>::quiet_NaN()};
  if (IeeeByDefault) {
    // where the conditions of the material overflow or lose a number otherwise
    special.push_back(std::numeric_limits<double>::min());
    special.push_back(std::numeric_limits<double>::denorm_min());
    special.push_back(std::numeric_limits<double>::max());
    special.push_back(std::numeric_limits<double>::lowest());
  }
  std::vector<MaterialT> materials(count, typical);
  for (std::size_t m = 1; m < count; ++m) {
    // one or two parameters, or any number of them
    const std::size_t changes = below(4) == 0 ? below(parameters.size() + 1) : 1 + below(2);
    for (std::size_t change = 0; change < changes; ++change) {
      const auto pointer = parameters[below(parameters.size())].second;
      const auto other = parameters[below(parameters.size())].second;
      switch (below(5)) {
      case 0:
        materials[m].*pointer *= -1.0;
        break;
      case 1:
        // of the size of another one, where a condition compares the two
        materials[m].*pointer = -2.0 * materials[m].*other;
        break;
      case 2:
        materials[m].*pointer *= std::ldexp(1.0, static_cast<int>(below(80)) - 40);
        break;
      default:
        materials[m].*pointer = special[below(special.size())];
      }
    }
  }

  std::vector<double> values;
  for (const auto& parameter : parameters) {
    for (const auto& material : materials) {
      values.push_back(material.*parameter.second);
    }
  }
  std::vector<std::string> names;
  std::vector<expr::NodeId> roots;
  for (const auto& check : program.checks()) {
    names.push_back("$" + std::to_string(names.size()));
    roots.push_back(check.root);
  }
  reader::datafield::GridStore grids;
  const auto holds = expr::interpretValues(program.withRoots(names, roots), grids, values, count);

  std::set<std::string> seen;
  std::size_t different = 0;
  for (std::size_t m = 0; m < count; ++m) {
    std::string first;
    for (std::size_t c = 0; c < roots.size() && first.empty(); ++c) {
      if (holds[c * count + m] == 0) {
        first = program.checks()[c].message;
      }
    }
    const std::string condition(materials[m].violatedCondition());
    seen.insert(condition);
    if (first != (condition == onlyRun ? "" : condition) && different++ == 0) {
      for (const auto& parameter : parameters) {
        MESSAGE(parameter.first << " = " << materials[m].*parameter.second);
      }
      CHECK(first == condition);
    }
  }
  CHECK(different == 0);
  // the materials violate every condition, and none
  for (const auto& check : program.checks()) {
    CAPTURE(check.message);
    CHECK(seen.count(check.message) == 1);
  }
  CHECK(seen.count("") == 1);
}

TEST_CASE("Material check: the conditions on a material as checks of a program" *
          doctest::test_suite("initializer")) {
  const model::ElasticMaterial rock({2700.0, 3.0e10, 3.2e10});
  const model::AcousticMaterial water({1000.0, 2.2e9});
  checkConditions(rock, 20000);
  checkConditions(water, 20000);

  model::ViscoElasticMaterial<3> viscous(rock);
  viscous.qp = 100.0;
  viscous.qs = 50.0;
  checkConditions(viscous, 20000);
  model::ViscoAcousticMaterial<3> viscousWater(water);
  viscousWater.qp = 100.0;
  checkConditions(viscousWater, 20000);

  // bulk_solid, rho, lambda, mu, porosity, permeability, tortuosity, bulk_fluid, rho_fluid and
  // viscosity
  model::PoroElasticMaterial sandstone(std::vector<double>{
      2.0e10, 2080.0, 5.28e9, 6.40e9, 0.4, 6.0e-13, 2.0, 2.5e9, 1040.0, 1.0e-3});
  sandstone.interfaceConductance = 1.0e-9;
  checkConditions(sandstone, 60000);

  // the last condition on it, the speeds of its waves, is tested by the run alone
  checkConditions(model::AnisotropicMaterial(rock), 5000);
}

TEST_CASE("Material check: a material file may leave out a parameter with a condition" *
          doctest::test_suite("initializer")) {
  auto program = expr::compileSderivModule(
      "in x\nout rho = 2080.0\nout mu = x\nout lambda = 5.28e9\nout bulk_solid = 2.0e10\n"
      "out porosity = 0.4\nout permeability = 6.0e-13\nout tortuosity = 2.0\n"
      "out bulk_fluid = 2.5e9\nout rho_fluid = 1040.0\nout viscosity = 0.0\n"
      "check x > 0, \"its own\"\n");
  CHECK(initializer::addConditions(program, model::MaterialType::Poroelastic));
  // its own checks come first
  REQUIRE(program.checks().size() == 13);
  CHECK(program.checks().front().message == "its own");
  for (const auto& check : program.checks()) {
    CHECK(check.message.find("interface_conductance") == std::string::npos);
  }
}

TEST_CASE_TEMPLATE_DEFINE("Material check: what a run asks a material file for",
                          Cfg,
                          MaterialSourceAskedFor) {
  using MaterialT = model::MaterialOf<Cfg>;
  using Names = std::vector<std::string>;
  using Supplied = std::set<std::string>;
  using initializer::materialSourceOf;

  Supplied supplied{"fold"};
  Names wanted;
  for (const auto& parameter : MaterialT::ParameterList) {
    supplied.insert(parameter.first);
    wanted.push_back(parameter.first);
  }
  // its own parameters, also of a file that supplies others, and those a file may leave out if it
  // supplies them
  auto source = materialSourceOf<MaterialT>(supplied);
  REQUIRE(source.has_value());
  CHECK(source.value().type == MaterialT::Type);
  CHECK(source.value().parameters == wanted);
  if constexpr (requires { MaterialT::OptionalParameterMap; }) {
    for (const auto& parameter : MaterialT::OptionalParameterMap) {
      supplied.insert(parameter.first);
      wanted.push_back(parameter.first);
    }
    source = materialSourceOf<MaterialT>(supplied);
    REQUIRE(source.has_value());
    CHECK(source.value().parameters == wanted);
  }

  // or those of a material it can be made of
  if constexpr (std::is_constructible_v<MaterialT, model::ElasticMaterial>) {
    source = materialSourceOf<MaterialT>({"lambda", "mu", "rho"});
    REQUIRE(source.has_value());
    CHECK(source.value().type == model::MaterialType::Elastic);
    CHECK(source.value().parameters == Names{"rho", "mu", "lambda"});
  }
  if constexpr (std::is_constructible_v<MaterialT, model::AcousticMaterial>) {
    source = materialSourceOf<MaterialT>({"lambda", "rho"});
    REQUIRE(source.has_value());
    CHECK(source.value().type == model::MaterialType::Acoustic);
    CHECK(source.value().parameters == Names{"rho", "lambda"});
  }
  CHECK_FALSE(materialSourceOf<MaterialT>({"rho", "vp", "vs"}).has_value());
  CHECK_FALSE(materialSourceOf<MaterialT>({}).has_value());
}
TEST_CASE_TEMPLATE_APPLY(MaterialSourceAskedFor, MaterialConfigs);

} // namespace seissol::unit_test::material_check
