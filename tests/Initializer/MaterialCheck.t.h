// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Equations/Datastructures.h"
#include "Initializer/MaterialCheck.h"
#include "Reader/Scripting/DataTable.h"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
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

} // namespace seissol::unit_test::material_check
