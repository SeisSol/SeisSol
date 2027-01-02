// SPDX-FileCopyrightText: 2027 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Core/Data/ParameterReader.h"
#include "Core/Geometry/BoxMesh.h"
#include "Simulation/InitProcedure/CubeGenerator.h"
#include "Simulation/Parameters/CubeGeneratorParameters.h"

#include <array>
#include <cstddef>
#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

/// The box of the cube generator with the fields `fields` in its section.
inline geometry::BoxMeshSpec readCubeGeneratorBox(const std::string& fields) {
  initializer::parameters::ParameterReader reader(
      YAML::Load("cubegenerator: {" + fields + "}"), "", false);
  return initializer::initprocedure::cubeGeneratorBox(
      initializer::parameters::readCubeGeneratorParameters(&reader));
}

TEST_CASE("The cube generator: cubes of the same size, by their number" *
          doctest::test_suite("initializer")) {
  const auto box = readCubeGeneratorBox(
      "cubex: 4, cubey: 6, cubez: 3, cubes: 12, cubetz: -6, cubeminz: 5, cubemaxz: 1");
  CHECK(box.cubes == std::array<std::size_t, 3>{4, 6, 3});
  CHECK(box.periodic == std::array<bool, 3>{true, true, false});
  CHECK(box.origin[2] == -12);
  CHECK(box.planes[0].empty());
  CHECK(box.faults.empty());
  CHECK_FALSE(box.mirrored);

  // a fault has to lie on the grid planes of such a box
  const auto faulted = readCubeGeneratorBox("cubex: 4, cubey: 6, cubez: 3, cubes: 12, cubefaultx: "
                                            "-3 6, cubefaulty: 2, cubefaultz: -2 6, cubefaulttag: "
                                            "65");
  CHECK(faulted.mirrored);
  REQUIRE(faulted.faults.size() == 1);
  CHECK(faulted.faults[0].tag == 65);
  CHECK(faulted.faults[0].planes ==
        std::array<std::array<std::size_t, 2>, 3>{{{1, 4}, {4, 4}, {1, 3}}});
}

TEST_CASE("The cube generator: cubes that grow away from the fault" *
          doctest::test_suite("initializer")) {
  const auto box = readCubeGeneratorBox(
      "cubeminx: 5, cubemaxx: 5, cubeminy: 5, cubemaxy: 5, cubeminz: 5, cubemaxz: 1, cubesx: 70, "
      "cubesy: 50, cubesz: 32, cubetz: -16, cubeh: 1.5, cubegrowth: 1.4, cubefaultx: -15 15, "
      "cubefaulty: 0, cubefaultz: -15 0");
  CHECK(box.cubes == std::array<std::size_t, 3>{32, 14, 16});
  CHECK(geometry::boxCellCount(box) == 6 * 32 * 14 * 16);
  REQUIRE(box.faults.size() == 1);
  CHECK(box.faults[0].tag == 3);
  CHECK(box.faults[0].planes ==
        std::array<std::array<std::size_t, 2>, 3>{{{6, 26}, {7, 7}, {6, 16}}});
  // the cubes on both sides of the fault are alike
  const auto& planes = box.planes[1];
  CHECK(planes[8] == doctest::Approx(1.5));
  CHECK(planes[6] == doctest::Approx(-1.5));
}

} // namespace seissol::unit_test
