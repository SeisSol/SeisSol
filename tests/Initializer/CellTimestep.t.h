// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Initializer/Parameters/LtsParameters.h"
#include "Initializer/Parameters/ParameterReader.h"
#include "Initializer/TimeStepping/GlobalTimestep.h"

#include <Eigen/Core>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <yaml-cpp/yaml.h>

namespace seissol::unit_test {

namespace celltimesteptest {

inline initializer::parameters::TimeSteppingParameters
    timeSteppingOf(const std::string& discretization) {
  const YAML::Node node = YAML::Load("{discretization: {clusteredlts: 1" + discretization + "}}");
  initializer::parameters::ParameterReader reader(node, "", false);
  return initializer::parameters::readTimeSteppingParameters(&reader);
}

} // namespace celltimesteptest

TEST_CASE("The rule for the time step" * doctest::test_suite("initializer")) {
  using celltimesteptest::timeSteppingOf;
  using initializer::parameters::CflRule;

  SUBCASE("without a CFL number") {
    const auto parameters = timeSteppingOf("");
    CHECK(parameters.cflRule == CflRule::TraceConstant);
    CHECK(parameters.cfl == 0.5);
  }
  SUBCASE("with CFL") {
    const auto parameters = timeSteppingOf(", cfl: 0.4");
    CHECK(parameters.cflRule == CflRule::Insphere);
    CHECK(parameters.cfl == 0.4);
  }
  SUBCASE("with TraceCFL") {
    const auto parameters = timeSteppingOf(", tracecfl: 0.45");
    CHECK(parameters.cflRule == CflRule::TraceConstant);
    CHECK(parameters.cfl == 0.45);
  }
  SUBCASE("with both") {
    const auto parameters = timeSteppingOf(", cfl: 0.4, tracecfl: 0.45");
    CHECK(parameters.cflRule == CflRule::TraceConstant);
    CHECK(parameters.cfl == 0.45);
  }
}

TEST_CASE("The upper limit of the time step" * doctest::test_suite("initializer")) {
  using celltimesteptest::timeSteppingOf;

  // the same for each material: what its relaxation allows, is a limit of its cells
  CHECK(timeSteppingOf("").maxTimestepWidth == 5000);
  CHECK(timeSteppingOf(", fixtimestep: 2.5").maxTimestepWidth == 2.5);
}

TEST_CASE("The time step of a cell" * doctest::test_suite("initializer")) {
  using initializer::parameters::CflRule;

  // a regular tetrahedron with the edge length 2 sqrt(2): height 4 / sqrt(3), insphere radius
  // 1 / sqrt(3)
  const std::array<Eigen::Vector3d, 4> regular{Eigen::Vector3d(1, 1, 1),
                                               Eigen::Vector3d(1, -1, -1),
                                               Eigen::Vector3d(-1, 1, -1),
                                               Eigen::Vector3d(-1, -1, 1)};
  constexpr double Insphere = std::numbers::inv_sqrt3;
  constexpr double Infinite = 1e30;

  initializer::parameters::TimeSteppingParameters parameters;
  parameters.cfl = 0.5;

  SUBCASE("by the insphere") {
    parameters.cflRule = CflRule::Insphere;
    const initializer::CellTimestep cellTimestep(parameters, 4);
    CHECK(cellTimestep(regular, 3, Infinite) == doctest::Approx(Insphere / 7 / 3));
    CHECK(cellTimestep(regular, 3, 1e-3) == 1e-3);
  }

  SUBCASE("by the trace constant") {
    parameters.cflRule = CflRule::TraceConstant;
    // linear functions: the trace constant is 5 / r here
    const initializer::CellTimestep cellTimestep(parameters, 2);
    CHECK(cellTimestep(regular, 3, Infinite) == doctest::Approx(1.9 * Insphere / 5 / 3));
    CHECK(cellTimestep(regular, 3, 1e-3) == 1e-3);

    // twice as large
    auto large = regular;
    for (auto& vertex : large) {
      vertex = 2 * vertex + Eigen::Vector3d(5, 6, 7);
    }
    CHECK(cellTimestep(large, 3, Infinite) ==
          doctest::Approx(2 * cellTimestep(regular, 3, Infinite)));

    // flat, with two vertices close to each other: the trace constant is (4 + sqrt(6)) / r
    const std::array<Eigen::Vector3d, 4> blade{Eigen::Vector3d(0, 0, -1e-6),
                                               Eigen::Vector3d(0, 0, 1e-6),
                                               Eigen::Vector3d(1, 0, 0),
                                               Eigen::Vector3d(0, 1, 0)};
    CHECK(cellTimestep(blade, 3, Infinite) ==
          doctest::Approx(1.9 * 1e-6 / (4 + std::sqrt(6.0)) / 3).epsilon(1e-4));

    // without volume
    const std::array<Eigen::Vector3d, 4> flat{Eigen::Vector3d(0, 0, 0),
                                              Eigen::Vector3d(1, 1, 0),
                                              Eigen::Vector3d(1, 0, 0),
                                              Eigen::Vector3d(0, 1, 0)};
    CHECK(cellTimestep(flat, 3, Infinite) == 0);
  }
}

} // namespace seissol::unit_test
