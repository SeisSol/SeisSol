// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/ConfigRegistry.h"
#include "Expr/Program.h"
#include "Expr/SderivFrontend.h"
#include "Physics/ScriptDomain.h"

#include <cstddef>
#include <limits>
#include <optional>
#include <string>
#include <vector>

namespace seissol::unit_test::script_domain {

using expr::ComputeType;

/// The messages of the checks of the module `source` that a run on `domain` still tests, computed
/// in `types`, with the parameters of the material of configuration `material`.
inline std::vector<std::string> tested(const std::string& source,
                                       const physics::ScriptDomain& domain,
                                       const std::vector<ComputeType>& types = {ComputeType::F64},
                                       std::optional<ConfigId> material = std::nullopt) {
  const auto program = expr::compileSderivModule(source);
  const auto rest = domain.withoutProven(program, "test", types, material);
  // nothing else changes
  CHECK(rest.outputs().size() == program.outputs().size());
  CHECK(rest.inputs().size() == program.inputs().size());
  CHECK(rest.computeType() == program.computeType());
  std::vector<std::string> messages;
  for (const auto& check : rest.checks()) {
    messages.push_back(check.message);
  }
  return messages;
}

using Messages = std::vector<std::string>;

TEST_CASE("ScriptDomain: a check that holds at every point of the run is not tested" *
          doctest::test_suite("physics")) {
  physics::ScriptDomain domain;
  const std::string source = "in x, y, z, t, dt, v1\n"
                             "check x > -2000 and x < 2000, \"x\"\n"
                             "check y * y < 1e7, \"y\"\n"
                             "check z > -1500, \"z\"\n"
                             "check t < 20, \"t\"\n"
                             "check dt >= 0 and dt < 20, \"dt\"\n"
                             "check v1 < 100, \"v1\"\n"
                             "out def u = x + y + z + t + dt + v1\n";
  // nothing is known before the mesh is read
  CHECK(tested(source, domain) == Messages{"x", "y", "z", "t", "dt", "v1"});
  domain.setBox({-1000, 1000, -3000}, {1500, 3000, 200});
  CHECK(tested(source, domain) == Messages{"z", "t", "dt", "v1"});
  domain.setEndTime(12);
  // the solution may be anything; and z is below -1500 somewhere in the box
  CHECK(tested(source, domain) == Messages{"z", "v1"});
  domain.setEndTime(20);
  CHECK(tested(source, domain) == Messages{"z", "t", "dt", "v1"});
  // a check that always fails is tested as well: the run says where
  CHECK(tested("in x\ncheck x > 5000, \"beyond\"\nout def u = x\n", domain) == Messages{"beyond"});
  // and a program without checks is itself
  CHECK(tested("in x\nout def u = x\n", domain).empty());
  CHECK(tested("in x\ncheck x < 2000, \"x\"\nout def u = x\n", domain, {}) == Messages{"x"});
}

TEST_CASE("ScriptDomain: a point may lie beyond the vertices, by a rounding" *
          doctest::test_suite("physics")) {
  physics::ScriptDomain domain;
  domain.setBox({-1000, -1000, -3000}, {1000, 1000, 0});
  domain.setEndTime(10);
  CHECK(tested("in x, z, t\n"
               "check x <= 1000, \"the last vertex\"\n"
               "check z <= 0, \"the surface\"\n"
               "check t <= 10, \"the end\"\n"
               "check x <= 1000.1 and z <= 0.1 and t <= 10.1, \"with some room\"\n"
               "check t >= 0, \"the start\"\n"
               "out def u = x + z + t\n",
               domain) == Messages{"the last vertex", "the surface", "the end"});
  // an axis without a box: a mesh without a vertex
  physics::ScriptDomain none;
  constexpr double Inf = std::numeric_limits<double>::infinity();
  none.setBox({Inf, Inf, Inf}, {-Inf, -Inf, -Inf});
  CHECK(tested("in x\ncheck x < 0 or x > 0 or x == 0, \"x\"\nout def u = x\n", none) ==
        Messages{"x"});
}

TEST_CASE("ScriptDomain: the parameters of the material are those of the configuration" *
          doctest::test_suite("physics")) {
  physics::ScriptDomain domain;
  domain.setParameter(0, "rho", 2600, 2700);
  domain.setParameter(0, "mu", 0, 3e10);
  domain.setParameter(1, "rho", 1000, 1000);
  // one that is not a number in some cell, as the run gives it
  constexpr double Inf = std::numeric_limits<double>::infinity();
  domain.setParameter(1, "mu", Inf, -Inf);
  const std::string source = "in rho, mu\n"
                             "def speed(modulus, rho) = check rho > 0, \"the density\"\n"
                             "  in sqrt(modulus / rho)\n"
                             "check mu >= 0, \"the modulus\"\n"
                             "check rho != 1000, \"no water\"\n"
                             "out def vs = speed(mu, rho)\n";
  const Messages all{"the modulus", "no water", "the density"};
  CHECK(tested(source, domain, {ComputeType::F64}, 0).empty());
  CHECK(tested(source, domain, {ComputeType::F64}, 1) == Messages{"the modulus", "no water"});
  CHECK(tested(source, domain, {ComputeType::F64}, 2) == all);
  // a script whose `rho` is none of the material
  CHECK(tested(source, domain) == all);
}

TEST_CASE("ScriptDomain: a check holds in every type a script is computed in" *
          doctest::test_suite("physics")) {
  physics::ScriptDomain domain;
  domain.setBox({1, 1, 1}, {2, 2, 2});
  const std::string source =
      "in x\ncheck x * 1e39 < 1e300, \"too large for binary32\"\nout def u = x\n";
  CHECK(tested(source, domain, {ComputeType::F64}).empty());
  CHECK(tested(source, domain, {ComputeType::F32}).size() == 1);
  CHECK(tested(source, domain, {ComputeType::F64, ComputeType::F32}).size() == 1);
  CHECK(tested(source, domain, {ComputeType::F32, ComputeType::F64}).size() == 1);
}

TEST_CASE("ScriptDomain: the time between two calls is the interval of the program" *
          doctest::test_suite("physics")) {
  physics::ScriptDomain domain;
  domain.setEndTime(12);
  const auto source = [](const std::string& interval) {
    return "in t, dt\n" + interval +
           "check dt < 0.2, \"short\"\ncheck dt == 0 or dt > 0.05, \"no shorter\"\n"
           "check t < 20, \"t\"\nout u = t + dt\n";
  };
  CHECK(tested(source(""), domain) == Messages{"short", "no shorter"});
  CHECK(tested(source("every 0.1\n"), domain).empty());
  CHECK(tested(source("every 0.3\n"), domain) == Messages{"short"});
}

TEST_CASE("ScriptDomain: the states of a checkpoint may be anything" *
          doctest::test_suite("physics")) {
  physics::ScriptDomain domain;
  domain.setEndTime(10);
  const std::string source = "in t, v1\n"
                             "state peak = 0\n"
                             "next peak = max(peak, min(abs(v1), 100))\n"
                             "check peak >= 0 and peak <= 100, \"the peak\"\n"
                             "check t >= 0, \"the time\"\n"
                             "out u = peak\n";
  CHECK(tested(source, domain).empty());
  domain.setRestarted();
  CHECK(tested(source, domain) == Messages{"the peak"});
}

} // namespace seissol::unit_test::script_domain
