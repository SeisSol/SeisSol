// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Equations/elastic/Model/Datastructures.h"
#include "Equations/poroelastic/Model/Datastructures.h"
#include "Initializer/Typedefs.h"
#include "Model/ScriptParameters.h"
#include "Physics/GhostState.h"
#include "Physics/InitialField.h"
#include "Physics/ScriptField.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <random>
#include <string>
#include <vector>

namespace seissol::unit_test::script_field {

/// A script written to a file of its own, removed again when done.
class ScriptFile {
  public:
  ScriptFile(const std::string& name, const std::string& content)
      : path_(std::filesystem::temp_directory_path() /
              ("seissol-scriptfield-" + std::to_string(std::random_device{}()) + "-" + name)) {
    std::ofstream(path_) << content;
  }
  ~ScriptFile() { std::filesystem::remove(path_); }
  ScriptFile(const ScriptFile&) = delete;
  ScriptFile& operator=(const ScriptFile&) = delete;
  ScriptFile(ScriptFile&&) = delete;
  ScriptFile& operator=(ScriptFile&&) = delete;

  [[nodiscard]] std::string path() const { return path_.string(); }

  private:
  std::filesystem::path path_;
};

const std::vector<std::string> Quantities{
    "s_xx", "s_yy", "s_zz", "s_xy", "s_yz", "s_xz", "v1", "v2", "v3"};

/// The parameters of an elastic material, as scripts read them.
const std::vector<std::string> Parameters{"rho", "mu", "lambda"};

inline std::vector<std::array<double, 3>> randomPoints(std::size_t count, unsigned seed) {
  std::mt19937 rng(seed);
  std::uniform_real_distribution<double> value(-2.0, 2.0);
  std::vector<std::array<double, 3>> points(count);
  for (auto& point : points) {
    point = {value(rng), value(rng), value(rng)};
  }
  return points;
}

TEST_CASE("ScriptField: a compiled script gives the quantities at any points and times" *
          doctest::test_suite("physics")) {
  const ScriptFile script("field.sderiv",
                          "in x, t, rho, mu, y, lambda, z, sim\n"
                          "out def v1 = sin(x) * cos(t)\n"
                          "out def s_xx = rho * x + mu * y + lambda * z + sim\n");
  const physics::ScriptField field("sderiv:" + script.path(), Quantities, Parameters, 2, true);
  CHECK(field.compiled());

  model::ElasticMaterial material({2.5, 1.5, 3.0});
  CellMaterialData materialData;
  materialData.local = &material;

  // more points than a kernel is bound for, so the call runs in pieces
  const auto points = randomPoints(2500, 1);
  const double time = 0.75;
  std::vector<double> values(points.size() * Quantities.size(), -1.0);
  field.evaluateValues(time, points.data(), points.size(), materialData, values.data());

  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& [x, y, z] = points[i];
    CHECK(values[6 * points.size() + i] ==
          doctest::Approx(std::sin(x) * std::cos(time)).epsilon(1e-14));
    CHECK(values[0 * points.size() + i] ==
          doctest::Approx(2.5 * x + 1.5 * y + 3.0 * z + 2.0).epsilon(1e-14));
    // what the script does not give is zero
    CHECK(values[7 * points.size() + i] == 0.0);
  }
}

TEST_CASE("ScriptField: many threads evaluate at once as one does alone" *
          doctest::test_suite("physics")) {
  const ScriptFile script("threads.sderiv",
                          "in x, y, z, t\n"
                          "out def v2 = exp(-(x*x + y*y + z*z)) * sin(10.0 * t)\n"
                          "out def s_yz = x * y - z * t\n");
  const physics::ScriptField field("sderiv:" + script.path(), Quantities, Parameters, 0, true);

  model::ElasticMaterial material({1.0, 1.0, 2.0});
  CellMaterialData materialData;
  materialData.local = &material;

  constexpr std::size_t Faces = 256;
  constexpr std::size_t PointsPerFace = 21;
  const auto points = randomPoints(Faces * PointsPerFace, 2);
  const std::size_t stride = PointsPerFace * Quantities.size();

  std::vector<double> serial(Faces * stride);
  for (std::size_t face = 0; face < Faces; ++face) {
    field.evaluateValues(0.1 * static_cast<double>(face),
                         points.data() + face * PointsPerFace,
                         PointsPerFace,
                         materialData,
                         serial.data() + face * stride);
  }
  std::vector<double> parallel(Faces * stride);
#pragma omp parallel for schedule(dynamic)
  for (std::size_t face = 0; face < Faces; ++face) {
    field.evaluateValues(0.1 * static_cast<double>(face),
                         points.data() + face * PointsPerFace,
                         PointsPerFace,
                         materialData,
                         parallel.data() + face * stride);
  }
  CHECK(std::memcmp(serial.data(), parallel.data(), serial.size() * sizeof(double)) == 0);
}

TEST_CASE("ScriptField: a script for the initial condition only is accepted until evaluated" *
          doctest::test_suite("physics")) {
  // the mesh group is known to the initial condition, not at a boundary node
  const ScriptFile script("group.sderiv", "in group, x\nout def v1 = group * x\n");
  CHECK_NOTHROW(physics::ScriptField("sderiv:" + script.path(), Quantities, Parameters, 0, true));
}

TEST_CASE("ScriptField: a script reads every parameter of the material" *
          doctest::test_suite("physics")) {
  const ScriptFile script("poro.sderiv",
                          "in porosity, x, viscosity, rho_fluid, bulk_fluid\n"
                          "out def v1 = porosity * x + viscosity\n"
                          "out def s_xx = rho_fluid * bulk_fluid\n");
  const auto parameters = model::scriptParameterNames<model::PoroElasticMaterial>();
  const physics::ScriptField field("sderiv:" + script.path(), Quantities, parameters, 0, true);
  CHECK(field.error().empty());

  model::PoroElasticMaterial material;
  material.porosity = 0.25;
  material.viscosity = 1.0e-3;
  material.rhoFluid = 1000.0;
  material.bulkFluid = 2.2e9;
  CellMaterialData materialData;
  materialData.local = &material;
  const auto points = randomPoints(5, 4);
  std::vector<double> values(points.size() * Quantities.size(), -1.0);
  field.evaluateValues(0.0, points.data(), points.size(), materialData, values.data());
  for (std::size_t i = 0; i < points.size(); ++i) {
    CHECK(values[6 * points.size() + i] ==
          doctest::Approx(0.25 * points[i][0] + 1.0e-3).epsilon(1e-14));
    CHECK(values[0 * points.size() + i] == doctest::Approx(2.2e12).epsilon(1e-14));
  }
}

TEST_CASE("ScriptField: a script that reads what the material does not have says what it has" *
          doctest::test_suite("physics")) {
  const ScriptFile script("unknown.sderiv", "in porosity, x\nout def v1 = porosity * x\n");
  const physics::ScriptField field("sderiv:" + script.path(), Quantities, Parameters, 0, true);
  CHECK(field.error().find("`porosity`") != std::string::npos);
  CHECK(field.error().find("rho, mu, lambda") != std::string::npos);
}

/// The values of `field` in an elastic material, quantity after quantity.
inline std::vector<double> valuesOf(const physics::ScriptField& field,
                                    double time,
                                    const std::vector<std::array<double, 3>>& points) {
  model::ElasticMaterial material({1.0, 1.0, 2.0});
  CellMaterialData materialData;
  materialData.local = &material;
  std::vector<double> values(points.size() * Quantities.size(), -1.0);
  field.evaluateValues(time, points.data(), points.size(), materialData, values.data());
  return values;
}

TEST_CASE("ScriptField: an easi file is the program of the quantities it supplies" *
          doctest::test_suite("physics")) {
  // the dimensions in the order of their names, and a parameter that is no quantity
  const ScriptFile script("field.yaml",
                          "!AffineMap\n"
                          "matrix:\n"
                          "  v3: [0.75, 1.0, 2.0, -0.5]\n"
                          "  other: [1.0, 1.0, 1.0, 1.0]\n"
                          "translation:\n"
                          "  v3: 0.25\n"
                          "  other: 0.0\n");
  const physics::ScriptField field(script.path(), Quantities, Parameters, 0, true);
  CHECK(field.compiled());
  CHECK_FALSE(field.comparedWithEasi());
  CHECK(field.error().empty());
  REQUIRE(field.program()->outputs().size() == 1);

  const auto points = randomPoints(10, 3);
  const double time = 0.5;
  const auto values = valuesOf(field, time, points);
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& [x, y, z] = points[i];
    CHECK(values[8 * points.size() + i] ==
          doctest::Approx(0.75 * time + x + 2.0 * y - 0.5 * z + 0.25).epsilon(1e-14));
    CHECK(values[0 * points.size() + i] == 0.0);
  }
}

TEST_CASE("ScriptField: an easi file that does not read the time" *
          doctest::test_suite("physics")) {
  const ScriptFile script("static.yaml",
                          "!AffineMap\n"
                          "matrix:\n"
                          "  v1: [1.0, 2.0, -0.5]\n"
                          "translation:\n"
                          "  v1: 0.25\n");
  const physics::ScriptField field(script.path(), Quantities, Parameters, 0, false);
  CHECK(field.compiled());
  const auto points = randomPoints(10, 5);
  const auto values = valuesOf(field, 1.0, points);
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& [x, y, z] = points[i];
    CHECK(values[6 * points.size() + i] ==
          doctest::Approx(x + 2.0 * y - 0.5 * z + 0.25).epsilon(1e-14));
  }
}

TEST_CASE("ScriptField: an easi file that asks for the group of a cell is no field" *
          doctest::test_suite("physics")) {
  // easi would take the points of any cell for ones of the group 0
  const ScriptFile script("group.yaml",
                          "!Any\n"
                          "components:\n"
                          "  - !GroupFilter\n"
                          "    groups: [1]\n"
                          "    components: !ConstantMap\n"
                          "      map:\n"
                          "        v1: 1.0\n");
  const physics::ScriptField field(script.path(), Quantities, Parameters, 0, true);
  CHECK(field.error().find("`group`") != std::string::npos);
}

TEST_CASE("ScriptField: an easi file is integrated over a time step as a script is" *
          doctest::test_suite("physics")) {
  const ScriptFile script("step.yaml",
                          "!AffineMap\n"
                          "matrix:\n"
                          "  v1: [0.5, 1.0, 0.0, 0.0]\n"
                          "translation:\n"
                          "  v1: 0.0\n");
  std::vector<std::unique_ptr<physics::InitialField>> fields;
  fields.push_back(
      std::make_unique<physics::ScriptField>(script.path(), Quantities, Parameters, 0, true));
  const auto state =
      physics::AnalyticalGhostState::fromFields(fields, Quantities, Parameters, 1, 2);
  REQUIRE(state != nullptr);
  // the integral of t / 2 + x over [0, 2] at x = 3
  const std::array<double, 3> parameters{1.0, 1.0, 1.0};
  const std::array<double, 3> point{3.0, 0.0, 0.0};
  std::vector<double> ghost(Quantities.size(), -100.0);
  state->integral(0).evaluate(0.0, 2.0, 0, &point, 1, parameters.data(), nullptr, ghost.data());
  CHECK(ghost[6] == doctest::Approx(7.0));
  CHECK(ghost[0] == 0.0);
}

#ifdef USE_EASI
TEST_CASE("ScriptField: easi evaluates an easi file, or compares its values, where it is asked to" *
          doctest::test_suite("physics")) {
  const std::string variable = "SEISSOL_EASI";
  const auto points = randomPoints(1000, 6);
  const ScriptFile affine("compared.yaml",
                          "!AffineMap\n"
                          "matrix:\n"
                          "  v3: [0.75, 1.0, 2.0, -0.5]\n"
                          "  other: [1.0, 1.0, 1.0, 1.0]\n"
                          "translation:\n"
                          "  v3: 0.25\n"
                          "  other: 0.0\n");
  // The program computes the square as x * x, Lua by the C library, which may round some otherwise:
  // glibc does.
  const ScriptFile square("square.yaml",
                          "!LuaMap\n"
                          "returns: [v2]\n"
                          "function: |\n"
                          "  function f(p)\n"
                          "    return {v2 = 1e20 * (math.pow(p[\"x\"], 2) - p[\"x\"] * p[\"x\"])}\n"
                          "  end\n");
  for (const auto* script : {&affine, &square}) {
    CAPTURE(script->path());
    const auto fieldWith = [&](const std::string& mode) {
      const ScopedEnvironment easi(variable, mode);
      return std::make_unique<physics::ScriptField>(
          script->path(), Quantities, Parameters, 0, true);
    };
    const auto byEasi = fieldWith("easi");
    CHECK_FALSE(byEasi->compiled());
    const auto expected = valuesOf(*byEasi, 0.5, points);
    const auto compared = fieldWith("check");
    CHECK(compared->compiled());
    CHECK(compared->comparedWithEasi());
    // at the first call, which easi compares, and at the third, which it does not
    for (int call = 0; call < 3; ++call) {
      const auto values = valuesOf(*compared, 0.5, points);
      double worst = 0;
      for (std::size_t i = 0; i < values.size(); ++i) {
        worst = std::max(worst, std::abs(values[i] - expected[i]));
      }
      CHECK(worst < 1e-10);
    }
  }
}

TEST_CASE("ScriptField: easi evaluates an easi file that the walker does not translate" *
          doctest::test_suite("physics")) {
  const ScriptFile script("random.yaml",
                          "!LuaMap\n"
                          "returns: [v1]\n"
                          "function: |\n"
                          "  function f(x)\n"
                          "    return {v1 = 2.0 * x[\"x\"] + 0.0 * math.random()}\n"
                          "  end\n");
  const physics::ScriptField field(script.path(), Quantities, Parameters, 0, true);
  CHECK_FALSE(field.compiled());
  const auto points = randomPoints(10, 7);
  const auto values = valuesOf(field, 0.0, points);
  for (std::size_t i = 0; i < points.size(); ++i) {
    CHECK(values[6 * points.size() + i] == 2.0 * points[i][0]);
  }
}
#endif

} // namespace seissol::unit_test::script_field
