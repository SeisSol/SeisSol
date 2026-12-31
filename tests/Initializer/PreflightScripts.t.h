// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Common/Json.h"
#include "Equations/Datastructures.h"
#include "Expr/Program.h"
#include "Geometry/MeshFileSample.h"
#include "Initializer/ParameterDB.h"
#include "Initializer/Parameters/InitializationParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Initializer/Preflight.h"
#include "Initializer/PreflightScripts.h"
#include "Model/ScriptTypes.h"
#include "TestConfigs.h"
#include "TestHelper.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

namespace seissol::unit_test::preflight_scripts {

using Material = model::MaterialOf<FirstConfig>;

/// A run whose scripts are written into a directory of its own, removed at the end of the scope: no
/// plasticity, no fault and no output, unless a test sets them.
class Run {
  public:
  Run() : directory_("preflight-scripts-" + std::to_string(::getpid())) {
    std::filesystem::create_directories(directory_);
    // the parameters of the materials are known names of a script, as in a run
    model::registerScriptTypes();
    parameters.timeStepping.endTime = 2.0;
    parameters.drParameters.isDynamicRuptureEnabled = false;
  }
  ~Run() {
    std::error_code error;
    std::filesystem::remove_all(directory_, error);
    expr::setScriptSettings(before_);
  }
  Run(const Run&) = delete;
  Run& operator=(const Run&) = delete;
  Run(Run&&) = delete;
  Run& operator=(Run&&) = delete;

  std::string write(const std::string& name, const std::string& text) const {
    const auto path = (directory_ / name).string();
    std::ofstream(path) << text;
    return path;
  }

  /// Writes a material file on the inputs x, y, z and group: `body`, which gives `rho`, and the
  /// other parameters of a rock, whatever the material of the build needs of them.
  void material(const std::string& body) {
    parameters.model.materialFileName = write(
        "material.sderiv",
        "in x, y, z, group\n" + body +
            "\nout mu = 6.4e9\nout lambda = 5.28e9\nout bulk_solid = 2e10\nout porosity = 0.4\n"
            "out permeability = 6e-13\nout tortuosity = 2\nout bulk_fluid = 2.5e9\n"
            "out rho_fluid = 1040\nout viscosity = 1e-3\n");
  }

  /// Gives the run a mesh of cells in a row: the cell i has x from i to i + 1, y from 0 to 1 and z
  /// from -2 to 0, and is of the group `groups[i]`; without a cell where that is 0.
  void row(const std::vector<int>& groups) {
    mesh.emplace();
    std::set<int> seen;
    for (std::size_t i = 0; i < groups.size(); ++i) {
      const auto x = static_cast<double>(i);
      if (groups[i] != 0) {
        mesh->cells.push_back({.id = i,
                               .group = groups[i],
                               .vertices = {{{x, 0, 0}, {x + 1, 0, 0}, {x, 0, -2}, {x, 1, 0}}}});
        seen.insert(groups[i]);
      }
    }
    mesh->cellCount = mesh->cells.size();
    mesh->groups.assign(seen.begin(), seen.end());
    mesh->lower = {0, 0, -2};
    mesh->upper = {static_cast<double>(groups.size()), 1, 0};
  }

  /// The points x at which a run evaluates its material, in the order in which it does.
  [[nodiscard]] std::vector<double> pointsOfMaterial() const {
    const auto cells = initializer::CellToVertexArray(
        mesh.value().cells.size(),
        [this](std::size_t i) {
          std::array<Eigen::Vector3d, 4> vertices;
          for (std::size_t k = 0; k < 4; ++k) {
            const auto& vertex = mesh->cells[i].vertices[k];
            vertices[k] = Eigen::Vector3d(vertex[0], vertex[1], vertex[2]);
          }
          return vertices;
        },
        [this](std::size_t i) { return mesh->cells[i].group; });
    const auto generator = initializer::getBestQueryGenerator<Material>(
        parameters.model.useCellHomogenizedMaterial, cells, FirstConfig::ConvergenceOrder);
    const auto table = generator->generate();
    const auto& entries = table.dataEntries();
    const auto x =
        std::ranges::find_if(entries, [](const auto& entry) { return entry.name == "x"; });
    std::vector<double> points;
    points.reserve(table.numPoints());
    for (std::size_t p = 0; p < table.numPoints(); ++p) {
      points.push_back(x->template getValueAs<double>(p));
    }
    return points;
  }

  /// Checks the scripts; the findings stay for the questions below.
  void check(bool restarted = false) {
    findings = initializer::checkScripts(parameters, mesh, restarted);
  }

  /// What is found of the script that `parameter` names; null for nothing.
  [[nodiscard]] json::Value script(const std::string& parameter) const {
    for (const auto& entry : findings.scripts.asArray()) {
      if (entry.find("parameter")->asString() == parameter) {
        return entry;
      }
    }
    return {};
  }

  /// `holds by proof`, `holds by evaluation`, `fails at x = 1` or `open: why`: the check `text` of
  /// the script that `parameter` names.
  [[nodiscard]] std::string verdict(const std::string& parameter, const std::string& text) const {
    const auto entry = script(parameter);
    if (entry.isNull()) {
      return "no such script";
    }
    for (const auto& known : entry.find("checks")->asArray()) {
      if (known.find("text")->asString() != text) {
        continue;
      }
      const auto& is = known.find("verdict")->asString();
      if (is == "holds") {
        return is + " by " + known.find("by")->asString();
      }
      return is == "fails" ? is + " at " + known.find("point")->asString()
                           : is + ": " + known.find("reason")->asString();
    }
    return "no such check";
  }

  [[nodiscard]] std::string materialVerdict(const std::string& text) const {
    return verdict("equations.materialfilename", text);
  }

  initializer::parameters::SeisSolParameters parameters{};
  std::optional<geometry::MeshFileSample> mesh;
  initializer::ScriptFindings findings;

  private:
  std::filesystem::path directory_;
  /// the settings of the scripts, which the check of a run sets
  expr::ScriptSettings before_ = expr::scriptSettings();
};

inline bool startsWith(const std::string& text, const std::string& start) {
  return text.starts_with(start);
}

TEST_CASE("The check of a run: a material that is proven to be valid" *
          doctest::test_suite("initializer")) {
  Run run;
  run.row(std::vector<int>(10, 1));
  run.material("out rho = 2700 - 0.01 * z\ncheck z <= 0, \"below ground\"\n"
               "check group == 1, \"a known group\"");
  run.check();
  CHECK(run.findings.problems.empty());
  CHECK(run.materialVerdict("below ground") == "holds by proof");
  CHECK(run.materialVerdict("a known group") == "holds by proof");
  CHECK(run.materialVerdict("0 < rho < inf") == "holds by proof");
  // nothing is left to look at the points for
  const auto script = run.script("equations.materialfilename");
  CHECK(script.find("points") == nullptr);
  CHECK(script.find("path")->asString() == run.parameters.model.materialFileName);
  // its own checks say where they are, the others whose they are
  const auto& checks = script.find("checks")->asArray();
  REQUIRE(checks.size() > 2);
  CHECK(startsWith(checks[0].find("from")->asString(), run.parameters.model.materialFileName));
  CHECK(checks[2].find("from")->asString() == "SeisSol");
}

TEST_CASE("The check of a run: a material is evaluated where the run does" *
          doctest::test_suite("initializer")) {
  Run run;
  for (const bool homogenized : {true, false}) {
    CAPTURE(homogenized);
    run.parameters.model.useCellHomogenizedMaterial = homogenized;
    run.row(std::vector<int>(10, 1));
    const auto points = run.pointsOfMaterial();

    // no density from x = 7.25 on
    run.material("out rho = if x < 7.25 then 2700 else 0\ncheck x < 1000, \"near\"\n"
                 "check x * (10 - x) <= 25, \"true, but not proven\"");
    run.check();
    const auto beyond = [](double x) { return !(x < 7.25); };
    const auto first = std::ranges::find_if(points, beyond);
    const auto count = std::count_if(points.begin(), points.end(), beyond);
    REQUIRE(count > 1);
    const auto verdict = run.materialVerdict("0 < rho < inf");
    CAPTURE(verdict);
    REQUIRE(startsWith(verdict, "fails at x = "));
    CHECK(std::stod(verdict.substr(13)) == doctest::Approx(*first).epsilon(1e-9));
    CHECK(run.materialVerdict("near") == "holds by proof");
    CHECK(run.materialVerdict("true, but not proven") == "holds by evaluation");
    const auto script = run.script("equations.materialfilename");
    CHECK(script.find("cells")->asDouble() == 10);
    CHECK(script.find("points")->asDouble() == static_cast<double>(points.size()));
    REQUIRE(run.findings.problems.size() == 1);
    const auto problem = run.findings.problems.front();
    CAPTURE(problem);
    CHECK(startsWith(problem,
                     "The material file " + run.parameters.model.materialFileName +
                         " gives no valid material at x = "));
    CHECK(problem.find("(and at " + std::to_string(count - 1) + " more of the " +
                       std::to_string(points.size()) +
                       " points looked at): 0 < rho < inf does not hold.") != std::string::npos);

    // it depends on the points, not on the box around them: without a cell there it is valid
    run.row({1, 1, 1, 1, 1, 1, 1, 0, 0, 0});
    run.check();
    CHECK(run.materialVerdict("0 < rho < inf") == "holds by evaluation");
    CHECK(run.findings.problems.empty());

    // a sample of a larger mesh that finds nothing proves nothing
    run.mesh.value().cellCount = 1000;
    run.check();
    CHECK(startsWith(run.materialVerdict("0 < rho < inf"), "open: it does not hold at x = "));
    CHECK(startsWith(run.materialVerdict("true, but not proven"), "open"));
    CHECK(run.findings.problems.empty());

    // and without a mesh there is nothing to say of a point
    run.mesh.reset();
    run.check();
    CHECK(startsWith(run.materialVerdict("near"), "open"));
    CHECK(run.script("equations.materialfilename").find("points") == nullptr);
    CHECK(run.findings.problems.empty());
  }
}

TEST_CASE("The check of a run: the checks of a material before another one" *
          doctest::test_suite("initializer")) {
  // a point that fails a check says nothing of those after it, as in a run, which ends there
  Run run;
  run.row(std::vector<int>(10, 1));
  run.material("check x < 5, \"first\"\nout rho = if x < 5 then 2700 else -1");
  run.check();
  CHECK(startsWith(run.materialVerdict("first"), "fails at x = 5"));
  CHECK(run.materialVerdict("0 < rho < inf") == "holds by proof");
  CHECK(run.findings.problems.size() == 1);
  CHECK(startsWith(run.findings.problems.front(),
                   "The script " + run.parameters.model.materialFileName +
                       " does not meet its check \"first\" at x = 5"));
}

TEST_CASE("The check of a run: the groups of the mesh" * doctest::test_suite("initializer")) {
  Run run;
  run.material("out rho = if group == 1 then 2600 else if group == 2 then 2700 else 0\n"
               "check group == 1 or group == 2, \"a group with a material\"");
  run.row({1, 1, 2, 2});
  run.check();
  CHECK(run.materialVerdict("a group with a material") == "holds by proof");
  CHECK(run.materialVerdict("0 < rho < inf") == "holds by proof");
  run.row({1, 1, 2, 65});
  run.check();
  const auto verdict = run.materialVerdict("a group with a material");
  CAPTURE(verdict);
  CHECK(startsWith(verdict, "fails at x = 3."));
  CHECK(verdict.find("group = 65") != std::string::npos);
  CHECK(run.materialVerdict("0 < rho < inf") == "holds by proof");
}

TEST_CASE("The check of a run: a material file that gives no material" *
          doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 1});
  run.parameters.model.materialFileName =
      run.write("material.sderiv", "in x\nout rho = 2700\nout vp = 6000\n");
  run.check();
  REQUIRE(run.findings.problems.size() == 1);
  CHECK(run.findings.problems.front() == "The material file " +
                                             run.parameters.model.materialFileName + " gives no " +
                                             Material::Text + " material: it supplies rho, vp.");
  // that there is no file, the check of the files says
  run.parameters.model.materialFileName += ".missing";
  run.check();
  CHECK(run.findings.problems.empty());
  CHECK(run.findings.scripts.size() == 0);
}

TEST_CASE("The check of a run: the datasets of a script" * doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 1, 1});
  const std::string attributes =
      ", coordinates = (\"depth\"), components = (\"rho\"), interpolation = \"linear\")\n";
  const auto table = run.write("profile.csv", "depth rho\n0 2600\n1 2700\n5 2800\n");
  run.material(R"(dataset profile (kind = "table", path = "profile.csv")" + attributes +
               "out rho = profile.rho(-z)\ncheck profile.rho(-z) > 2500, \"dense\"");
  run.check();
  CHECK(run.materialVerdict("dense") == "holds by proof");
  CHECK(run.materialVerdict("0 < rho < inf") == "holds by proof");
  CHECK(run.findings.problems.empty());

  // a run ends without one of its files; the check goes on, and says so
  run.material(R"(dataset profile (kind = "table", path = "profile.csv.missing")" + attributes +
               "out rho = profile.rho(-z)\ncheck x < 5, \"near\"");
  run.check();
  CHECK(run.materialVerdict("near") == "holds by proof");
  CHECK(startsWith(run.materialVerdict("0 < rho < inf"),
                   "open: the values of `profile.rho(-z)` are not known"));
  REQUIRE(run.findings.problems.size() == 1);
  CHECK(run.findings.problems.front() == "The file " + table + ".missing that the script " +
                                             run.parameters.model.materialFileName +
                                             " reads does not exist.");
  const auto script = run.script("equations.materialfilename");
  REQUIRE(script.find("unknown") != nullptr);
  CHECK(script.find("unknown")->asArray().front().asString() ==
        table + ".missing: its file does not exist");
}

TEST_CASE("The check of a run: a file that only easi evaluates is not looked at" *
          doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 1});
  run.parameters.model.materialFileName =
      run.write("material.yaml",
                "!LuaMap\nreturns: [rho, mu, lambda]\nfunction: |\n  function f(x)\n"
                "    return {rho = 2600.0 + math.random(), mu = 1.0, lambda = 1.0}\n  end\n");
  run.check();
  CHECK(run.findings.problems.empty());
  const auto script = run.script("equations.materialfilename");
  REQUIRE(script.find("note") != nullptr);
  CHECK(startsWith(script.find("note")->asString(), "not looked at: "));
}

TEST_CASE("The check of a run: the scripts of the time loop" * doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 2, 65});
  auto& wave = run.parameters.output.waveFieldParameters;
  wave.script = run.write("wave.sderiv",
                          "in x, v1, t, dt\n"
                          "check x <= 3.1, \"in the mesh\"\n"
                          "check t <= 2.1, \"in time\"\n"
                          "check t <= 1, \"early\"\n"
                          "check v1 < 2, \"slow\"\n"
                          "state peak = 0\n"
                          "next peak = max(peak, abs(v1))\n"
                          "check peak >= 0, \"a peak\"\n"
                          "out pgv = peak\n");
  // an output that is not written has no script
  run.check();
  CHECK(run.findings.scripts.size() == 0);
  wave.enabled = true;
  run.check();
  const std::string parameter = "output.wavefieldscript";
  CHECK(run.verdict(parameter, "in the mesh") == "holds by proof");
  CHECK(run.verdict(parameter, "in time") == "holds by proof");
  // it is tested in the run, which may evaluate it at no such point
  const auto early = run.verdict(parameter, "early");
  CAPTURE(early);
  CHECK(startsWith(early, "open: it does not hold at t = "));
  CHECK(early.find(", if the run evaluates it there") != std::string::npos);
  CHECK(startsWith(run.verdict(parameter, "slow"), "open: `v1` may have any value"));
  CHECK(run.verdict(parameter, "a peak") == "holds by proof");
  CHECK(run.findings.problems.empty());

  // the states of a checkpoint may be those of any program
  run.check(true);
  CHECK(run.verdict(parameter, "in time") == "holds by proof");
  CHECK(startsWith(run.verdict(parameter, "a peak"), "open"));

  // what holds nowhere fails at the first point of the run
  auto& surface = run.parameters.output.freeSurfaceParameters;
  surface.enabled = true;
  surface.script = run.write("surface.sderiv", "in v1, t\ncheck t > 5, \"late\"\nout u = v1\n");
  run.check();
  CHECK(startsWith(run.verdict("output.surfacescript", "late"), "fails at t = "));
  REQUIRE(run.findings.problems.size() == 1);
  CHECK(startsWith(run.findings.problems.front(),
                   "The script " + surface.script +
                       " does not meet its check \"late\" anywhere, as at t = "));
}

TEST_CASE("The check of a run: the script of an output that says when it is called" *
          doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 2, 65});
  auto& surface = run.parameters.output.freeSurfaceParameters;
  surface.enabled = true;
  const auto script = [&](const std::string& interval) {
    surface.script =
        run.write("surface.sderiv",
                  "in v1, dt\n" + interval + "check dt < 0.2, \"short steps\"\nout u = v1\n");
    run.check();
    return run.verdict("output.surfacescript", "short steps");
  };
  // the time since the call before is the interval, and is not known without one
  CHECK(script("every 0.1\n") == "holds by proof");
  CHECK(startsWith(script("every 0.3\n"), "open"));
  CHECK(startsWith(script(""), "open"));
  CHECK(run.findings.problems.empty());
  // a sampling interval is for a script without one
  surface.scriptInterval = 0.1;
  static_cast<void>(script(""));
  CHECK(run.findings.problems.empty());
  static_cast<void>(script("every 0.1\n"));
  REQUIRE(run.findings.problems.size() == 1);
  CHECK(startsWith(run.findings.problems.front(),
                   "The script " + surface.script + " says itself when it is called"));
}

TEST_CASE("The check of a run: the initial condition is given the group of a cell, a fault that "
          "of a face" *
          doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 2});
  const std::string text = "in x, group\ncheck group <= 2, \"a group\"\nout v1 = x\n";
  run.parameters.initialization.type = initializer::parameters::InitializationType::Script;
  run.parameters.initialization.filename = run.write("initial.sderiv", text);
  auto& fault = run.parameters.drParameters;
  fault.isDynamicRuptureEnabled = true;
  fault.faultFileNames = {std::nullopt, run.write("fault.sderiv", text)};
  run.check();
  CHECK(run.verdict("inicondition.filename", "a group") == "holds by proof");
  CHECK(startsWith(run.verdict("dynamicrupture.modelfilename1", "a group"),
                   "open: `group` may have any value"));
  // without a fault, its file is not read
  fault.isDynamicRuptureEnabled = false;
  run.check();
  CHECK(run.verdict("dynamicrupture.modelfilename1", "a group") == "no such script");
}

TEST_CASE("The check of a run: an easi file is asked for what the run reads of it" *
          doctest::test_suite("initializer")) {
  // a component for each region, and the region of the one that is not written covers less
  Run run;
  run.row({1, 2, 3});
  run.parameters.output.regionFileName = run.write("region.yaml",
                                                   "!Any\n"
                                                   "components:\n"
                                                   "  - !GroupFilter\n"
                                                   "    groups: [1, 2, 3]\n"
                                                   "    components: !ConstantMap\n"
                                                   "      map:\n"
                                                   "        wavefield: 1.0\n"
                                                   "  - !GroupFilter\n"
                                                   "    groups: [7]\n"
                                                   "    components: !ConstantMap\n"
                                                   "      map:\n"
                                                   "        surface: 1.0\n");
  const auto checks = [&] {
    run.check();
    const auto script = run.script("output.outputregionfilename");
    std::pair<std::size_t, std::size_t> count{0, 0};
    if (!script.isNull()) {
      for (const auto& known : script.find("checks")->asArray()) {
        ++count.first;
        count.second += known.find("verdict")->asString() == "holds" ? 1 : 0;
      }
    }
    return count;
  };
  // no output, no region
  checks();
  CHECK(run.findings.scripts.size() == 0);
  run.parameters.output.waveFieldParameters.enabled = true;
  const auto waveField = checks();
  CHECK(waveField.first > 0);
  CHECK(waveField.second == waveField.first);
  CHECK(run.findings.problems.empty());
  // no cell has a region of the surface: a run could not evaluate it
  run.parameters.output.freeSurfaceParameters.enabled = true;
  const auto both = checks();
  CHECK(both.first > waveField.first);
  CHECK(both.second < both.first);
  CHECK(run.findings.problems.size() == 1);
}

TEST_CASE(
    "The check of a run: an easi file of the initial condition gives the quantities, at times" *
    doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 1});
  // maps of t, x, y and z, for all quantities but the first `without`
  const auto initial = [&](std::size_t without) {
    std::string matrix;
    std::string translation;
    const auto& quantities = Material::Quantities;
    for (std::size_t i = without; i < quantities.size(); ++i) {
      matrix += "  " + std::string(quantities[i]) + ": [1.0, 0.0, 0.0, 2.0]\n";
      translation += "  " + std::string(quantities[i]) + ": 0.0\n";
    }
    return run.write("initial.yaml",
                     "!AffineMap\nmatrix:\n" + matrix + "translation:\n" + translation);
  };
  auto& initialization = run.parameters.initialization;
  initialization.type = initializer::parameters::InitializationType::Script;
  initialization.hasTime = true;
  const std::string parameter = "inicondition.filename";
  const auto noteOf = [&] {
    const auto script = run.script(parameter);
    REQUIRE_FALSE(script.isNull());
    const auto* note = script.find("note");
    return note == nullptr ? std::string() : note->asString();
  };

  // the memory variables of a viscoelastic material may be left out
  initialization.filename = initial(0);
  run.check();
  CHECK(noteOf().empty());
  CHECK(run.findings.problems.empty());

  initialization.filename = initial(1);
  run.check();
  REQUIRE(run.findings.problems.size() == 1);
  CHECK(run.findings.problems.front().find(
            "Missing: {" + std::string(Material::Quantities.front()) + "}") != std::string::npos);

  // four columns are one too many without the time
  initialization.filename = initial(0);
  initialization.hasTime = false;
  run.check();
  CHECK(startsWith(noteOf(), "not looked at: "));
}

TEST_CASE("The check of a run: the plasticity is evaluated in the groups that have it" *
          doctest::test_suite("initializer")) {
  Run run;
  run.row({1, 2, 65});
  run.parameters.model.plasticity = true;
  run.parameters.model.plasticityFileNames = {
      run.write("plasticity.sderiv",
                "in x, y, z, group\ncheck group != 65, \"no air\"\nout s_xx = z\nout s_yy = z\n"
                "out s_zz = z\nout s_xy = 0\nout s_yz = 0\nout s_xz = 0\nout bulkFriction = 0.6\n"
                "out plastCo = 1e6\n")};
  const std::string parameter = "equations.plasticityfilename";
  run.check();
  CHECK(startsWith(run.verdict(parameter, "no air"), "open: it does not hold at group = 65"));
  run.parameters.model.plasticityDisabledGroups = {65};
  run.check();
  CHECK(run.verdict(parameter, "no air") == "holds by proof");
}

TEST_CASE("The check of a run: its report has the scripts, and the groups of the mesh" *
          doctest::test_suite("initializer")) {
  Run run;
  const auto parameterFile =
      run.write("parameters.par",
                "&equations\nMaterialFileName = 'sderiv:material.sderiv'\n/\n"
                "&MeshNml\nMeshFile = '" +
                    std::filesystem::absolute(tpath("Testing/mesh.h5")).string() +
                    "'\nmeshgenerator = 'PUML'\n/\n"
                    "&Output\nOutputFile = 'output/data'\nReceiverOutput = 0\n"
                    "iOutputMask = 1 1 1 1 1 1 1 1 1\n/\n&AbortCriteria\nEndTime = 1.0\n/\n");
  const auto reportFile = run.write("report.json", "");
  const auto reportOf = [&](int expected) {
    CHECK(initializer::preflight(parameterFile, {}, std::nullopt, reportFile) == expected);
    std::stringstream content;
    content << std::ifstream(reportFile).rdbuf();
    return content.str();
  };
  const auto has = [](const std::string& report, const std::string& text) {
    return report.find(text) != std::string::npos;
  };

  run.material("out rho = 2700\ncheck group > 0, \"a group\"");
  const auto valid = reportOf(0);
  CAPTURE(valid);
  CHECK(has(valid, "\"status\": \"passed\""));
  CHECK(has(valid, "\"groups\": ["));
  CHECK(has(valid, "\"lower\": ["));
  CHECK(has(valid, "\"parameter\": \"equations.materialfilename\""));
  CHECK(has(valid, "\"text\": \"a group\""));
  CHECK(has(valid, "\"by\": \"proof\""));
  CHECK_FALSE(has(valid, "\"verdict\": \"fails\""));

  run.material("out rho = 0");
  const auto invalid = reportOf(1);
  CAPTURE(invalid);
  CHECK(has(invalid, "\"status\": \"failed\""));
  CHECK(has(invalid, "\"verdict\": \"fails\""));
  CHECK(has(invalid, " gives no valid material at x = "));
}

} // namespace seissol::unit_test::preflight_scripts
