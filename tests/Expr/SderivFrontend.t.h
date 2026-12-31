// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// Sources inline, positive / negative / differential.
//
// The negative half is short, and that is a property of this frontend rather
// than an omission: sderiv has no control flow, so there is no `if`, no
// truthiness, no iteration order and no side effects to translate (compare
// LuaFrontend.h). What remains to test is a grammar and a set of name checks.

#include <doctest.h>

#include "Common/Concat.h"
#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Program.h"
#include "Expr/Rewrite.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <set>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

namespace seissol::unit_test {

using namespace seissol::expr;

namespace frontendtest {

constexpr auto GridAndDef = R"(
# density and Lame parameters from a velocity model
dataset m (kind = "asagi", path = "model.nc", components = ("rho", "vp", "vs"),
        interpolation = "linear")
in x, y, z

def mu(px, py, pz) = m.rho(px, py, pz) * m.vs(px, py, pz) ** 2

out r = mu(x, y, z)
)";

constexpr auto TwoGridsInterleaved = R"(
dataset vel (kind = "asagi", path = "vel.nc", components = ("vp", "vs"), interpolation = "linear")
def half(a) = a / 2
dataset fault (kind = "scec", path = "fault.txt", components = ("mu_s"), interpolation = "nearest")
in x, y, z
out r = half(vel.vp(x, y, z)) + fault.mu_s(x, y)
)";

constexpr auto SelectOverLookup = R"(
in x, y, z
dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
out r = select(lt(z, -1000), m.rho(x, y, z), 2700)
)";

constexpr auto EscapedPath =
    R"(dataset m (kind = "asagi", path = "C:\\models\\a\"b.nc", components = ("rho"), interpolation = "linear")
in x, y, z
out r = m.rho(x, y, z))";

constexpr auto SharedSubexpression = R"(
in x, y
out u = def r = sqrt(x*x + y*y) in r + r * 2
)";

constexpr auto StringInExpression =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
in x, y, z
out r = m.rho(x, y, z) + "oops")";

constexpr auto UnknownKind =
    R"(dataset m (kind = "hdf5", path = "m.nc", components = ("rho"), interpolation = "linear")
in x, y, z
out r = m.rho(x, y, z))";

constexpr auto UnknownInterpolation =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "model.nc")
in x, y, z
out r = m.rho(x, y, z))";

constexpr auto NoComponents =
    R"(dataset m (kind = "asagi", path = "model.nc", interpolation = "linear")
out r = 1)";

constexpr auto DuplicateComponent =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho", "rho"), interpolation = "linear")
in x, y, z
out r = m.rho(x, y, z))";

constexpr auto GridNamedLikeDefinition =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
def m(a) = a
out r = m(1))";

constexpr auto NoSuchComponent =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
in x, y, z
out r = m.vp(x, y, z))";

constexpr auto NoSuchGrid = "in x, y, z\nout r = n.rho(x, y, z)\n";

constexpr auto GridAsValue =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
out r = m + 1)";

constexpr auto ComponentWithoutCoordinates =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
out r = m.rho + 1)";

constexpr auto UnterminatedString = R"(dataset m (kind = "asagi", path = "model.nc)
out r = 1)";

constexpr auto BareNameForString =
    R"(dataset m (kind = asagi, path = "model.nc", components = ("rho"), interpolation = "linear")
in x, y, z
out r = m.rho(x, y, z))";

constexpr auto WrongCoordinateCount =
    R"(dataset m (kind = "asagi", path = "model.nc", components = ("rho"), interpolation = "linear")
in x, y, z, t
out r = m.rho(x, y, z, t, x, y, z))";

constexpr auto PositionalGrid = R"(dataset m = "asagi", "model.nc", "linear", "rho"
in x, y, z
out r = m.rho(x, y, z))";

inline Program mustCompile(const std::string& source) { return compileSderivModule(source); }

inline void mustReject(const std::string& source, const std::string& fragment) {
  // The message is part of the contract here: these are user-facing syntax
  // errors in a parameter file, and "parse error" alone sends someone to the
  // wrong line. (Checked by hand: doctest::Contains needs a newer doctest than
  // the bundled one.)
  bool thrown = false;
  try {
    static_cast<void>(compileSderivModule(source));
  } catch (const SderivError& error) {
    thrown = true;
    const std::string message = error.what();
    CAPTURE(message);
    CAPTURE(fragment);
    CHECK(message.find(fragment) != std::string::npos);
  }
  REQUIRE(thrown);
}

/// The names of the states of `program`.
inline std::vector<std::string> stateNames(const Program& program) {
  std::vector<std::string> names;
  for (const auto& state : program.state()) {
    names.push_back(state.name);
  }
  return names;
}

/// The outputs of `program` at a point in calls of the inputs `calls`, call after call.
inline std::vector<std::vector<double>> inCalls(const Program& program,
                                                const std::vector<std::vector<double>>& calls) {
  reader::datafield::GridStore store;
  std::vector<double> states;
  for (const auto& state : program.state()) {
    states.push_back(state.initial);
  }
  std::vector<std::vector<double>> outputs;
  for (const auto& inputs : calls) {
    const auto values = interpretValues(program, store, inputs, 1, nullptr, &states, true);
    const auto next = values.begin() + static_cast<std::ptrdiff_t>(program.outputs().size());
    outputs.emplace_back(values.begin(), next);
    states.assign(next, values.end());
  }
  return outputs;
}

} // namespace frontendtest

using namespace frontendtest;

TEST_SUITE("SderivFrontend") {

  TEST_CASE("a dataset declaration registers one callable per component") {
    const auto program = mustCompile(GridAndDef);
    REQUIRE(program.grids().size() == 1);
    int lookups = 0;
    for (std::size_t i = 0; i < program.arena().size(); ++i) {
      if (program.arena()[static_cast<NodeId>(i)].kind == Kind::Lookup) {
        ++lookups;
      }
    }
    // m.rho and m.vs are read; m.vp is declared but unused and must not appear.
    CHECK(lookups == 2);
  }

  TEST_CASE("the full language writes where its definitions, states and outputs come from") {
    SderivOptions options;
    options.file = "model.sderiv";
    const auto program =
        compileSderivModule("in v\n"
                            "def a = v * v\n"
                            "state peak = 0.0\n"
                            "def now = max(peak, a)\nnext peak = now\nout peak = now\n"
                            "check le(0, v), \"v is not negative\"\n"
                            "out def b = sqrt(a) + 1\n",
                            options);
    const std::string printed = printCore(program);
    CAPTURE(printed);
    // the definition of a, the state, the outputs and the condition of the check, each where its
    // construct starts: at `def`, `state`, the `def` of `out def`, and the condition
    CHECK(printed.find("meta line = \"t0\", \"model.sderiv\", 2, 1\n") != std::string::npos);
    CHECK(printed.find("meta line = \"peak\", \"model.sderiv\", 3, 1\n") != std::string::npos);
    CHECK(printed.find("meta line = \"peak\", \"model.sderiv\", 6, 5\n") != std::string::npos);
    CHECK(printed.find("meta line = \"b\", \"model.sderiv\", 8, 5\n") != std::string::npos);
    CHECK(printed.find("\"model.sderiv\", 7, 7\n") != std::string::npos);
    // one that no other expression reads is an output only, with one position
    const std::string of = "\"model.sderiv\", 8, 5\n";
    CHECK(printed.find(of) == printed.rfind(of));
    const auto b = std::find_if(program.outputs().begin(),
                                program.outputs().end(),
                                [](const auto& output) { return output.name == "b"; });
    REQUIRE(b != program.outputs().end());
    const auto positions =
        program.sourcesOfOutput(static_cast<std::size_t>(b - program.outputs().begin()));
    REQUIRE(!positions.empty());
    CHECK(positions.front().text() == "model.sderiv:8:5");
    // the normal form keeps them
    CHECK(printCore(loadCore(printed, "")) == printed);
  }

  TEST_CASE("a grid of layers gives its knots and values, and a file its axes") {
    const auto program = mustCompile(
        "in x, z\n"
        "dataset layers (kind = \"inline\", components = (\"rho\", \"mu\"),\n"
        "             knots = ((-3000, -2000, -1000)),\n"
        "             values = ((3000, 40), (2700, 20), (2600, 10)),\n"
        "             interpolation = \"next\", boundary = \"clamp\")\n"
        "dataset m (kind = \"asagi\", path = \"model.nc\", variable = \"data\", components = "
        "(\"vs\"),\n"
        "        axes = (\"uniform\", \"knots\"), interpolation = (\"cubic\", \"previous\"),\n"
        "        boundary = (\"clamp\", \"fail\"))\n"
        "out r = layers.rho(z) + layers.mu(z) + m.vs(x, z)\n");
    REQUIRE(program.grids().size() == 2);
    const auto& layers = program.grids()[0];
    CHECK(layers.kind == reader::datafield::GridKind::Inline);
    REQUIRE(layers.data != nullptr);
    REQUIRE(layers.data->knots.size() == 1);
    CHECK(layers.data->knots[0] == std::vector<double>{-3000, -2000, -1000});
    CHECK(layers.data->values == std::vector<double>{3000, 40, 2700, 20, 2600, 10});
    CHECK(layers.interpolationOf(0) == reader::datafield::Interpolation::Next);
    CHECK(layers.axisOf(0) == reader::datafield::AxisKind::Knots);
    const auto& m = program.grids()[1];
    CHECK(m.axisOf(0) == reader::datafield::AxisKind::Uniform);
    CHECK(m.axisOf(1) == reader::datafield::AxisKind::Knots);
    CHECK(m.interpolationOf(0) == reader::datafield::Interpolation::Cubic);
    CHECK(m.interpolationOf(1) == reader::datafield::Interpolation::Previous);
    CHECK(m.boundaryOf(0) == reader::datafield::BoundaryMode::Clamp);
    CHECK(m.boundaryOf(1) == reader::datafield::BoundaryMode::Fail);

    // an axis of knots may be cubic as well
    const auto cubic = mustCompile(
        "in z\n"
        "dataset m (kind = \"asagi\", path = \"model.nc\", variable = \"data\", components = "
        "(\"vs\"), axes = (\"knots\"), interpolation = \"cubic\", boundary = \"clamp\")\n"
        "out r = m.vs(z)\n");
    REQUIRE(cubic.grids().size() == 1);
    CHECK(cubic.grids()[0].axisOf(0) == reader::datafield::AxisKind::Knots);
    CHECK(cubic.grids()[0].interpolationOf(0) == reader::datafield::Interpolation::Cubic);
    // a file has its knots itself
    mustReject(
        "in z\n"
        "dataset m (kind = \"asagi\", path = \"model.nc\", variable = \"data\", components = "
        "(\"vs\"), knots = ((1, 2)), interpolation = \"linear\", boundary = \"clamp\")\n"
        "out r = m.vs(z)\n",
        "a dataset of the kind \"asagi\" has no attribute `knots`");
  }

  TEST_CASE("the values of an inline grid nest as its axes and components") {
    // two axes: a row per knot of axis 1, a node per knot of axis 0, the components of a node
    const auto program = mustCompile("in x, z\n"
                                     "dataset t (kind = \"inline\", components = (\"a\", \"b\"),\n"
                                     "        knots = ((0, 1, 2), (10, 20)),\n"
                                     "        values = (((1, 2), (3, 4), (5, 6)),\n"
                                     "                  ((7, 8), (9, 10), (11, 12))),\n"
                                     "        interpolation = \"linear\")\n"
                                     "out r = t.a(x, z) + t.b(x, z)\n");
    REQUIRE(program.grids().size() == 1);
    REQUIRE(program.grids()[0].data != nullptr);
    CHECK(program.grids()[0].data->values ==
          std::vector<double>{1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12});

    const std::string head = "in x, z\n"
                             "dataset t (kind = \"inline\", components = (\"a\", \"b\"), knots = "
                             "((0, 1, 2), (10, 20)), interpolation = \"linear\", values = ";
    // the flat form of before, a row too short, a node without its second component, a number
    // where a node is, and a tuple where a number is
    mustReject(head + "(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12))\nout r = t.a(x, z)\n",
               "expected the 2 nodes along axis 1, not 12");
    mustReject(head + "(((1, 2), (3, 4)), ((7, 8), (9, 10), (11, 12))))\nout r = t.a(x, z)\n",
               "expected the 3 nodes along axis 0, not 2");
    mustReject(head + "(((1, 2), (3, 4), (5)), ((7, 8), (9, 10), (11, 12))))\nout r = t.a(x, z)\n",
               "expected the 2 components of a node (a, b), not 1");
    mustReject(head + "(((1, 2), (3, 4), 5), ((7, 8), (9, 10), (11, 12))))\nout r = t.a(x, z)\n",
               "expected a tuple of the 2 components of a node (a, b)");
    mustReject(
        head + "(((1, 2), (3, 4), (5, (6))), ((7, 8), (9, 10), (11, 12))))\nout r = t.a(x, z)\n",
        "a value of a node is a number, not a tuple");
  }

  TEST_CASE("a grid gives the attributes of its kind, and the defaults fill the rest") {
    // an ASAGI file reads the variable z where it names none, and every grid clamps by default
    const auto plain = mustCompile(GridAndDef);
    CHECK(plain.grids()[0].variable == "z");
    CHECK(plain.grids()[0].boundary == reader::datafield::BoundaryMode::Clamp);
    // a SCEC file and a table have no variable, and a table its coordinates
    const auto fault = mustCompile(TwoGridsInterleaved);
    CHECK(fault.grids()[1].kind == reader::datafield::GridKind::Scec);
    CHECK(fault.grids()[1].variable.empty());
    CHECK(fault.grids()[1].columns == std::vector<std::string>{"mu_s"});
    const auto table = mustCompile(
        "in z\n"
        "dataset t (kind = \"table\", path = \"profile.csv\", coordinates = (\"depth\"),\n"
        "        components = (\"rho\", \"vs\"), interpolation = \"linear\")\n"
        "out r = t.vs(z)\n");
    CHECK(table.grids()[0].kind == reader::datafield::GridKind::Table);
    CHECK(table.grids()[0].coordinates == std::vector<std::string>{"depth"});
    CHECK(table.grids()[0].columns == std::vector<std::string>{"rho", "vs"});
    CHECK(table.grids()[0].axisOf(0) == reader::datafield::AxisKind::Knots);

    mustReject("in x, z\n"
               "dataset f (kind = \"scec\", path = \"f.txt\", variable = \"z\", components = "
               "(\"mu_s\"), interpolation = \"linear\")\nout r = f.mu_s(x, z)\n",
               "a dataset of the kind \"scec\" has no attribute `variable`");
    mustReject("in x, z\n"
               "dataset f (kind = \"scec\", path = \"f.txt\", components = (\"friction\"), "
               "interpolation = \"linear\")\nout r = f.friction(x, z)\n",
               "a SCEC file has no component \"friction\"; it has s_normal, s_strike");
    mustReject("in z\n"
               "dataset t (kind = \"table\", path = \"t.csv\", components = (\"v\"), interpolation "
               "= \"linear\")\nout r = t.v(z)\n",
               "gives no coordinates");
    mustReject("in z\n"
               "dataset t (kind = \"table\", path = \"t.csv\", coordinates = (\"z\"), components = "
               "(\"z\"), interpolation = \"linear\")\nout r = t.z(z)\n",
               "the column \"z\" of a table is a coordinate and a component");
    mustReject("in z\n"
               "dataset l (kind = \"inline\", path = \"l.txt\", components = (\"v\"), knots = ((1, "
               "2)), values = ((1), (2)), interpolation = \"linear\")\nout r = l.v(z)\n",
               "a dataset of the kind \"inline\" has no attribute `path`");
  }

  TEST_CASE("a grid declared with attributes states its boundary and its time axis") {
    const auto program = mustCompile(
        "in x, y, z, t\n"
        "dataset m (kind = \"asagi\", path = \"model.nc\", variable = \"data\",\n"
        "        components = (\"rho\", \"mu\"), interpolation = \"cubic\", boundary = \"fail\",\n"
        "        time = 3)\n"
        "out r = m.mu(x, y, z, t)\n");
    REQUIRE(program.grids().size() == 1);
    const auto& desc = program.grids()[0];
    CHECK(desc.path == "model.nc");
    CHECK(desc.variable == "data");
    CHECK(desc.interpolation == reader::datafield::Interpolation::Cubic);
    CHECK(desc.boundary == reader::datafield::BoundaryMode::Fail);
    REQUIRE(desc.timeAxis.has_value());
    CHECK(desc.timeAxis.value() == 3);
    bool sampled = false;
    for (std::size_t i = 0; i < program.arena().size(); ++i) {
      const auto& node = program.arena()[static_cast<NodeId>(i)];
      sampled = sampled || (node.kind == Kind::Lookup && node.comp == 1 && node.argCount == 4);
    }
    CHECK(sampled);

    // without them, it clamps and has no time axis
    const auto plain = mustCompile(GridAndDef);
    CHECK(plain.grids()[0].boundary == reader::datafield::BoundaryMode::Clamp);
    CHECK_FALSE(plain.grids()[0].timeAxis.has_value());

    // one component may stand alone; the time axis is optional
    const auto single = mustCompile(
        "in x, y\n"
        "dataset g (kind = \"asagi\", path = \"g.nc\", variable = \"z\", components = \"v\",\n"
        "        interpolation = \"linear\", boundary = \"clamp\")\nout r = g.v(x, y)\n");
    CHECK_FALSE(single.grids()[0].timeAxis.has_value());
  }

  TEST_CASE("a grid declared with attributes gives all of them, once, and only those") {
    const std::string head = "in x, y, z\n"
                             "dataset m (kind = \"asagi\", path = \"m.nc\", variable = \"z\", "
                             "components = (\"rho\")";
    const std::string sample = "\nout r = m.rho(x, y, z)\n";
    mustReject(head + ")" + sample, "gives no interpolation");
    mustReject(head + R"(, interpolation = "linear", boundary = "wrap"))" + sample,
               "unknown boundary \"wrap\"");
    mustReject(head + R"(, interpolation = "linear", colour = "red"))" + sample,
               "unknown attribute `colour`");
    mustReject(head + R"(, interpolation = "linear", boundary = "clamp", boundary = "fail"))" +
                   sample,
               "`boundary` is given twice");
    mustReject(head + ", interpolation = \"linear\", time = 1.5)" + sample, "the time is an axis");
    mustReject(head + ", interpolation = \"linear\", time = 3)" + sample, "axis 3 is the time");
  }

  TEST_CASE("the inputs of a program are the declared ones, in the order of the declarations") {
    const auto inputs = [](const std::string& source) {
      std::vector<std::string> names;
      const auto program = compileSderivModule(source);
      for (const auto& input : program.inputs()) {
        names.push_back(input.name);
      }
      return names;
    };
    CHECK(inputs(GridAndDef) == std::vector<std::string>{"x", "y", "z"});
    // however they are read, also not at all; and where the declarations stand does not matter
    CHECK(inputs("out u = s + x\nin t, x\nin s\n") == std::vector<std::string>{"t", "x", "s"});
    CHECK(inputs("out u = 1\n").empty());
  }

  TEST_CASE("an input is a number, or a record of numbers, whose fields are inputs") {
    registerRecordType("elastic", {"rho", "mu", "lambda"});
    const auto names = [](const Program& program) {
      std::vector<std::string> all;
      for (const auto& input : program.inputs()) {
        all.push_back(input.name);
      }
      return all;
    };
    const auto program = compileSderivModule("in material : elastic, x\n"
                                             "def vs(m : elastic) = sqrt(m.mu / m.rho)\n"
                                             "out u = vs(material) + x\n");
    CHECK(names(program) == std::vector<std::string>{"rho", "mu", "lambda", "x"});
    CHECK(program.fingerprint() ==
          compileSderivModule("in rho, mu, lambda, x\nout u = sqrt(mu / rho) + x\n").fingerprint());
    // a type of the module, or one written where it is needed; and a number may say so
    CHECK(names(compileSderivModule("in p : pair, n : number\ntype pair = {a, b}\n"
                                    "out u = p.a - p.b * n\n")) ==
          std::vector<std::string>{"a", "b", "n"});
    CHECK(names(compileSderivModule("in p : {a, b}\nout u = p.a - p.b\n")) ==
          std::vector<std::string>{"a", "b"});
    // the fields of two records are not two inputs of one name
    mustReject("in p : {a, b}, q : {b, c}\nout u = p.b - q.b\n", "the input `b` is declared twice");
    mustReject("in p : {a, b}, b\nout u = p.b - b\n", "the input `b` is declared twice");

    mustReject("in n : number[3]\nout u = n[0]\n",
               "the input `n` is a number or a record of numbers, not a `number[3]`");
    mustReject("in s : {n : number[3]}\nout u = s.n[0]\n",
               "the input `s` is a number or a record of numbers");
    mustReject("in material : elastic\nout u = material\n",
               "the output `u` is a number, not a record of rho, mu, lambda");
    // the record is the input, and its fields are read through it
    mustReject("in p : {a, b}\nout u = a\n", "`a` is not declared");
  }

  TEST_CASE("a module declares every input it reads, once") {
    // all of them in one message, each at its place, with the declaration that is missing
    mustReject("in x\ndef v = x * depht\nout u = v + y\n",
               "`depht` is not declared; a module declares its inputs, as `in depht, y`");
    // in definitions nothing reads, too
    mustReject("in x\ndef unread(a) = a + b\nout u = x\n", "`b` is not declared");
    mustReject("in x\nin x\nout u = x\n", "the input `x` is declared twice");
    mustReject("in x, x\nout u = x\n", "the input `x` is declared twice");
    // the names of a module are of one thing each
    mustReject("in s\nstate s = 0\nnext s = s + 1\nout u = s\n", "an input and a state");
    mustReject("in d\ndataset d (kind = \"asagi\", path = \"m.nc\", components = (\"a\"), "
               "interpolation = \"linear\")\nout u = d\n",
               "an input and a dataset");
    mustReject("in v\ndef v = 1\nout u = v\n", "`v` is an input and a definition");
    // the outputs have names of their own
    mustReject("in v\nout def v = -v\n",
               "an output of the name of an input is no definition: `out v = ...`");
    CHECK(compileSderivModule("in v\nout v = -v\n").outputs()[0].name == "v");
    // a function takes as many arguments as it has parameters, also in what nothing reads
    mustReject("def f(a, b) = a + b\ndef unread = f(1)\nout u = 1\n",
               "`f` expects 2 arguments, got 1");
  }

  TEST_CASE("dataset and def declarations interleave in any order") {
    const auto program = mustCompile(TwoGridsInterleaved);
    CHECK(program.grids().size() == 2);
  }

  TEST_CASE("a two-dimensional grid is sampled with two coordinates") {
    const auto program = mustCompile(TwoGridsInterleaved);
    bool sawTwo = false;
    for (std::size_t i = 0; i < program.arena().size(); ++i) {
      const auto& node = program.arena()[static_cast<NodeId>(i)];
      if (node.kind == Kind::Lookup && node.argCount == 2) {
        sawTwo = true;
      }
    }
    CHECK(sawTwo);
  }

  TEST_CASE("select and the comparison builtins spell the same as on the Lua side") {
    const auto program = mustCompile(SelectOverLookup);
    const auto& root = program.arena()[program.roots().at(0)];
    REQUIRE(root.kind == Kind::PW);
    CHECK(root.fn == Fn::Select);
    CHECK(program.arena()[root.a].fn == Fn::Lt);
  }

  TEST_CASE("comparisons and logic as operators, and if ... then ... else, are the functions") {
    // the same programs as with the functions of the core format
    const auto same = [](const std::string& operators, const std::string& functions) {
      CAPTURE(operators);
      CHECK(compileSderivModule(operators).fingerprint() ==
            compileSderivModule(functions).fingerprint());
    };
    same("in x, a, b\nout def r = if x < 0 then a else b\n",
         "in x, a, b\nout def r = select(lt(x, 0), a, b)\n");
    same("in x, y\nout def r = x <= y\n", "in x, y\nout def r = le(x, y)\n");
    // gt and ge as in the full language: lt and le of the swapped operands, which the inputs read
    // in the order of the source
    same("in x, y\nout def r = x > y\n", "in x, y\nout def r = gt(x, y)\n");
    same("in x, y\nout def r = x >= y\n", "in x, y\nout def r = ge(x, y)\n");
    same("in x, y\nout def r = x == y\n", "in x, y\nout def r = eq(x, y)\n");
    same("in x, y\nout def r = x != y\n", "in x, y\nout def r = eq(eq(x, y), 0)\n");
    same("in x\nout def r = not x\n", "in x\nout def r = eq(x, 0)\n");
    // a truth value as it is, another number as one
    same("in x, y\nout def r = x < 0 and y < 0\n",
         "in x, y\nout def r = select(lt(x, 0), lt(y, 0), 0)\n");
    same("in x, y\nout def r = x or y\n", "in x, y\nout def r = select(x, 1, lor(y, 0))\n");
    // the precedences: not over the comparisons, and over or, the sums over the comparisons; the
    // last branch of an if as far as it goes
    same("in x, y\nout def r = not x < y\n", "in x, y\nout def r = eq(lt(x, y), 0)\n");
    same("in a, b, c\nout def r = a or b and c\n",
         "in a, b, c\nout def r = select(a, 1, select(b, lor(c, 0), 0))\n");
    same("in x, y\nout def r = x + 1 < 2 * y\n", "in x, y\nout def r = lt(x + 1, 2 * y)\n");
    same("in a, b, x\nout def r = if a then 1 else if b then 2 else 3 + x\n",
         "in a, b, x\nout def r = select(a, 1, select(b, 2, 3 + x))\n");
    same("in a\nout def r = 1 + (if a then 1 else 2)\n", "in a\nout def r = 1 + select(a, 1, 2)\n");
    // field by field
    same("in z, x, y\nout if z < 0 then {a = 1, b = x} else {a = 2, b = y}\n",
         "in z, x, y\n"
         "out def a = select(lt(z, 0), 1, 2)\nout def b = select(lt(z, 0), x, y)\n");
  }

  TEST_CASE("the operators give 1 and 0, and a NaN is true") {
    const auto program = compileSderivModule("in x, y\n"
                                             "out def less = x < y\n"
                                             "out def greater = x > y\n"
                                             "out def differ = x != y\n"
                                             "out def both = x and y\n"
                                             "out def either = x or y\n"
                                             "out def neither = not x\n"
                                             "out def pick = if x then 2 else 3\n");
    reader::datafield::GridStore store;
    const double nan = std::nan("");
    // x, y at four points: (1, 2), (0, 0), (NaN, 1), (2.5, 0)
    const std::vector<double> inputs{1.0, 0.0, nan, 2.5, 2.0, 0.0, 1.0, 0.0};
    const auto values = interpretValues(program, store, inputs, 4);
    REQUIRE(values.size() == 7 * 4);
    const auto row = [&](std::size_t output) {
      return std::vector<double>(values.begin() + static_cast<std::ptrdiff_t>(output * 4),
                                 values.begin() + static_cast<std::ptrdiff_t>(output * 4 + 4));
    };
    CHECK(row(0) == std::vector<double>{1, 0, 0, 0});
    CHECK(row(1) == std::vector<double>{0, 0, 0, 1});
    CHECK(row(2) == std::vector<double>{1, 0, 1, 1});
    CHECK(row(3) == std::vector<double>{1, 0, 1, 0});
    CHECK(row(4) == std::vector<double>{1, 0, 1, 1});
    CHECK(row(5) == std::vector<double>{0, 1, 0, 0});
    CHECK(row(6) == std::vector<double>{2, 3, 2, 2});
  }

  TEST_CASE("percentile and median of numbers and of one array, as the core format has them") {
    const auto same = [](const std::string& language, const std::string& expected) {
      CAPTURE(language);
      CHECK(compileSderivModule(language).fingerprint() ==
            compileSderivModule(expected).fingerprint());
    };
    same("in x, y, z\nout def m = median(x, y, z)\n",
         "in x, y, z\nout def m = percentile(50, x, y, z)\n");
    same("in x, y, z\nout def m = median([x, y, z])\n",
         "in x, y, z\nout def m = percentile(50, x, y, z)\n");
    same("in x, y\nout def m = percentile(90, [x, y, 2 * x])\n",
         "in x, y\nout def m = percentile(90, x, y, 2 * x)\n");
    same("in x\nout def m = median([x * k for k in range(3)])\n",
         "in x\nout def m = percentile(50, x * 0, x * 1, x * 2)\n");
    // the values in the order given
    const Program program = compileSderivModule("in p, y, x\nout def m = percentile(p, y, x)\n");
    const Node& node = program.arena()[program.roots()[0]];
    REQUIRE(node.kind == Kind::Percentile);
    CHECK(node.argCount == 2);
    // a definition of the name hides it
    reader::datafield::GridStore store;
    const auto values =
        interpretValues(compileSderivModule("in x\ndef median(a) = 2 * a\nout def m = median(x)\n"),
                        store,
                        {3.0},
                        1);
    CHECK(values == std::vector<double>{6.0});

    mustReject("out r = median()\n", "takes numbers, or one array of them");
    mustReject("out r = percentile(50)\n", "takes the percentile and numbers");
    mustReject("in x\nout r = percentile([1, 2], x)\n",
               "the percentile of `percentile` is a number");
    mustReject("in x, y\nout r = median([x, [y]])\n", "takes numbers, or one array of them");
    mustReject("in x\nout r = median({a = x})\n", "takes numbers, or one array of them");
  }

  TEST_CASE("comparisons do not chain, and the negation is not") {
    mustReject("in x, y, z\nout r = x < y < z\n", "comparisons do not chain");
    mustReject("in x, y, z\nout r = x == y != z\n", "comparisons do not chain");
    mustReject("in x\nout r = !x\n", "the negation is `not`");
  }

  TEST_CASE("a character that is not in the language is named as a whole") {
    // the minus sign of a text that was copied
    mustReject("in x\nout r = x − 1\n", "unexpected character '−'");
    mustReject("in x\nout r = x $ 1\n", "unexpected character '$'");
    // a file in another encoding
    mustReject("in x\nout r = \xe4\n", "unexpected character '\\xe4'");
    mustReject("in x\nout r = if x then 1\n", "expected `else`");
    mustReject("in x\nout r = 1 + if x then 1 else 2\n",
               "an expression of `if` stands in parentheses here");
  }

  TEST_CASE("backslashes and quotes survive a file path") {
    const auto program = mustCompile(EscapedPath);
    REQUIRE(program.grids().size() == 1);
    CHECK(program.grids().at(0).path == R"(C:\models\a"b.nc)");
  }

  // ------------------------------------------------------------- blocks ---

  TEST_CASE("a block defines names an expression alone reads, in any order") {
    reader::datafield::GridStore store;
    const auto at3 = [&](const std::string& source) {
      CAPTURE(source);
      return interpretValues(compileSderivModule(source), store, {3.0}, 1);
    };
    using Values = std::vector<double>;
    CHECK(at3("in x\nout u = def a = b + 1 def b = 2 * x in a * b\n") == Values{42.0});
    CHECK(at3("in x\nout u = def a = def b = x in b * b in a + 1\n") == Values{10.0});

    // its names come before those outside: of a parameter, an input, a constant, a dataset
    CHECK(at3("in x\ndef f(x) = def y = x + 1 in def x = 5 in x * y\nout u = f(2) + x\n") ==
          Values{18.0});
    CHECK(at3("in x\nout u = def pi = 2 in pi * x\nout v = pi - pi\n") == Values{6.0, 0.0});
    CHECK(at3("in x\ndataset m (kind = \"inline\", components = (\"rho\"), knots = ((0, 1)),\n"
              "  values = ((1), (2)), interpolation = \"linear\")\n"
              "out u = def m = {rho = x} in m.rho\n") == Values{3.0});

    // a function reads the names of its block, of every call of the definition around it and of
    // every element of the comprehension around it
    CHECK(at3("in x\nout u = def k = 3 * x def f(v) = v * k in f(1) + f(k)\n") == Values{90.0});
    CHECK(at3("in x\nout u = def g(v) = f(v) + 1 def f(v) = v * x in g(2)\n") == Values{7.0});
    CHECK(at3("in x\ndef f(p) = def q = p * p def g(r) = r + q in g(1) + g(2)\n"
              "out u = f(x) + f(1)\n") == Values{26.0});
    CHECK(at3("in x\nout u = sum([def f(w) = w * v in f(x) for v in range(3)])\n") == Values{9.0});
    CHECK(at3("in x\nout u = def f(v) = v * x in sum([f(v) + v for v in range(3)])\n") ==
          Values{12.0});

    // one without parameters may take the name of a function, as in the module: read where the
    // name is, whether the value of the block reads it or not
    CHECK(at3("in x\nout u = def max = 7 in max(max, x)\n") == Values{7.0});
    CHECK(at3("in x\nout u = def max = 7 in max(2, x)\n") == Values{3.0});

    // a block is an expression: an argument, a branch, the record of the outputs, what a state
    // starts with and its next value
    CHECK(
        at3("in x\nout u = max(def a = x in a * a, 1) + (if x > 0 then def a = 1 in a else 0)\n") ==
        Values{10.0});
    CHECK(at3("in x\nout (def a = x in {u = a, v = 2 * a})\n") == Values{3.0, 6.0});
    const auto state = compileSderivModule("in x\nstate s = def a = 2 in a * 3\n"
                                           "next s = def t = s + x in t\nout u = s\n");
    REQUIRE(state.state().size() == 1);
    CHECK(state.state().front().initial == 6.0);

    // with types, as those of the module
    CHECK(at3("in x\ntype p = {a, b}\n"
              "out u = def f(v : p) : number = v.a + v.b in f({b = x, a = 1, c = 9})\n") ==
          Values{4.0});
  }

  TEST_CASE("a block has the rules of the module, and its errors") {
    mustReject("in x\nout u = def a = 1 def a = 2 in a\n", "duplicate definition `a`");
    mustReject("in x\nout u = def a = b def b = c + x def c = a in 1\n",
               "`a` is defined in terms of itself, through `b`, `c`");
    mustReject("in x\ndef f(x) = def x = x + 1 in x\nout u = f(x)\n",
               "`x` is defined in terms of itself");
    mustReject("in x\nout u = def f(v) = f(v) in f(x)\n", "`f` is defined in terms of itself");
    mustReject("in x\ndef f(v) = def g(w) = f(w) in g(v)\nout u = f(x)\n",
               "`f` is defined in terms of itself");
    // the names and the types are checked also in what nothing reads, here and in the module
    mustReject("in x\nout u = def a = dept in x\n", "`dept` is not declared");
    mustReject("in x\nout u = def a : elastik = x in x\n", "unknown type `elastik`");
    mustReject("in x\ndef f(v : elastik) = v\nout u = x\n", "unknown type `elastik`");
    mustReject("in x\ndef f(v) = v : elastik\nout u = x\n", "unknown type `elastik`");

    mustReject("in x\nout u = def f(a, b) = a in f(x)\n", "`f` expects 2 arguments, got 1");
    mustReject("in x\nout u = def f(a) = a in f + x\n", "`f` expects 1 argument, got 0");
    mustReject("in x\nout u = def a = x in a(2)\n", "`a` is a value here, and no function");
    mustReject("in x\nout u = def m = {rho = 3} in m.rho(x)\n",
               "`m` is a value here, so `m.rho` is no function");
    mustReject("in x\nout u = def max(a) = a in max(x)\n",
               "`max` takes parameters and has the name of a constant or function");

    mustReject("in x\nout u = def a = 1\nout v = 2\n",
               "`in` and its value are expected, not 'out'");
    mustReject("in x\nout u = def a = 1\n", "`in` and its value are expected, not the end");
  }

  TEST_CASE("a definition of a block is shared, not duplicated") {
    const auto program = mustCompile(SharedSubexpression);
    int sqrtCount = 0;
    for (std::size_t i = 0; i < program.arena().size(); ++i) {
      const auto& node = program.arena()[static_cast<NodeId>(i)];
      if (node.kind == Kind::PW && node.fn == Fn::Sqrt) {
        ++sqrtCount;
      }
    }
    CHECK(sqrtCount == 1);
  }

  // --------------------------------- fixed values, loops and arguments ---

  TEST_CASE("the program fixes numbers, lengths and what the exact and IEEE operations make") {
    // the length of an array made of the value
    const auto fixed = [](const std::string& value) {
      const std::string source = "def f(n : fixed) = len(range(n))\nout u = f(" + value + ")\n";
      CAPTURE(source);
      const auto program = compileSderivModule(source);
      const Node& node = program.arena()[program.roots()[0]];
      REQUIRE(node.kind == Kind::Const);
      return node.value;
    };
    CHECK(fixed("3") == 3.0);
    CHECK(fixed("2 * 3 - 4 / 2 + 1") == 5.0);
    CHECK(fixed("len([1, 2]) + 1") == 3.0);
    CHECK(fixed("sqrt(9) + abs(-2) + rcp(0.5)") == 7.0);
    CHECK(fixed("floor(3.7) + ceil(0.2) + round(1.5) + sign(8)") == 7.0);
    CHECK(fixed("min(3, 4, 2) + max(1, 2) + mod(-1, 3)") == 6.0);
    CHECK(fixed("1 + (2 < 3) + (2 >= 3) + (not 0) + (1 != 2)") == 4.0);
    CHECK(fixed("if 2 > 1 and not 0 or 0 then 5 else 6") == 5.0);
    CHECK(fixed("select(0, 3, 4) + land(1, 2) + lor(0, 0) + eq(1, 1)") == 6.0);
    CHECK(fixed("median(1, 9, 3) + percentile(100, [2, 1])") == 5.0);
    CHECK(fixed("fold s = 0 for k in range(4) next s + k") == 6.0);
    // a definition, a field, an element and the parameter of a function that says nothing
    CHECK(fixed("def p = {n = [4, 5]} in p.n[1]") == 5.0);
    CHECK(fixed("def twice(v) = 2 * v in twice(2)") == 4.0);

    // not a value of the point, nor one whose last bits depend on the math library
    const auto refused = [](const std::string& value, const std::string& why) {
      mustReject("in x\nstate s = 0\nnext s = x\ndef f(n : fixed) = 1\nout u = f(" + value + ")\n",
                 "the argument n of f is a value the program fixes, not " + why);
    };
    refused("x", "one of the point");
    refused("[1, 2 * x]", "one of the point");
    refused("s", "one of the point");
    refused("round(exp(1))", "one of `exp`, whose last bits depend on the math library");
    refused("2 ** 3", "one of `pow`, whose last bits depend on the math library");
    refused("exp(1) * x", "one of the point");
    refused("f64(2)", "a converted one");
    mustReject("out u = len(range(round(exp(1))))\n",
               "the argument of `range` is a whole number the program fixes, not one of `exp`");
    mustReject(
        "state s = exp(1)\nnext s = s\nout u = s\n",
        "the initial value of the state `s` is a number the program fixes, not one of `exp`");
  }

  TEST_CASE("a parameter, a value and a definition may be fixed, of any form or of a type") {
    CHECK(compileSderivModule("in x\n"
                              "def f(c : fixed number[2], p : fixed {a}, n : fixed) : number = \n"
                              "  c[1] * x + p.a + n\n"
                              "def n : fixed = 3\n"
                              "out u = f([1, 2], {b = 0, a = 4}, (n + 1 : fixed))\n")
              .fingerprint() ==
          compileSderivModule("in x\nout u = 2 * x + 4 + (3 + 1)\n").fingerprint());
    mustReject("in x\ndef f(c : fixed number[2]) = 1\nout u = f([1, x])\n",
               "the argument c of f is a value the program fixes, not one of the point");
    mustReject("in x\ndef f(c : fixed number[2]) = 1\nout u = f(1)\n",
               "the argument c of f is no `fixed number[2]`: it is a number");
    mustReject("in x\ndef n : fixed = 2 * x\nout u = n\n",
               "the value of n is a value the program fixes, not one of the point");
    mustReject("in x\nout u = (x : fixed)\n",
               "the value is a value the program fixes, not one of the point");
    mustReject("in x : fixed\nout u = x\n",
               "the input `x` is a value of the point, and none that is fixed");
    mustReject("type t = {a : fixed}\nout u = 1\n",
               "`fixed` says what a parameter or a value is as a whole");
    mustReject("def f(a, b, a) = a\nout u = 1\n", "the definition `f` has the parameter `a` twice");
  }

  TEST_CASE("a length in a type is a number the program fixes") {
    const std::string sum = "def f(w : number[n][2], n : fixed) = w[n - 1][0]\n";
    CHECK(
        compileSderivModule("in x\n" + sum + "out u = f([[1, 2], [x, 3]], 2)\n").outputs().size() ==
        1);
    mustReject("in x\n" + sum + "out u = f([[1, 2], [x, 3]], 3)\n",
               "the argument w of f is no `number[n = 3][2]`: it is an array of 2");
    mustReject("in x\n" + sum + "out u = f([[1, 2], [x]], 2)\n",
               "the argument w of f, element 1, is no `number[2]`: it is an array of 1");
    // of a type of the module, that of its definitions
    const std::string pair = "in x\ndef n = 1 + 1\ntype pair = number[n]\ndef f(w : pair) = w[1]\n";
    CHECK(compileSderivModule(pair + "out u = f([1, x])\n").fingerprint() ==
          compileSderivModule("in x\nout u = x\n").fingerprint());
    mustReject(pair + "out u = f([1, x, 2])\n", "the argument w of f is no `pair`");
    mustReject("in x\ntype t = number[m]\nout u = x\n", "`m` is not declared");
    mustReject("in x\nout u = ([1, 2] : number[x])[0]\n",
               "the length of an array is a whole number the program fixes, not one of the point");
    mustReject("in x\ndef a : number[len(a)] = [x]\nout u = a[0]\n",
               "`a` is defined in terms of itself");
    mustReject("out u = ([1, 2] : number[1.5])[0]\n",
               "the length of an array is a whole number from 1, not 1.5");
    mustReject("out u = ([1, 2] : number[0])[0]\n",
               "the length of an array is a whole number from 1, not 0");
  }

  TEST_CASE("an if whose condition the program fixes is its branch, and the other no part of it") {
    const auto same = [](const std::string& source, const std::string& expected) {
      CAPTURE(source);
      CHECK(compileSderivModule(source).fingerprint() ==
            compileSderivModule(expected).fingerprint());
    };
    const std::string shifted = "in x\nout {a = x, b = 1, c = 2}\n";
    same("in x\ndef shift(w, x) = [if k == 0 then x else w[k - 1] for k in range(len(w))]\n"
         "def w = shift([1, 2, 3], x)\nout {a = w[0], b = w[1], c = w[2]}\n",
         shifted);
    // a definition only that branch reads, too, and one of the module
    same("in x\ndef shift(w, x) =\n"
         "  [def before = w[k - 1] in if k == 0 then x else before for k in range(len(w))]\n"
         "def w = shift([1, 2, 3], x)\nout {a = w[0], b = w[1], c = w[2]}\n",
         shifted);
    same("in x\ndef wrong = [1, 2][5]\nout u = if 1 > 2 then wrong else x\n", "in x\nout u = x\n");
    // the second operand of `and` and `or`, where the first decides
    same("in x\ndef w = [x, 2]\nout u = sum([k > 0 and w[k - 1] for k in range(3)])\n",
         "in x\nout u = 0 + lor(x, 0) + lor(2, 0)\n");
    same("in x\ndef w = [x, 2]\nout u = sum([k == 0 or w[k - 1] for k in range(3)])\n",
         "in x\nout u = 1 + lor(x, 0) + lor(2, 0)\n");
    // a NaN is true, as in a select; and conditions in an array choose element by element
    same("in x\nout u = if nan then x else [1, 2][5]\n", "in x\nout u = x\n");
    same("in x\nout {u = (if [1, 0, x] then x else 2)[0], v = (if [1, 0, x] then x else 2)[1],\n"
         "     w = (if [1, 0, x] then x else 2)[2]}\n",
         "in x\nout {u = x, v = 2, w = select(x, x, 2)}\n");

    // where the value is read, the error is there; and the names are checked in both branches
    mustReject("in x\ndef wrong = [1, 2][5]\nout u = if 1 < 2 then wrong else x\n",
               "the index is a whole number from 0 to 1, not 5");
    mustReject("in x\nout u = def wrong = [1, 2][5] in if x > 2 then wrong else x\n",
               "the index is a whole number from 0 to 1, not 5");
    mustReject("in x\nout u = if 1 < 2 then x else dept\n", "`dept` is not declared");
    // one read twice, by calls of one function with the same arguments, is one twice
    mustReject("in x\ndef f(k) = [1, 2][k]\ndef a = f(2)\n"
               "out u = if 0 then a else 1\nout v = f(2)\n",
               "the index is a whole number from 0 to 1, not 2");
  }

  TEST_CASE("a loop is its unrolling") {
    const auto same = [](const std::string& source, const std::string& expected) {
      CAPTURE(source);
      CHECK(compileSderivModule(source).fingerprint() ==
            compileSderivModule(expected).fingerprint());
    };
    same("in x\nout u = fold s = x for k in range(3) next s * x + k\n",
         "in x\nout u = ((x * x + 0) * x + 1) * x + 2\n");
    // over any array, its start one of the point; as the index, the value is a name of the body
    // only
    same("in x, y\ndef s = 7\nout u = fold s = s for v in [x, y] next max(s, v)\n",
         "in x, y\nout u = max(max(7, x), y)\n");
    // a record carries several values, by their names, in the order of the first
    same("in x\nout fold f = {a = 0, b = 1} for k in range(2) next {b = f.a + f.b, a = f.b * x}\n",
         "in x\nout a = (0 + 1) * x\nout b = 1 * x + (0 + 1)\n");
    // a number of the start stands for every number of the next value, from the first iteration on
    same("in x\nout {u = (fold p = 0 for k in range(2) next max(p, [x, k]))[1]}\n",
         "in x\nout u = max(max(0, 0), 1)\n");
    same("in x\ndef r = fold p = {m = 0, n = 0} for k in range(2) next\n"
         "  {m = p.n, n = p.m + [x, k]}\nout u = r.m[1]\n",
         "in x\nout u = 0 + 0\n");
    // every iteration may widen another number; what fails before all are found may be right then
    same("in x\ndef z = fold z = [0, 0, 0] for k in range(3) next\n"
         "  [if j == k then [x, k] else z[j] for j in range(3)]\nout u = z[0][0] + z[2][1]\n",
         "in x\nout u = x + 2\n");
    same("in x\ndef r = fold b = {a = 0, c = 0, n = 0} for k in range(3) next\n"
         "  {a = if k == 0 then b.c else b.a, c = if k == 1 then [x, 3] else b.c,\n"
         "   n = if k == 2 then len(b.a) else 0}\nout u = r.n * r.c[0]\n",
         "in x\nout u = 2 * x\n");
    // a loop in a loop, and in a function; the body goes as far as an expression does
    same("in x\ndef power(x, n : fixed) = fold p = 1 for k in range(n) next p * x\n"
         "out u = fold s = 0 for n in [1, 2] next s + power(x, n)\n",
         "in x\nout u = (0 + 1 * x) + 1 * x * x\n");
    same("in x\nout u = fold s = 0 for i in range(2) next fold s = s for j in range(2) next\n"
         "  s + x * (2 * i + j)\n",
         "in x\nout u = 0 + x * (2 * 0 + 0) + x * (2 * 0 + 1) + x * (2 * 1 + 0) + x * (2 * 1 + "
         "1)\n");
    // a stop is an `if` that keeps the value
    reader::datafield::GridStore store;
    const auto values = interpretValues(
        compileSderivModule("in x\nout u = fold r = 1 for k in range(20) next\n"
                            "  if abs(r * r - x) < 1e-3 then r else (r + x / r) / 2\n"),
        store,
        {4.0},
        1);
    CHECK(std::abs(values.at(0) - 2.0) < 1e-3);

    mustReject("in x\nout u = fold s = 0 for k in x next s + k\n",
               "a loop runs over an array, not a number");
    mustReject("in x\nout u = fold s = [0, 0] for k in range(2) next x\n",
               "the next value of `s` has the shape of its first value, and a number has not");
    mustReject("in x\nout u = (fold s = {a = 0} for k in range(2) next {b = x}).a\n",
               "the next value of `s` has the shape of its first value, and a record of b has not");
    mustReject("in x\nout u = fold s = 0 for k in range(2) next [s, x]\n",
               "the next value of `s` holds `s` itself as a part");
    mustReject("in x\nout u = fold s = 0 for k in range(2) next {a = s}\n",
               "the next value of `s` holds `s` itself as a part");
    mustReject("in x\nout u = fold s = s for k in range(2) next s\n", "`s` is not declared");
    mustReject("in x\nout u = (fold s = 0 for k in range(2) next s) + k\n", "`k` is not declared");
    mustReject("in x\nout u = fold k = 0 for k in range(2) next k\n",
               "the loop has `k` as its value and as its index");
    mustReject("in x\nout u = fold * x\n", "a loop is `fold s = c for k in range(n) next e`");
    mustReject("in x\nout u = fold s = 0 next s for k in range(2)\n", "expected `for`, got 'next'");
  }

  TEST_CASE("an argument may be given by the name of its parameter, after those by position") {
    const auto same = [](const std::string& call) {
      CAPTURE(call);
      CHECK(compileSderivModule("in x, y\ndef f(a, b, n) = a / b - n\nout u = " + call + "\n")
                .fingerprint() ==
            compileSderivModule("in x, y\nout u = x / y - 3\n").fingerprint());
    };
    same("f(x, y, 3)");
    same("f(x, y, n = 3)");
    same("f(x, b = y, n = 3)");
    same("f(n = 3, b = y, a = x)");
    same("def f(b, n, a) = a / b - n in f(y, a = x, n = 3)");
    const auto reject = [](const std::string& call, const std::string& fragment) {
      mustReject("in x, y\ndef f(a, b, n) = a / b - n\nout u = " + call + "\n", fragment);
    };
    reject("f(x, m = 1, n = 3)", "`f` has no parameter `m`; it has a, b, n");
    reject("f(x, y, a = 3)", "the parameter `a` of `f` is given twice");
    reject("f(x, n = 3, n = 4)", "the parameter `n` of `f` is given twice");
    reject("f(x, n = 3)", "the call of `f` does not give its parameter `b`");
    reject("f(x, y, 1, 2, n = 3)", "`f` expects 3 arguments, got 5");
    reject("f(x, b = y, 3)", "the arguments by position come before those by name");
    reject("max(x, b = y)", "`max` takes its arguments by position, and none by a name, as `b`");
    reject("def max = 1 in max(x, b = y)", "`max` takes its arguments by position");
    mustReject("in x\ndataset m (kind = \"asagi\", path = \"m.nc\", components = (\"a\"), "
               "interpolation = \"linear\")\nout u = m.a(x = x)\n",
               "`m.a` takes its arguments by position");
  }

  // ------------------------------------------------- records and arrays ---

  TEST_CASE("a record holds named values, which operations take field by field") {
    // the fields of shallow in another order: matched by name, in the order of deep
    const auto records = compileSderivModule("in z\n"
                                             "def deep = {rho = 2700, mu = 3e10}\n"
                                             "def shallow = {mu = 1e10 + z, rho = 2600 - 0.5 * z}\n"
                                             "out select(lt(z, -2000), deep, shallow)\n");
    const auto numbers =
        compileSderivModule("in z\n"
                            "out def rho = select(lt(z, -2000), 2700, 2600 - 0.5 * z)\n"
                            "out def mu = select(lt(z, -2000), 3e10, 1e10 + z)\n");
    REQUIRE(records.outputs().size() == 2);
    CHECK(records.outputs()[0].name == "rho");
    CHECK(records.outputs()[1].name == "mu");
    CHECK(records.fingerprint() == numbers.fingerprint());
    // a number with every field, and a field of a record
    const auto scaled = compileSderivModule("in x\n"
                                            "def p = {a = x, b = 2 * x}\n"
                                            "out 0.5 * p + {b = 1, a = 2}\n"
                                            "out def c = p.b\n");
    reader::datafield::GridStore store;
    const auto values = interpretValues(scaled, store, {3.0}, 1);
    CHECK(values == std::vector<double>{3.5, 4.0, 6.0});
  }

  TEST_CASE("a function takes and gives records, and a grid samples all of its components") {
    const auto records =
        compileSderivModule("in x, y, z\n"
                            "dataset m (kind = \"asagi\", path = \"model.nc\", components = "
                            "(\"rho\", \"vp\", \"vs\"),\n"
                            "        interpolation = \"linear\")\n"
                            "def lame(p) = {rho = p.rho, mu = p.rho * p.vs ** 2,\n"
                            "               lambda = p.rho * (p.vp ** 2 - 2 * p.vs ** 2)}\n"
                            "out lame(m(x, y, z))\n");
    const auto numbers = compileSderivModule(
        "in x, y, z\n"
        "dataset m (kind = \"asagi\", path = \"model.nc\", components = (\"rho\", \"vp\", "
        "\"vs\"),\n"
        "        interpolation = \"linear\")\n"
        "out def rho = m.rho(x, y, z)\n"
        "out def mu = m.rho(x, y, z) * m.vs(x, y, z) ** 2\n"
        "out def lambda = m.rho(x, y, z) * (m.vp(x, y, z) ** 2 - 2 * m.vs(x, y, z) ** 2)\n");
    CHECK(records.fingerprint() == numbers.fingerprint());
    int lookups = 0;
    for (std::size_t i = 0; i < records.arena().size(); ++i) {
      lookups += records.arena()[static_cast<NodeId>(i)].kind == Kind::Lookup ? 1 : 0;
    }
    CHECK(lookups == 3);
  }

  TEST_CASE("arrays and matrices, their elements and the intrinsics of them") {
    const auto program = compileSderivModule(
        "in x, y, z\n"
        "def n = [x, y, z]\n"
        "def s = [[1, 2, 3], [2, 4, 5], [3, 5, 6]]\n"
        "out def a = dot(matmul(s, n), n)\n"
        "out def b = norm(cross(n, [0, 0, 1]))\n"
        "out def c = det(s) + trace(s)\n"
        "out def d = transpose(s)[0][2] + s[2][0] + len(n) + sum(range(4)) + max([x, y, z]) +\n"
        "            min(n)\n"
        "out def e = matmul(n, s)[1]\n"
        "out def f = matmul(eye(3), n)[3 - 1] + (n * 2)[0]\n"
        "def twice(v) = 2 * v\n"
        "out def h = sum(twice(range(3)))\n");
    reader::datafield::GridStore store;
    const auto values = interpretValues(program, store, {1.0, 2.0, 3.0}, 1);
    REQUIRE(values.size() == 7);
    CHECK(values[0] == 157.0);
    CHECK(values[1] == std::sqrt(5.0));
    CHECK(values[2] == 10.0);
    CHECK(values[3] == 19.0);
    CHECK(values[4] == 25.0);
    CHECK(values[5] == 5.0);
    CHECK(values[6] == 6.0);
    // a definition may take the name of an intrinsic, which it hides
    const auto hidden = compileSderivModule("in x\ndef sum(a, b) = a - b\nout def r = sum(x, 1)\n");
    CHECK(interpretValues(hidden, store, {5.0}, 1) == std::vector<double>{4.0});
  }

  TEST_CASE("records and arrays that do not fit, and what is not a number, are errors") {
    const auto reject = [](const std::string& source, const std::string& fragment) {
      bool thrown = false;
      try {
        static_cast<void>(compileSderivModule(source));
      } catch (const SderivError& error) {
        thrown = true;
        const std::string message = error.what();
        CAPTURE(message);
        CAPTURE(fragment);
        CHECK(message.find(fragment) != std::string::npos);
      }
      CAPTURE(source);
      CHECK(thrown);
    };
    reject("out {a = 1} + {b = 2}\n",
           "the operands of `+` do not fit: a record of a and a record of b");
    reject("out def r = sum([1, 2] + [1, 2, 3])\n",
           "the operands of `+` do not fit: an array of 2 and an array of 3");
    reject("in x\nout def r = x.rho\n", "`.rho` is a field of a record, not of a number");
    reject("out def r = {a = 1}.b\n", "a record of a has no field `b`");
    reject("out def r = [1, 2][2]\n", "the index is a whole number from 0 to 1, not 2");
    reject("in x\nout def r = [1, 2][x]\n", "the index is a whole number the program fixes");
    reject("out def r = {a = {b = 1}}\n", "the output `a` is a number, not a record of b");
    reject("out [1, 2]\n", "`out` of an expression gives the fields of a record as outputs");
    reject("out {a = [1, 2]}\n", "the output `a` is a number, not an array of 2");
    reject("out def r = {a = 1, a = 2}.a\n", "the record has the field `a` twice");
    reject("out def r = matmul([1, 2], [3, 4])\n", "their product is dot(a, b)");
    reject("out def r = det([[1, 2], [3, 4], [5, 6]])\n", "takes a square matrix, not 3 by 2");
    reject("out def r = det(eye(4))\n", "takes a matrix of 1 by 1 to 3 by 3");
    reject("out def r = cross([1, 2], [3, 4])\n", "takes two vectors of 3");
    reject("in x\nout def r = sum(x)\n", "`sum` takes an array, not a number");
    reject("in x\nout def r = len(range(x))[0]\n", "a whole number the program fixes");
    reject("check {a = 1}, \"never\"\nout def r = 1\n",
           "the condition of a check is a number, not a record of a");
  }

  TEST_CASE("a type names the form of a value, which a value of it takes") {
    registerRecordType("elastic", {"rho", "mu", "lambda"});
    // a record with more fields is of the type, as its fields of the type
    const auto typed = compileSderivModule(
        "in x\n"
        "type velocities = {rho, vp, vs}\n"
        "def lame(p : velocities) : elastic =\n"
        "  {rho = p.rho, mu = p.rho * p.vs ** 2, lambda = p.rho * (p.vp ** 2 - 2 * p.vs ** 2)}\n"
        "def v = {qp = 100, rho = 2700 + x, vp = 6000, vs = 3464}\n"
        "out lame(v) : elastic\n");
    REQUIRE(typed.outputs().size() == 3);
    CHECK(typed.outputs()[0].name == "rho");
    CHECK(typed.outputs()[1].name == "mu");
    CHECK(typed.outputs()[2].name == "lambda");
    const auto untyped =
        compileSderivModule("in x\n"
                            "out def rho = 2700 + x\n"
                            "out def mu = (2700 + x) * 3464 ** 2\n"
                            "out def lambda = (2700 + x) * (6000 ** 2 - 2 * 3464 ** 2)\n");
    CHECK(typed.fingerprint() == untyped.fingerprint());
    // arrays of a length, and records of records
    const auto nested = compileSderivModule("in x\n"
                                            "type side = {material : elastic, normal : number[3]}\n"
                                            "def s : side = {normal = [x, 0, 1], material =\n"
                                            "  {lambda = 2, mu = 1, rho = 3}, extra = 5}\n"
                                            "out def a = s.material.mu + s.normal[0]\n");
    reader::datafield::GridStore store;
    CHECK(interpretValues(nested, store, {4.0}, 1) == std::vector<double>{5.0});
  }

  TEST_CASE("a value that is no value of its type, and a type that is none, are errors") {
    registerRecordType("elastic", {"rho", "mu", "lambda"});
    const auto reject = [](const std::string& source, const std::string& fragment) {
      bool thrown = false;
      try {
        static_cast<void>(compileSderivModule(source));
      } catch (const SderivError& error) {
        thrown = true;
        const std::string message = error.what();
        CAPTURE(message);
        CAPTURE(fragment);
        CHECK(message.find(fragment) != std::string::npos);
      }
      CAPTURE(source);
      CHECK(thrown);
    };
    reject("out {rho = 1, mu = 2} : elastic\n",
           "the value is no `elastic`: it has no field `lambda`");
    reject("def f(p : elastic) = p.rho\nout def r = f({rho = 1})\n",
           "the argument p of f is no `elastic`: it has no field `mu`");
    reject("def f(a) : number = [a]\nout def r = f(1)\n",
           "the value of f is no `number`: it is an array of 1");
    reject("out def r = sum([1, 2] : number[3])\n", "is no `number[3]`: it is an array of 2");
    reject("type t = {a, b}\nout def r = ({a = 1, b = [2]} : t).a\n",
           "the value, field b, is no `number`: it is an array of 1");
    reject("in x\nout def r = (x : vector)[0]\n", "unknown type `vector`");
    reject("in x : vector\nout def r = 1\n", "unknown type `vector`");
    reject("type elastic = {rho}\nout def r = 1\n", "the type `elastic` is one of SeisSol");
    reject("type t = {a}\ntype t = {b}\nout def r = 1\n", "duplicate type `t`");
    reject("type a = {b : c}\ntype c = {d : a}\nout def r = 1\n", "is defined in terms of itself");
    reject("type t = {a, a}\nout def r = 1\n", "the type has the field `a` twice");
  }

  TEST_CASE("@, comprehensions, and states of arrays and records") {
    const auto program = compileSderivModule(
        "in x, y\n"
        "def m = [[1, 2], [3, 4]]\n"
        "def v = [x, y]\n"
        "out def a = (m @ v)[1] + (v @ m)[0]\n"
        "out def b = sum([i * i for i in range(4)])\n"
        "out def c = [[r[j] for r in m] for j in range(2)][1][0]\n"
        "state peak = {v = [0, 0], n = 0}\n"
        "next peak = {v = [max(peak.v[0], x), max(peak.v[1], y)], n = peak.n + 1}\n"
        "out def p = peak.v[1] + peak.n\n");
    std::vector<std::string> states;
    for (const auto& state : program.state()) {
      states.push_back(state.name);
    }
    CHECK(states == std::vector<std::string>{"peak.v[0]", "peak.v[1]", "peak.n"});
    reader::datafield::GridStore store;
    const std::vector<double> stateValues = {5.0, 6.0, 2.0};
    const auto values = interpretValues(program, store, {1.0, 2.0}, 1, nullptr, &stateValues);
    // m @ v = [5, 11], v @ m = [7, 10]; 0 + 1 + 4 + 9; the transpose of m, [[1, 3], [2, 4]]; and
    // the states of the previous call; then the next states
    REQUIRE(values.size() == 7);
    CHECK(values[0] == 18.0);
    CHECK(values[1] == 14.0);
    CHECK(values[2] == 2.0);
    CHECK(values[3] == 8.0);
    CHECK(values[4] == 5.0);
    CHECK(values[5] == 6.0);
    CHECK(values[6] == 3.0);
    // the next value has the shape of the initial one
    bool thrown = false;
    try {
      static_cast<void>(compileSderivModule("state s = [0, 0]\nnext s = [1]\nout def r = s[0]\n"));
    } catch (const SderivError& error) {
      thrown = true;
      CHECK(std::string(error.what())
                .find("the next value of the state `s` has the shape of "
                      "its initial value") != std::string::npos);
    }
    CHECK(thrown);
  }

  TEST_CASE("a parameter with a signature takes a function, by its name") {
    const auto same = [](const std::string& module, const std::string& written) {
      CAPTURE(module);
      CHECK(compileSderivModule(module).fingerprint() ==
            compileSderivModule(written).fingerprint());
    };
    const std::string heun =
        "in p, dt\n"
        "def heun(f : (number[n], number) -> number[n], x : number[n], u, h) =\n"
        "  def k = f(x, u)\n"
        "  in x + h / 2 * (k + f(x + h * k, u))\n";
    // a scheme of the equation it is given, and the same written out
    const auto oscillator =
        compileSderivModule(heun + "def rhs(x, u) = [x[1], u - x[0]]\n"
                                   "out u = (state x = [1, 0] next heun(rhs, x, p, dt))[0]\n");
    CHECK(oscillator.fingerprint() ==
          compileSderivModule(
              "in p, dt\nstate x = [1, 0]\ndef k = [x[1], p - x[0]]\ndef y = x + dt * k\n"
              "def now = x + dt / 2 * (k + [y[1], p - y[0]])\nnext x = now\nout u = now[0]\n")
              .fingerprint());
    // x = cos(t) to the second order
    CHECK(inCalls(oscillator, {{0.0, 0.1}, {0.0, 0.1}})[1][0] ==
          doctest::Approx(std::cos(0.2)).epsilon(1e-3));

    // definitions of the module and of a block, functions of the language, those of a module
    const std::string apply =
        "in x, y\ndef apply(f : (number, number) -> number, a, b) = f(a, b)\n";
    same(apply + "def g(a, b) = a - b\nout u = apply(g, x, y)\n", "in x, y\nout u = x - y\n");
    same(apply + "out u = def g(a, b) = a - b * x in apply(g, x, y)\n",
         "in x, y\nout u = x - y * x\n");
    same(apply + "out {a = apply(max, x, y), b = apply(b = y, f = pow, a = x)}\n",
         "in x, y\nout a = max(x, y)\nout b = x ** y\n");
    same(apply + "out {a = apply(gt, x, y), b = apply(percentile, x, y), c = apply(min, x, y)}\n",
         "in x, y\nout a = x > y\nout b = percentile(x, y)\nout c = min(x, y)\n");
    same("in x, y, z\nimport rotation\n"
         "def corner(f : (number, number, number) -> number[3][3]) = f(x, y, z)[0][0]\n"
         "out u = corner(rotation.matrix)\n",
         "in x, y, z\nimport rotation\nout u = rotation.matrix(x, y, z)[0][0]\n");
    // one that is given on, and one with a value around it, whose calls are its own
    same(apply + "def twice(f : (number, number) -> number, a) = apply(f, apply(f, a, a), a)\n"
                 "def g(a, b) = a - 2 * b\nout u = twice(g, x)\n",
         "in x, y\ndef v = x - 2 * x\nout u = v - 2 * x\n");
    same(apply + "def shifted(s, a) = def g(a, b) = a + s in apply(g, a, 0)\n"
                 "out u = shifted(1, x) - shifted(2, x) + shifted(1, x)\n",
         "in x, y\nout u = (x + 1) - (x + 2) + (x + 1)\n");

    // a velocity model that is a grid or a formula: a component, or a record of all of them
    const std::string model = "in x, y\n"
                              "dataset m (kind = \"asagi\", path = \"m.nc\", components = "
                              "(\"vs\", \"rho\"), interpolation = \"linear\")\n"
                              "def mu(m : (number, number) -> {rho, vs}, x, y) =\n"
                              "  def v = m(x, y) in v.rho * v.vs ** 2\n"
                              "def at(f : (number, number) -> number) = f(y, x)\n";
    same(model + "def layer(x, y) = {rho = 2600, vs = 10 * y, other = x}\n"
                 "out {a = mu(m, x, y), b = mu(layer, x, y), c = at(m.rho)}\n",
         model + "out a = m.rho(x, y) * m.vs(x, y) ** 2\nout b = 2600 * (10 * y) ** 2\n"
                 "out c = m.rho(y, x)\n");

    // a function without parameters that need it, and the same through two ways: once each
    std::string chain = "in x\ndef g(x) = x + 1\ndef a0(f : (number) -> number, x) = f(x)\n"
                        "def b0(f : (number) -> number, x) = 2 * f(x)\n";
    for (int i = 1; i < 60; ++i) {
      const std::string before = std::to_string(i - 1) + "(f, x)";
      for (const char* name : {"a", "b"}) {
        chain += concat({"def ",
                         name,
                         std::to_string(i),
                         "(f : (number) -> number, x) = a",
                         before,
                         (name[0] == 'a' ? " + b" : " * b"),
                         before,
                         "\n"});
      }
    }
    CHECK(compileSderivModule(chain + "out u = a59(g, x)\n").outputs().size() == 1);
  }

  TEST_CASE("a function that does not fit its signature is an error where it is given") {
    const std::string heun = "in x\n"
                             "def heun(f : (number[n], number) -> number[n], x : number[n]) =\n"
                             "  f(x, 1)\n";
    const std::string takes =
        "the parameter `f` of `heun` takes a function, `(number[n], number) -> number[n]`";
    // its value, and what it takes, at the call, line 5
    mustReject(heun + "def g(x, u) = x[0]\nout u = heun(g, [x, x])[0]\n",
               "5:14: resolve: the value of g, given for the parameter `f` of `heun`, is no "
               "`number[n = 2]`: it is a number");
    mustReject(heun + "def g(x : number[3], u) = x\nout u = heun(g, [x, x])[0]\n",
               "5:14: resolve: the argument x of g is no `number[3]`: it is an array of 2");
    mustReject(heun + "def g(x) = x\nout u = heun(g, [x, x])[0]\n",
               takes + ", and `g` takes 1 argument");
    mustReject(heun + "out u = heun(max, [x, 1])[0] + heun(abs, [x, 1])[0]\n",
               takes + ", and `abs` takes 1 argument");
    mustReject(heun + "out u = heun(cross, [x, 1])[0]\n",
               "`cross` takes a vector, an array of numbers, not a number");
    // what is no function, also in a definition that nothing reads
    mustReject(heun + "def v = heun(x, [x, x])\nout u = x\n", takes + ", and `x` is none");
    mustReject(heun + "def v = heun(v0, [x, x])\nout u = x\n", takes + ", and `v0` is none");
    mustReject(heun + "out u = heun(x + 1, [x, x])[0]\n", takes + ", which is given by its name");
    mustReject(heun + "out u = def p = {f = x} in heun(p.f, [x, x])[0]\n", "and `p.f` is none");
    // one that keeps a state, one that takes a function, one that needs a fixed value, itself
    mustReject(heun + "state def g(x, u) = state s = 0 next s + x\nout u = heun(g, [x, x])[0]\n",
               "without a state, and `g` keeps one per call");
    mustReject(heun + "def g(f : (number) -> number, x) = f(x)\nout u = heun(g, [x, x])[0]\n",
               "of values, and `g` takes a function itself");
    mustReject(heun + "def g(x, n : fixed) = n * x\nout u = heun(g, [x, x])[0]\n",
               "the argument 2 of `g` is a value the program fixes, which the signature does not");
    mustReject("in x\ndef f(g : (number) -> number, x) = g(x)\ndef h(x) = f(h, x)\nout u = h(x)\n",
               "`h` is defined in terms of itself");
    CHECK(compileSderivModule("in x\ndef f(g : (number, fixed) -> number, x) = g(x, 2)\n"
                              "def h(x, n : fixed) = x * sum(range(n))\nout u = f(h, x)\n")
              .outputs()
              .size() == 1);
    mustReject("in x\ndef f(g : (fixed) -> number, x) = g(x)\ndef h(n) = n\nout u = f(h, x)\n",
               "the argument 1 of g is a value the program fixes, not one of the point");

    // in the body, it is a function and no value, of as many arguments as the signature says
    mustReject("in x\ndef f(g : (number) -> number, x) = g + x\nout u = f(abs, x)\n",
               "`g` is a function here, `(number) -> number`: it is called, or given for a "
               "parameter that takes one");
    mustReject("in x\ndef f(g : (number) -> number, x) = g(x, x)\nout u = f(abs, x)\n",
               "`g` expects 1 argument, got 2");
    mustReject("in x\ndef f(g : (number) -> number, x) = g(x = x)\nout u = f(abs, x)\n",
               "`g` takes its arguments by position");
    mustReject("in x\ndef f(g : (number) -> {a}, x) = g.a(x)\nout u = f(abs, x)\n",
               "a field of its value is `g(...).a`");
    mustReject("in x\ndef f(g, x) = g(x)\nout u = f(abs, x)\n",
               "`g` is a value here, and no function; a parameter that takes a function has a "
               "signature, as `g : (number) -> number`");
    // a signature is of a parameter alone
    mustReject("in x\ndef f(g : () -> number) = 1\nout u = x\n", "a function takes an argument");
    mustReject("in x\ndef f(g : (number) number) = 1\nout u = x\n", "expected '->', got 'number'");
    mustReject("in x\ntype t = (number) -> number\nout u = x\n", "is no type of a value");
    mustReject("in x\ndef f(g : ((number) -> number) -> number) = 1\nout u = x\n",
               "a function that takes one is no argument");
  }

  TEST_CASE("a length in the type of a parameter that is nothing else is that of the argument") {
    const auto same = [](const std::string& module, const std::string& written) {
      CAPTURE(module);
      CHECK(compileSderivModule(module).fingerprint() ==
            compileSderivModule(written).fingerprint());
    };
    same("in x, y\ndef mean(w : number[n]) = sum(w) / n\nout {a = mean([x, y]), b = mean([x])}\n",
         "in x, y\nout a = (x + y) / 2\nout b = x / 1\n");
    same("in x, y\ndef f(p : {w : number[n][m], v : number[m]}) : number[m] =\n"
         "  [sum([p.w[i][j] for i in range(n)]) * p.v[j] for j in range(m)]\n"
         "out u = f({v = [x, y], w = [[x, 1], [y, 2], [1, y]]})[1]\n",
         "in x, y\nout u = (1 + 2 + y) * y\n");
    // the length of another, and a function whose lengths are those of every call
    same("in x, y\ndef difference(a : number[n]) : number[n - 1] =\n"
         "  [a[k + 1] - a[k] for k in range(n - 1)]\n"
         "def twice(f : (number[n]) -> number[m], a) = f(f(a))\n"
         "out u = twice(difference, [x, y, 1])[0]\n",
         "in x, y\nout u = (1 - y) - (y - x)\n");
    mustReject("in x\ndef f(a : number[n], b : number[n]) = a[0]\nout u = f([x, 1], [x, 1, 2])\n",
               "the argument b of f is no `number[n = 2]`: it is an array of 3");
    mustReject("in x\ndef f(a : number[n]) = a[0]\nout u = f(x)\n",
               "the argument a of f is no `number[n]`: it is a number");
    mustReject("in x\ndef twice(f : (number[n]) -> number[n], a) = f(f(a))\n"
               "def g(a : number[n]) = a[0]\nout u = twice(g, [x, 1])\n",
               "is no `number[n = 2]`: it is a number");
    // a name that is something else is that: of the module, of a parameter, of what is around it
    mustReject("in x\ndef n = 3\ndef f(a : number[n]) = a[0]\nout u = f([x, 1])\n",
               "is no `number[n = 3]`: it is an array of 2");
    mustReject("in x\ndef f(a : number[n]) = def g(b : number[n]) = b[0] in g([1, 2, 3])\n"
               "out u = f([x, 1])\n",
               "the argument b of g is no `number[n = 2]`: it is an array of 3");
    mustReject("in x\ndef f(a : number[n + 1]) = a[0]\nout u = f([x, 1])\n",
               "`n` is not declared; a length that the argument gives is its name alone");
    mustReject("in x\ndef f(a) : number[n] = [a]\nout u = f(x)[0]\n",
               "`n` is not declared; a length");
    mustReject("in x\ntype t = number[n]\nout u = x\n", "`n` is not declared; a length");
  }

  TEST_CASE("a state of an expression has its first value, its next one, and that as its value") {
    using Names = std::vector<std::string>;
    using Calls = std::vector<std::vector<double>>;
    // the program of the declared state, but for its name
    const auto sum = compileSderivModule("in x\nout u = state s = 1 next s + x\n");
    CHECK(sum.fingerprint() ==
          compileSderivModule("in x\nstate s = 1\nnext s = s + x\nout u = s + x\n").fingerprint());
    CHECK(stateNames(sum) == Names{"u.s"});
    CHECK(sum.state()[0].initial == 1.0);
    CHECK(inCalls(sum, {{2.0}, {3.0}, {4.0}}) == Calls{{3.0}, {6.0}, {10.0}});
    // its name is one of its next value alone, where it comes before one from outside
    CHECK(
        inCalls(compileSderivModule("in x\ndef s = 10 * x\nout u = (state s = 0 next s + x) + s\n"),
                {{1.0}, {2.0}}) == Calls{{11.0}, {23.0}});
    // read twice, a definition with a state is one; and the first value goes as far as `next`
    const auto twice = compileSderivModule(
        "in x\ndef p = state p = if 1 < 2 then 3 else 4 next max(p, x)\nout {u = p, v = -p}\n");
    CHECK(stateNames(twice) == Names{"p.p"});
    CHECK(inCalls(twice, {{2.0}, {5.0}, {1.0}}) == Calls{{3.0, -3.0}, {5.0, -5.0}, {5.0, -5.0}});

    // a number of the first value stands for every number of the next one, a record by its names
    const auto peaks = compileSderivModule(
        "in x, y\ndef r = state s = {n = 0, v = 0} next {v = max(s.v, [x, y]), n = s.n + 1}\n"
        "out {a = r.v[0], b = r.v[1], n = r.n}\n");
    CHECK(stateNames(peaks) == Names{"r.s.n", "r.s.v[0]", "r.s.v[1]"});
    CHECK(inCalls(peaks, {{1.0, 5.0}, {2.0, 3.0}}) == Calls{{1.0, 5.0, 1.0}, {2.0, 5.0, 2.0}});
    // also where a number of it is an array only once another one is
    CHECK(stateNames(compileSderivModule(
              "in x, y\ndef r = state s = {a = 0, b = 0} next {a = s.a + s.b, b = s.b + [x, y]}\n"
              "out {a = r.a[0], b = r.b[1]}\n")) == Names{"r.s.a[0]", "r.s.b[0]", "r.s.b[1]"});

    // the type of a state
    const auto typed = compileSderivModule("in x\nout u = real(state f64 s = 0 next s + f64(x))\n");
    REQUIRE(typed.state().size() == 1);
    CHECK(typed.state()[0].type == ValueType::F64);

    // the core format has them as any other
    const std::string text = printCore(peaks);
    CHECK(text.find("state `r.s.v[0]` = 0\n") != std::string::npos);
    CHECK(printCore(loadCore(text, "")) == text);
  }

  TEST_CASE("a state of an expression that nothing reads is no part of the program") {
    using Names = std::vector<std::string>;
    // the states of a definition nothing reads, and those only a state reads that nothing does
    CHECK(stateNames(compileSderivModule("in x\ndef p = state s = 0 next s + x\nout u = x\n"))
              .empty());
    CHECK(stateNames(compileSderivModule("in x\ndef p = state s = 0 next s + x\n"
                                         "def q = state t = 0 next t + p\n"
                                         "out u = def r = q in if 1 then x else r\n"))
              .empty());
    // a number of a state for itself: the value of the call before is a state, not two
    const auto last = compileSderivModule(
        "in x\nstate def last(x, c) =\n"
        "  (state s = {now = c, before = c} next {now = x, before = s.now}).before\n"
        "out u = last(x, 7)\n");
    CHECK(stateNames(last) == Names{"u.last.s.now"});
    CHECK(inCalls(last, {{1.0}, {2.0}, {3.0}}) ==
          std::vector<std::vector<double>>{{7.0}, {1.0}, {2.0}});
    // one that a check or a declared state reads stays, and so does a declared one that nothing
    // reads, as in the core format; the declared ones come first
    CHECK(stateNames(compileSderivModule(
              "in x\nout u = state a = 0 next a + x\nstate b = 0\n"
              "next b = state c = 0 next c + x\ncheck (state d = 0 next d + x) < 9, \"d\"\n")) ==
          Names{"b", "u.a", "b.next.c", "check.d"});
  }

  TEST_CASE("a function that keeps a state says so, and every call has one of its own") {
    using Names = std::vector<std::string>;
    using Calls = std::vector<std::vector<double>>;
    const std::string peak = "in x, y\nstate def peak(x) = state p = 0 next max(p, abs(x))\n";
    const auto two = compileSderivModule(peak + "out {u = peak(x), v = peak(y)}\n");
    CHECK(stateNames(two) == Names{"u.peak.p", "v.peak.p"});
    CHECK(inCalls(two, {{-3.0, 1.0}, {2.0, 4.0}}) == Calls{{3.0, 1.0}, {3.0, 4.0}});
    // two calls of the same argument, too
    CHECK(stateNames(compileSderivModule(peak + "out u = peak(x) - peak(x)\n")) ==
          Names{"u.peak.p", "u.peak~2.p"});
    // an array has a state per element, and so has every call of a comprehension and of a loop
    CHECK(stateNames(compileSderivModule(peak + "out u = sum(peak([x, y]))\n")) ==
          Names{"u.peak.p[0]", "u.peak.p[1]"});
    CHECK(stateNames(compileSderivModule(peak + "out u = sum([peak(v) for v in [x, y]])\n")) ==
          Names{"u[0].peak.p", "u[1].peak.p"});
    const auto loop =
        compileSderivModule("in x\nstate def smooth(x, n : fixed) =\n"
                            "  fold s = x for k in range(n) next state m = 0 next (m + s) / 2\n"
                            "out u = smooth(x, 3)\n");
    CHECK(stateNames(loop) == Names{"u.smooth[0].m", "u.smooth[1].m", "u.smooth[2].m"});
    CHECK(inCalls(loop, {{8.0}, {0.0}}) == Calls{{1.0}, {1.5}});

    // calls nest, and a function may be one of a block
    const auto nested = compileSderivModule(peak + "state def both(a, b) =\n"
                                                   "  state def sum(v) = state s = 0 next s + v\n"
                                                   "  def larger = peak(a) + 1\n"
                                                   "  in sum(larger) + peak(b)\n"
                                                   "def r = both(x, y)\nout u = r\n");
    CHECK(stateNames(nested) == Names{"r.both.larger.peak.p", "r.both.sum.s", "r.both.peak.p"});
    CHECK(inCalls(nested, {{1.0, 1.0}, {-3.0, 0.0}}) == Calls{{3.0}, {7.0}});

    // a window of the last values: a state per value but the last, which nothing reads
    const auto window = compileSderivModule(
        "in x\ndef shift(w, x) = [if k == 0 then x else w[k - 1] for k in range(len(w))]\n"
        "state def window(x, c, n : fixed) = state w = [c for k in range(n)] next shift(w, x)\n"
        "out u = fold s = 0 for v in window(x, 9, n = 3) next 10 * s + v\n");
    CHECK(stateNames(window) == Names{"u.window.w[0]", "u.window.w[1]"});
    CHECK(inCalls(window, {{1.0}, {2.0}, {3.0}, {4.0}}) ==
          Calls{{199.0}, {219.0}, {321.0}, {432.0}});

    // the mark is checked in every definition, and a definition without parameters is one value
    mustReject(
        peak + "def f(x) = 2 * peak(x)\nout u = x\n",
        "the call of `peak` makes `f` a function that keeps a state per call, which it says: "
        "`state def f(x) = ...`");
    mustReject("in x\ndef f(x, c) = def p = state p = c next max(p, x) in 2 * p\nout u = f(x, 0)\n",
               "the state `p` makes `f` a function that keeps a state per call, which it says: "
               "`state def f(x, ...) = ...`");
    mustReject(peak + "out u = def f(x) = peak(x) in f(x)\n", "the call of `peak` makes `f`");
    mustReject("in x\nstate def f(x) = def g(x) = 2 * x in g(x)\nout u = f(x)\n",
               "`f` keeps no state, and is no `state def`");
    // a function of a block that nothing calls keeps no state of the one around it
    mustReject("in x\nstate def f(x) = state def g(x) = state s = 0 next x in x\nout u = f(x)\n",
               "`f` keeps no state");
    mustReject("in x\nstate def p = state p = 0 next max(p, x)\nout u = p\n",
               "the definition `p` has no parameters, so it is one value");
    mustReject("in x\nout state def p = state p = 0 next max(p, x)\n",
               "the definition `p` has no parameters");
  }

  TEST_CASE("the names of states come from what is on the way to them, not from positions") {
    using Names = std::vector<std::string>;
    const std::string peak = "in x, y\nstate def peak(x) = state p = 0 next max(p, abs(x))\n";
    // what holds no state does not count, nor does an output before; one of the same name does
    const auto names = [&](const std::string& rest) {
      CAPTURE(rest);
      return stateNames(compileSderivModule(peak + rest));
    };
    CHECK(names("out u = def w = x in w\nout v = (def w = x in w) + (def w = peak(x) in w)\n") ==
          Names{"v.w.peak.p"});
    CHECK(names("out v = (def w = peak(y) in w) + (def w = peak(x) in w)\n") ==
          Names{"v.w.peak.p", "v.w~2.peak.p"});
    CHECK(names("out {a = 1, b = {c = [x, peak(x)]}.c[1]}\n") == Names{"b.c.peak.p"});
    CHECK(names("out u = state s = 0 next s + (state s = 0 next s + x)\n") ==
          Names{"u.s", "u.s~2"});
    // a name that the module has already, through an escaped name or an output of the name of a
    // state
    CHECK(names("state u = {s = 0}\nnext u = {s = x}\nout u = u.s + (state s = 0 next s + x)\n") ==
          Names{"u.s", "u.s~2"});
    CHECK(names("in `v.p`\nout v = (state p = 0 next p + `v.p`)\n") == Names{"v.p~2"});
    CHECK(names("check peak(x) < 1, \"x\"\ncheck peak(y) < 1, \"y\"\nout u = 1\n") ==
          Names{"check.peak.p", "check.peak.p~2"});
    // a form found by a second evaluation leaves no trace in the names
    CHECK(names("out u = (state s = 0 next s + peak([x, y]))[1]\n") ==
          Names{"u.s[1]", "u.peak.p[1]"});
  }

  TEST_CASE("a check in a block counts where the value of the block is used") {
    const auto same = [](const std::string& module, const std::string& written) {
      CAPTURE(module);
      const auto compiled = compileSderivModule(module);
      const auto expected = compileSderivModule(written);
      CHECK(compiled.fingerprint() == expected.fingerprint());
      REQUIRE(compiled.checks().size() == expected.checks().size());
      for (std::size_t i = 0; i < expected.checks().size(); ++i) {
        CHECK(compiled.checks()[i].message == expected.checks()[i].message);
      }
    };
    const std::string in = "in x, y\n";
    const std::string root = in + "def root(v) = check v >= 0, \"no root\" in sqrt(v)\n";
    const std::string checkX = "check x >= 0, \"no root\"\n";
    const std::string checkBranch = "check select(y > 0, x >= 0, 1), \"no root\"\n";
    // at every point: once for each argument, however often it is used
    same(root + "out u = root(x)\n", in + checkX + "out u = sqrt(x)\n");
    same(root + "out u = root(x) + 1\nout v = root(y) * root(x)\n",
         in + checkX + "check y >= 0, \"no root\"\nout u = sqrt(x) + 1\n" +
             "out v = sqrt(y) * sqrt(x)\n");
    // in a branch, at the points that take it; and where nothing reads it, not at all
    same(root + "out u = if y > 0 then root(x) else 0\n",
         in + checkBranch + "out u = if y > 0 then sqrt(x) else 0\n");
    same(root + "out u = y > 0 and root(x) > 1\n",
         in + checkBranch + "out u = y > 0 and sqrt(x) > 1\n");
    same(root + "def r = root(x)\ndef s = root(y)\nout u = r + (if y > 0 then r else 0)\n",
         in + checkX + "def r = sqrt(x)\nout u = r + (if y > 0 then r else 0)\n");
    same(root + "out u = [root(x), root(y)][0]\n", in + checkX + "out u = sqrt(x)\n");
    // every number of the value has it, and each is used for itself
    const std::string pair = in + "def p = check x >= 0, \"no root\" in {a = sqrt(x), b = y}\n";
    same(pair + "out u = p.b\n", in + checkX + "out u = y\n");
    same(pair + "out {u = p.b, v = if y > 0 then p.a else 1}\n",
         in + checkBranch + checkX + "out u = y\nout v = if y > 0 then sqrt(x) else 1\n");

    // several, among definitions in any order, whose names they read; the module's come first
    same(in + "def f(v) =\n  check w > 0, \"w\"\n  def u = 2 * w\n  check u < 9, \"u\"\n"
              "  def w = v + 1\n  in sqrt(u)\nout u = f(x)\ncheck y < 1, \"y\"\n",
         in + "def w = x + 1\ndef v = 2 * w\ncheck y < 1, \"y\"\ncheck w > 0, \"w\"\n"
              "check v < 9, \"u\"\nout u = sqrt(v)\n");
    // one of a condition of another, and of one of the module
    same(root + "out u = if y > 0 then (check root(x) < 2, \"small\" in x) else y\n",
         in + checkBranch +
             "check select(y > 0, sqrt(x) < 2, 1), \"small\"\n"
             "out u = if y > 0 then x else y\n");
    same(root + "check root(x) < 2, \"small\"\nout u = y\n",
         in + "check sqrt(x) < 2, \"small\"\n" + checkX + "out u = y\n");
    // a truth value stays one, and an element of a comprehension and a loop have their own
    same(in + "def f(v) = check v > 0, \"v\" in v > 1\nout u = f(x) and f(y)\n",
         in + "check x > 0, \"v\"\ncheck select(x > 1, y > 0, 1), \"v\"\n"
              "out u = x > 1 and y > 1\n");
    same(in + "out u = fold s = 0 for v in [x, y] next check v > 0, \"v\" in s + v\n",
         in + "check x > 0, \"v\"\ncheck y > 0, \"v\"\nout u = 0 + x + y\n");
    same(in + "out check x > 0, \"x\" in {a = x, b = [y, x][0]}\n",
         in + "check x > 0, \"x\"\nout a = x\nout b = y\n");

    // the value and the condition may have other types
    const std::string y64 = "def y64 = f64(y)\n";
    same(in + y64 +
             "def f(v) = check v > 0, \"v\" in f64(v)\n"
             "out u = real(if y64 > 0 then f(x) else y64)\n",
         in + y64 +
             "check select(real(y64 > 0), real(x > 0), 1), \"v\"\n"
             "out u = real(if y64 > 0 then f64(x) else y64)\n");
    same(in + "def f(v) = check f64(v) > 0, \"v\" in v\nout u = f(x)\n"
              "out v = if y > 0 then f(x + 1) else y\n",
         in + "check f64(x) > 0, \"v\"\n"
              "check select(real(y > 0), real(f64(x + 1) > 0), 1), \"v\"\n"
              "out u = x\nout v = if y > 0 then x + 1 else y\n");

    // a state of a condition, and a condition and a value that read one
    const auto states = compileSderivModule(
        in + "state def f(v) = check (state n = 0 next n + v) < 9, \"n\" in v\n"
             "state def g(v) = def s = state m = 0 next max(m, v) check s < 9, \"m\" in 2 * s\n"
             "state def h(v) = check (state k = 0 next k + v) < 9, \"k\" in v\n"
             "out u = f(x) + g(y)\nout v = [x, h(x)][0]\n");
    CHECK(stateNames(states) == std::vector<std::string>{"u.f.check.n", "u.g.s.m"});
    CHECK(states.checks().size() == 2);

    // where it is, and the call that leads there, which the message of a failure names
    const auto program = compileSderivModule(root + "out u = if y > 0 then root(x) else 0\n");
    const auto positions = program.sourcesOfNode(program.checks()[0].root);
    REQUIRE(positions.size() == 2);
    CHECK(positions[0].line == 2);
    CHECK(positions[0].column == 23);
    CHECK(firstCheckText(program) == "\"no root\" (from 2:23, 3:23)");
    const std::string text = printCore(program);
    CHECK(printCore(loadCore(text, "")) == text);
    CHECK(firstCheckText(loadCore(text, "")) == firstCheckText(program));
    // of a check in no function its own place alone, and of one behind two calls both, the
    // innermost first, as every use of the function has its own
    CHECK(firstCheckText(compileSderivModule(in + "out u = check x > 0, \"x\" in x\n")) ==
          "\"x\" (from 2:17)");
    const auto nested =
        compileSderivModule(root + "def half(v) = root(v) / 2\nout u = half(x)\nout v = half(y)\n");
    REQUIRE(nested.checks().size() == 2);
    CHECK(fromText(nested.sourcesOfNode(nested.checks()[0].root)) == " (from 2:23, 3:15, 4:9)");
    CHECK(fromText(nested.sourcesOfNode(nested.checks()[1].root)) == " (from 2:23, 3:15, 5:9)");
  }

  TEST_CASE("a check in a block whose condition is fixed is decided when the module is loaded") {
    const auto same = [](const std::string& module, const std::string& written) {
      CAPTURE(module);
      const auto compiled = compileSderivModule(module);
      CHECK(compiled.checks().empty());
      CHECK(compiled.fingerprint() == compileSderivModule(written).fingerprint());
    };
    const std::string in = "in x\n";
    const std::string mean =
        in + "def mean(w : number[n]) = check n > 1, \"two values at least\" in sum(w) / n\n";
    same(mean + "out u = mean([x, 1])\n", in + "out u = (x + 1) / 2\n");
    // at the call whose arguments do not meet it, and the one of the module that leads there
    const std::string fails = " does not meet its check: two values at least";
    mustReject(mean + "out u = 1 + mean([x])\n", "3:13: resolve: the call of `mean`" + fails);
    mustReject(mean + "def f(v) = 2 * mean([v])\nout u = 1 + f(x)\n",
               "3:16: resolve: the call of `mean`" + fails + " (in the call of `f` at 4:13)");
    mustReject(mean + "def f(g : (number[1]) -> number, v) = g([v])\nout u = f(mean, x)\n",
               "3:39: resolve: the call of `mean`" + fails + " (in the call of `f` at 4:9)");
    mustReject(in + "out u = check 1 > 2, \"never\" in x\n",
               "2:17: resolve: the check fails: never");
    mustReject(in + "def a = check 1 > 2, \"never\" in x\ndef f(v) = v + a\nout u = f(x)\n",
               "2:17: resolve: the check fails: never");
    // before what it guards, as the value is evaluated after it
    mustReject(in + "def last(w : number[n]) =\n  def l = w[3]\n  check n > 3, \"four\"\n  in l\n"
                    "out u = last([x])\n",
               "the call of `last` does not meet its check: four");
    // not where the program does not go, or nothing reads the value; the names are checked
    same(mean + "out u = if 1 > 2 then mean([x]) else x\ndef v = mean([x])\n", in + "out u = x\n");
    mustReject(in + "def f(v) = check z > 0, \"z\" in v\nout u = x\n", "`z` is not declared");

    // under a check of the point no number is fixed; exp is none of the fixed operations
    const std::string positive = in + "def f(v) = check exp(v) > 0, \"v\" in v\n";
    CHECK(compileSderivModule(positive + "out u = f(1)\n").checks().size() == 1);
    mustReject(positive + "out u = [x, 1][f(1)]\n",
               "the index is a whole number the program fixes, not one that a check of the point "
               "guards");
    mustReject(positive + "out u = state s = f(1) next s + x\n",
               "that a check of the point guards");

    mustReject(in + "out u = check [x], \"x\" in x\n",
               "the condition of a check is a number, not an array of 1");
    mustReject(in + "out u = check x > 0 in x\n", "expected ',', got 'in'");
    mustReject(in + "out u = check x > 0, \"x\"\n",
               "after the checks of an expression, `in` and its value are expected, not the end");
    // after an operator, what goes as far as an expression does stands in parentheses
    mustReject(in + "out u = 1 + check x > 0, \"x\" in x\n",
               "2:13: parse: an expression of `check` stands in parentheses here, `(check ...)`");
    mustReject(in + "out u = 1 + if x > 0 then 1 else 2\n", "`(if ...)`");
  }

  TEST_CASE("a state in a branch the point chooses, and one that has no form, are errors") {
    const std::string peak = "in x\nstate def peak(x) = state p = 0 next max(p, abs(x))\n";
    const std::string branch = " is in a branch that depends on the point";
    mustReject(peak + "out u = if x > 0 then peak(x) else 0\n", "the call of `peak`" + branch);
    mustReject(peak + "out u = if x > 0 then 0 else state s = 0 next s + x\n",
               "the state `s`" + branch);
    mustReject(peak + "out u = x > 0 and peak(x) > 1\n", "the call of `peak`" + branch);
    mustReject(peak + "out u = if x > 0 then def p = peak(x) in p else 0\n",
               "the call of `peak`" + branch);
    // its value may stand there, and so may one in a branch the program takes, or not
    CHECK(stateNames(
              compileSderivModule(peak + "out u = def p = peak(x) in if x > 0 then p else 0\n"))
              .size() == 1);
    CHECK(stateNames(compileSderivModule(peak + "out u = if 1 > 0 then peak(x) else x\n")).size() ==
          1);
    CHECK(stateNames(compileSderivModule(peak + "out u = if 1 < 0 then peak(x) else x\n")).empty());
    CHECK(stateNames(compileSderivModule(peak + "out u = select(x > 0, peak(x), 0)\n")).size() ==
          1);

    mustReject(
        "in x\nout u = state s = x next s + 1\n",
        "the first value of the state `s` is a number the program fixes, not one of the point");
    mustReject("in x\nstate s = state t = 0 next t + 1\nnext s = x\nout u = s\n",
               "the initial value of the state `s` is a number the program fixes");
    mustReject(
        "in x\nout u = (state s = [0, 0] next [x])[0]\n",
        "the next value of the state `s` has the shape of its first value, and an array of 1");
    mustReject("in x\nout u = (state s = [0, 0] next x)[0]\n",
               "the next value of the state `s` has the shape of its first value, and a number");
    mustReject("in x\nout u = state s = 0 next [s, x]\n",
               "the next value of `s` holds `s` itself as a part");
    mustReject("in x\nout u = state s = s next x\n", "`s` is not declared");
    // the other form, and that of the declarations, are pointed to
    mustReject("in x\nout u = state s = 0 next s = s + x\n", "`state s = c next e`");
    mustReject("in x\nstate s = 0 next s + x\nout u = s\n",
               "the next value of a state that the module declares names it, `next s = e`");
    mustReject("in x\nout u = def a = 1 state s = 0 next s + a in s\n",
               "a state is an expression, as in `def v = state s = c next e`");
    mustReject("in x\nout u = state f16 s = 0 next s\n", "`f16` is no type of a state");
  }

  TEST_CASE("a module imports modules of the library and files, by qualified names") {
    registerRecordType("elastic", {"rho", "mu", "lambda"});
    const auto directory = std::filesystem::temp_directory_path() /
                           ("seissol-test-import-" + std::to_string(::getpid()));
    std::filesystem::create_directories(directory / "sub");
    const auto write = [&](const std::string& name, const std::string& text) {
      std::ofstream(directory / name) << text;
    };
    // a file, which imports another, relative to itself; its own names unqualified
    write("lib.sderiv",
          "import \"sub/base.sderiv\" as base\n"
          "type pair = {a, b}\n"
          "def half = 0.5\n"
          "def mean(p : pair) = (p.a + p.b) * half\n"
          "def scaled(p : pair) : pair = {a = base.twice(p.a), b = p.b}\n");
    write("sub/base.sderiv", "def twice(v) = 2 * v\n");
    SderivOptions options;
    options.file = (directory / "model.sderiv").string();
    const auto program =
        compileSderivModule("in x\nimport \"lib.sderiv\" as lib\n"
                            "import motion\n"
                            "def p : lib.pair = {a = x, b = 3, c = 4}\n"
                            "out def m = lib.mean(lib.scaled(p))\n"
                            "out def h = lib.half\n"
                            "out def r = max(motion.rotated(x, 0, motion.angles(4)))\n",
                            options);
    reader::datafield::GridStore store;
    // mean of 2 x and 3, at x = 2.5; and |2.5 cos t| at 0, 45, 90 and 135 degrees
    CHECK(interpretValues(program, store, {2.5}, 1) == std::vector<double>{4.0, 0.5, 2.5});

    // two modules that import two files by one name read each its own
    write("x.sderiv", "def g(v) = 2 * v\n");
    write("y.sderiv", "def g(v) = 3 * v\n");
    write("one.sderiv", "import \"x.sderiv\" as b\ndef f(v) = b.g(v)\n");
    write("two.sderiv", "import \"y.sderiv\" as b\ndef f(v) = b.g(v)\n");
    const auto twice = compileSderivModule("in x\n"
                                           "import \"one.sderiv\" as one\n"
                                           "import \"two.sderiv\" as two\n"
                                           "out u = one.f(x)\n"
                                           "out v = two.f(x)\n",
                                           options);
    CHECK(interpretValues(twice, store, {1.0}, 1) == std::vector<double>{2.0, 3.0});

    const auto reject =
        [&](const std::string& library, const std::string& source, const std::string& fragment) {
          write("bad.sderiv", library);
          bool thrown = false;
          try {
            static_cast<void>(compileSderivModule(source, options));
          } catch (const SderivError& error) {
            thrown = true;
            const std::string message = error.what();
            CAPTURE(message);
            CAPTURE(fragment);
            CHECK(message.find(fragment) != std::string::npos);
          }
          CAPTURE(source);
          CHECK(thrown);
        };
    const std::string uses = "import \"bad.sderiv\" as bad\nout def r = bad.f(1)\n";
    const std::string no =
        "a module that is imported declares definitions, types, datasets and imports, and no `";
    reject("in v\ndef f(v) = v\n",
           uses,
           "bad.sderiv:1:1: parse: " + no + "in`; its inputs are the parameters of its functions");
    reject("def f(v) = v\nout g = 1\n", uses, no + "out` of an expression; an `out def` is a");
    reject("def f(v) = v\nout {g = 1}\n", uses, no + "out` of an expression");
    reject("def f(v) = v\nstate s = 0\nnext s = 1\n",
           uses,
           no + "state`; a definition of it may keep one, `state def f(x) = state s = c next e`");
    reject("def f(v) = v\nnext s = 1\n", uses, no + "next`");
    reject("def f(v) = v\ncheck 1 < 2, \"c\"\n", uses, no + "check`");
    // one whose outputs are functions is one of definitions, whatever `out` is there, and with one
    // the function keeps a state of the program that calls it
    write("model.sderiv",
          "out def half(v) = v / 2\nout def third = 1 / 3\n"
          "out state def sum(v) = state s = 0 next s + v\n");
    const auto model = compileSderivModule("import \"model.sderiv\" as m\n"
                                           "out state def u(x) = m.half(x) + m.third * m.sum(x)\n",
                                           options);
    CHECK(model.outputs().size() == 1);
    CHECK(stateNames(model) == std::vector<std::string>{"u.sum.s"});
    // an error in a module names its file and its line
    reject("def f(v) = v + z\n",
           uses,
           "bad.sderiv:1:16: resolve: a definition of a library reads its parameters, the "
           "definitions of its module and constants, and `z` is none of them");
    // and one in the evaluation of a function the call that leads there
    const std::string call =
        " (in the call of `bad.f` at " + (directory / "model.sderiv").string() + ":2:13)";
    reject("def f(v) = [v][v]\n",
           uses,
           "bad.sderiv:1:15: resolve: the index is a whole number from 0 to 0, not 1" + call);
    reject("def g(n) = check n > 1, \"n is at least 2\" in n\ndef f(n) = g(n) + 1\n",
           uses,
           "bad.sderiv:2:12: resolve: the call of `g` does not meet its check: n is at least 2" +
               call);
    // no definition or type of the module that imports it, and no module that one imports
    reject("def f(v) = v + half\n",
           "import \"bad.sderiv\" as bad\ndef half = 0.5\nout def r = bad.f(1)\n",
           "bad.sderiv:1:16: resolve: a definition of a library reads its parameters");
    reject("def f(v : pair) = v.a\n",
           "import \"bad.sderiv\" as bad\ntype pair = {a, b}\nout def r = bad.f({a = 1, b = 2})\n",
           "bad.sderiv:1:11: resolve: unknown type `pair`");
    reject("def f(v) = motion.angles(v)[0]\n",
           "import \"bad.sderiv\" as bad\nimport motion\nout def r = bad.f(1)\n",
           "bad.sderiv:1:12: resolve: `motion` is no dataset");
    // what nothing reads is checked as well
    reject("def f(v) = v\ndef unread(v) = v + z\n", uses, "bad.sderiv:2:21: resolve:");
    // and a name of its own comes before that of the language
    write("bad.sderiv", "def pi = 3\ndef f(v) = v * pi\n");
    CHECK(interpretValues(compileSderivModule(uses, options), store, {}, 1) ==
          std::vector<double>{3.0});
    reject("import \"bad.sderiv\" as again\ndef f(v) = v\n", uses, "imports itself");
    reject(
        "def f(v) = v\n", "import tensors\nout def r = 1\n", "the library has no module `tensors`");
    reject("def f(v) = v\n",
           "import \"bad.sderiv\" as bad\nimport motion as bad\nout def r = bad.f(1)\n",
           "the module is imported as `bad` twice");
    reject("def f(v) = v\n",
           "import \"bad.sderiv\" as bad\nimport motion\ndef motion = 1\nout def r = bad.f(1)\n",
           "the module is imported as `motion`, the name of an input, a definition");
    reject("def f(v) = v\n",
           "import \"bad.sderiv\" as bad\nout def r = bad.g(1)\n",
           "the module `bad` has no definition `g`");
    reject(
        "def f(v) = v\n", "import \"bad.sderiv\" as bad\nout def r = bad\n", "`bad` is a module");
    std::filesystem::remove_all(directory);
  }

  TEST_CASE("a module that is imported may have datasets, which the program has if it reads them") {
    const auto directory = std::filesystem::temp_directory_path() /
                           ("seissol-test-datasets-" + std::to_string(::getpid()));
    std::filesystem::create_directories(directory / "cvm" / "base");
    const auto write = [&](const std::string& name, const std::string& text) {
      std::ofstream(directory / name) << text;
    };
    const std::string linear = ", interpolation = \"linear\")\n";
    write("cvm/model.sderiv",
          "import \"base/top.sderiv\" as base\n"
          "dataset m (kind = \"asagi\", path = \"cvm.nc\", components = (\"rho\", \"vs\")" +
              linear + R"(dataset other (kind = "asagi", path = "other.nc", components = ("rho"))" +
              linear +
              "dataset zones (kind = \"cells\", path = \"zones.h5\", variable = \"zone\", "
              "components = (\"id\"))\n"
              "def mu(x, y, z) = def v = m(x, y, z) in v.rho * v.vs ** 2\n"
              "def mean(f : (number) -> number, a, b) = (f(a) + f(b)) / 2\n"
              "def tops(x, y) = mean(base.top.z, x, y)\n"
              "def zone = zones.id\n");
    write("cvm/base/top.sderiv",
          "dataset top (kind = \"table\", path = \"top.csv\", coordinates = (\"x\"), "
          "components = (\"z\")" +
              linear);
    SderivOptions options;
    options.file = (directory / "run.sderiv").string();
    const std::string head = "in x, y, z\nimport \"cvm/model.sderiv\" as cvm\n";
    const auto compiled = [&](const std::string& rest) {
      CAPTURE(rest);
      return compileSderivModule(head + rest, options);
    };
    // the grids of a program: their names, and their files relative to the directory
    const auto grids = [&](const Program& program) {
      std::vector<std::string> list;
      list.reserve(program.grids().size());
      for (std::size_t g = 0; g < program.grids().size(); ++g) {
        list.push_back(
            program.gridNames()[g].name + ": " +
            std::filesystem::path(program.grids()[g].path).lexically_relative(directory).string());
      }
      return list;
    };
    using Names = std::vector<std::string>;

    // a component, all of them, and what the module computes of them: the one that is sampled
    const auto mu = compiled("out a = cvm.mu(x, y, z)\nout b = cvm.m.rho(x, y, z)\n"
                             "out c = cvm.m(x, y, z).vs\n");
    CHECK(grids(mu) == Names{"cvm.m: cvm/cvm.nc"});
    const std::string own = "in x, y, z\ndataset m (kind = \"asagi\", path = \"cvm/cvm.nc\", "
                            "components = (\"rho\", \"vs\")" +
                            linear;
    CHECK(mu.fingerprint() ==
          compileSderivModule(own + "out a = m.rho(x, y, z) * m.vs(x, y, z) ** 2\n"
                                    "out b = m.rho(x, y, z)\nout c = m.vs(x, y, z)\n",
                              options)
              .fingerprint());
    // the core format has it as any other
    const std::string text = printCore(mu);
    CHECK(text.find("`cvm.m`.rho(x, y, z)") != std::string::npos);
    CHECK(printCore(loadCore(text, "")) == text);
    // as an argument, as a grid or a formula, and of a module that the module imports
    const std::string at = "def at(f : (number, number, number) -> number) = f(y, x, 0)\n";
    CHECK(compiled(at + "out a = at(cvm.m.rho) - at(cvm.mu)\n").fingerprint() ==
          compiled("out a = cvm.m.rho(y, x, 0) - cvm.mu(y, x, 0)\n").fingerprint());
    CHECK(grids(compiled("out a = cvm.tops(x, y)\n")) == Names{"base.top: cvm/base/top.csv"});
    // data on the mesh, whose components are inputs
    const auto cells = compiled("out a = cvm.zone + cvm.zones.id\n");
    CHECK(grids(cells) == Names{"cvm.zones: cvm/zones.h5"});
    CHECK(cells.inputs().back().name == "cvm.zones.id");

    // the datasets of the module compiled come first, and one that both have is its own
    const std::string rest = "dataset m (kind = \"asagi\", path = \"cvm/cvm.nc\", components = "
                             "(\"rho\", \"vs\")" +
                             linear;
    CHECK(grids(compiled(rest + "out a = cvm.mu(x, y, z)\n")) == Names{"m: cvm/cvm.nc"});
    CHECK(grids(compiled("dataset m (kind = \"asagi\", path = \"m.nc\", components = (\"rho\")" +
                         linear + "out a = cvm.mu(x, y, z)\n")) ==
          Names{"m: m.nc", "cvm.m: cvm/cvm.nc"});
    // its name in the program is none that something else has
    CHECK(grids(compiled("state `cvm.m` = 0\nnext `cvm.m` = x\nout a = cvm.mu(x, y, z)\n")) ==
          Names{"cvm.m~2: cvm/cvm.nc"});
    CHECK(stateNames(compiled("out cvm = state m = 0 next m + cvm.mu(x, y, z)\n")) ==
          Names{"cvm.m~2"});

    const auto reject = [&](const std::string& rest, const std::string& fragment) {
      CAPTURE(rest);
      try {
        static_cast<void>(compileSderivModule(head + rest, options));
        FAIL_CHECK("compiled");
      } catch (const SderivError& error) {
        const std::string message = error.what();
        CAPTURE(message);
        CHECK(message.find(fragment) != std::string::npos);
      }
    };
    reject("out a = cvm.m\n", "a component of it is sampled as cvm.m.c(x, y, z)");
    reject("out a = cvm.m.rho\n", "`cvm.m.rho` is a component of a dataset, sampled with");
    reject("out a = cvm.m.vp(x, y, z)\n", "the dataset `cvm.m` has no component `vp`; it has rho");
    reject("out a = cvm.n.vp(x, y, z)\n", "`cvm.n` is no dataset, so `cvm.n.vp` samples nothing");
    reject("out a = m.rho(x, y, z)\n", "`m` is no dataset");
    reject("out a = cvm.base.top.z(x)\n", "`cvm.base.top` is no dataset");
    reject("out a = cvm.zones.id(x)\n", "holds a value per cell of the mesh, read without");
    reject("out a = cvm.zones\n", "a component of it is read as cvm.zones.c");
    // one name for one thing, in the module, too
    const auto rejectModule = [&](const std::string& module, const std::string& fragment) {
      write("bad.sderiv", module);
      reject("import \"bad.sderiv\" as bad\nout a = x\n", fragment);
    };
    const std::string m =
        R"(dataset m (kind = "asagi", path = "m.nc", components = ("rho"))" + linear;
    rejectModule(m + m, "bad.sderiv:2:1: dataset: duplicate dataset `m`");
    rejectModule(m + "def m(x) = x\n", "bad.sderiv:1:1: dataset: dataset `m` has the name of a");
    rejectModule(m + "import motion as m\n",
                 "bad.sderiv:2:1: import: the module is imported as `m`");
    rejectModule(R"(dataset m (kind = "grid", path = "m.nc", components = ("rho"))" + linear,
                 "bad.sderiv:1:");
    std::filesystem::remove_all(directory);
  }

  TEST_CASE("a program that is unusually large is reported, with what most of it is of") {
    std::string warned;
    SderivOptions options;
    options.warn = [&](const std::string& warning) { warned += warning; };
    const auto sizeOf = [&](const std::string& module) {
      warned.clear();
      return operationsOf(compileSderivModule(module, options));
    };
    const std::string series =
        "in x, y\ndef series(x, n : fixed) =\n  fold s = x for k in range(n) next sin(s) + k * x\n";
    // each value once, but for the inputs, the states and the constants
    CHECK(sizeOf("in x\nstate s = 0\nnext s = s + x\nout u = (s + x) * 2\ncheck s < 3, \"s\"\n"
                 "out v = x\ndef unread = sin(x)\n") == 3);
    CHECK(sizeOf(series + "out u = series(x, 3000)\n") == 9000);
    CHECK(warned.empty());
    // the innermost of those that have half of them, and the call of the module that it is in
    CHECK(sizeOf(series + "out u = series(x, 4000)\n") == 12000);
    CHECK(warned == sizeWarning(12000) + "; all of them are of the loop at 3:3 (in the call of "
                                         "`series` at 4:9)");
    CHECK(sizeOf(series + "out u = series(x, 1500) + series(y, 2500)\n") == 12001);
    CHECK(warned == sizeWarning(12001) + "; 7500 of them are of the loop at 3:3 (in the call of "
                                         "`series` at 4:27)");
    CHECK(
        sizeOf(series + "def two(x, y) = series(x, 2000) + series(y, 2000)\nout u = two(x, y)\n") ==
        12001);
    CHECK(warned == sizeWarning(12001) + "; all of them are of the call of `two` at 5:9");
    // where none has half of them, the largest
    CHECK(sizeOf(series + "out u = series(x, 2000) + series(y, 2500) + series(x + y, 2000)\n") ==
          19503);
    CHECK(warned.find("; 7500 of them are of the loop at 3:3") != std::string::npos);
    // what is not read does not count: of the first product, the diagonal
    const std::string matrix =
        "in x\ndef m = [[x * i + j for i in range(20)] for j in range(20)]\ndef p = m @ m\n";
    static_cast<void>(sizeOf(matrix + "out u = trace(p)\n"));
    CHECK(warned.empty());
    static_cast<void>(sizeOf(matrix + "out u = sum([sum(p[i]) for i in range(20)])\n"));
    CHECK(warned.find("; 15600 of them are of the product at 3:11") != std::string::npos);
    // what only checks read counts too, and those of blocks among them
    CHECK(sizeOf(series + "out u = check series(x, 4000) > 0, \"x\" in x\n") == 12001);
    CHECK(warned.find("; 12000 of them are of the loop at 3:3") != std::string::npos);
    // a core file has no calls
    warned.clear();
    const auto core = printCore(compileSderivModule(series + "out u = series(x, 4000)\n"));
    CHECK(warned.empty());
    CHECK(sizeOf(core) == 12000);
    CHECK(warned == sizeWarning(12000));
  }

  TEST_CASE("the library: rocks, rotations, and the motion along every angle") {
    registerRecordType("elastic", {"rho", "mu", "lambda"});
    // Gassmann: lambda + alpha^2 M, the density of solid and fluid
    const auto rock = compileSderivModule(
        "in phi\n"
        "import rock\n"
        "out rock.gassmann({bulk_solid = 3.6e10, bulk_fluid = 2.2e9, porosity = phi, rho = 2650,\n"
        "                   rho_fluid = 1000, mu = 1e10, lambda = 5e9}) : elastic\n");
    reader::datafield::GridStore store;
    const double phi = 0.2;
    const double matrix = 5e9 + 2.0 / 3.0 * 1e10;
    const double alpha = (1.0 - matrix / 3.6e10) * (1.0 - matrix / 3.6e10);
    const double inverse = phi / 2.2e9 + (1.0 - phi) / 3.6e10 - matrix / (3.6e10 * 3.6e10);
    const auto rocks = interpretValues(rock, store, {phi}, 1);
    REQUIRE(rocks.size() == 3);
    CHECK(rocks[0] == doctest::Approx(phi * 1000 + (1 - phi) * 2650).epsilon(1e-15));
    CHECK(rocks[1] == 1e10);
    CHECK(rocks[2] == doctest::Approx(5e9 + alpha / inverse).epsilon(1e-15));
    // the rotation of a point source: by strike 90, dip 90 and rake 0 the axes are permuted, and
    // a rotated tensor keeps its trace
    const auto rotation = compileSderivModule(
        "in s\n"
        "import rotation\n"
        "def r = rotation.matrix(90, 90, 0)\n"
        "def m = rotation.rotate([[1, 0, 0], [0, 2, 0], [0, 0, 3]], rotation.matrix(s, 40, 10))\n"
        "out def r20 = r[2][0]\n"
        "out def tr = trace(m)\n");
    const auto rotated = interpretValues(rotation, store, {25.0}, 1);
    CHECK(rotated[0] == 1.0);
    CHECK(rotated[1] == doctest::Approx(6.0).epsilon(1e-14));
    // RotD100 over two calls, its state an array of a state per angle
    const auto motion = compileSderivModule("in v1, v2\n"
                                            "import motion as m\n"
                                            "def angles = m.angles(180)\n"
                                            "state peak = [0 for t in angles]\n"
                                            "def now = max(peak, m.rotated(v1, v2, angles))\n"
                                            "next peak = now\n"
                                            "out def rotd100 = max(now)\n");
    CHECK(motion.state().size() == 180);
    const std::vector<double> states(180, 0.0);
    const auto first = interpretValues(motion, store, {3.0, 4.0}, 1, nullptr, &states);
    // |3 cos t + 4 sin t| is largest, 5, at t = atan(4 / 3) = 53.13 degrees: the angle 53
    CHECK(first[0] == doctest::Approx(5.0).epsilon(1e-3));
    CHECK(first[0] <= 5.0);

    // RotD50 and GMRotD50 of the largest motions along the angles
    const auto medians = compileSderivModule("in v1, v2\n"
                                             "import motion as m\n"
                                             "def peaks = m.rotated(v1, v2, m.angles(180))\n"
                                             "out def rotd50 = m.rotd50(peaks)\n"
                                             "out def gmrotd50 = m.gmrotd50(peaks)\n");
    const auto values = interpretValues(medians, store, {3.0, 4.0}, 1);
    std::vector<double> peaks(180);
    for (std::size_t k = 0; k < 180; ++k) {
      const double t = static_cast<double>(k) * M_PI / 180.0;
      peaks[k] = std::abs(3.0 * std::cos(t) + 4.0 * std::sin(t));
    }
    std::vector<double> sorted = peaks;
    std::ranges::sort(sorted);
    CHECK(values[0] == doctest::Approx(0.5 * (sorted[89] + sorted[90])).epsilon(1e-12));
    std::vector<double> means(90);
    for (std::size_t k = 0; k < 90; ++k) {
      means[k] = std::sqrt(peaks[k] * peaks[k + 90]);
    }
    std::ranges::sort(means);
    CHECK(values[1] == doctest::Approx(0.5 * (means[44] + means[45])).epsilon(1e-12));
  }

  TEST_CASE("the library: what a value was in the calls before, and the filters of a signal") {
    const auto signal = [](const std::string& outputs) {
      return compileSderivModule("in u, h, on\nimport signal\nout {" + outputs + "}\n");
    };
    const auto memory = signal("last = signal.last(u, 7), peak = signal.peak(u), "
                               "third = signal.window(u, 5, 3)[2]");
    CHECK(stateNames(memory) ==
          std::vector<std::string>{
              "last.last.s.now", "peak.peak.p", "third.window.w[0]", "third.window.w[1]"});
    CHECK(inCalls(memory, {{1, 1, 1}, {-4, 1, 1}, {3, 1, 1}}) ==
          std::vector<std::vector<double>>{{7, 1, 5}, {1, 4, 5}, {-4, 4, 1}});

    // the filters against scipy.signal.butter(2, 0.1, ..., fs = 2)
    const auto filters =
        signal("low = signal.lowpass(u, 0.1, h), high = signal.highpass(u, 0.1, h)");
    const std::vector<double> low = {
        0.020083365564211232, 0.07151722779706988, 0.11884255349261573, 0.13964769013102304};
    const std::vector<double> high = {
        0.8005924034645702, -0.35144559377220475, -0.26148169039356095, -0.18277747308591863};
    const auto impulse = inCalls(filters, {{1, 0.5, 1}, {0, 0.5, 1}, {0, 0.5, 1}, {0, 0.5, 1}});
    for (std::size_t k = 0; k < impulse.size(); ++k) {
      CHECK(impulse[k][0] == doctest::Approx(low[k]).epsilon(1e-14));
      CHECK(impulse[k][1] == doctest::Approx(high[k]).epsilon(1e-14));
    }

    // the high-pass over steps of any length: the trapezoidal rule for the two integrals of the
    // signal, x0'' = u - sqrt(2) x0' - x0 in the unit of time 1 / (2 pi fc)
    const auto passed = [](const std::vector<double>& u, const std::vector<double>& h) {
      std::vector<double> values;
      double x0 = 0;
      double x1 = 0;
      double last = 0;
      for (std::size_t k = 0; k < u.size(); ++k) {
        const double a = std::tan(M_PI * 0.1 * h[k]);
        const double r0 = x0 + a * x1;
        const double r1 = x1 + a * (last - std::numbers::sqrt2 * x1 - x0 + u[k]);
        const double q = 1 + std::numbers::sqrt2 * a;
        x0 = (q * r0 + a * r1) / (q + a * a);
        x1 = (r1 - a * r0) / (q + a * a);
        last = u[k];
        values.push_back(last - std::numbers::sqrt2 * x1 - x0);
      }
      return values;
    };
    std::vector<double> u;
    std::vector<double> h;
    std::vector<std::vector<double>> calls;
    for (int k = 0; k < 70; ++k) {
      u.push_back(std::sin(0.7 * k) + std::cos(0.31 * k * k) + 0.2);
      h.push_back(0.5 + 0.1 * std::sin(1.3 * k));
      calls.push_back({u.back(), h.back(), k % 3 == 1 ? 0.0 : 1.0});
    }
    const auto forward = passed(u, h);
    const auto highs = inCalls(filters, calls);
    for (std::size_t k = 0; k < u.size(); ++k) {
      CHECK(highs[k][1] == doctest::Approx(forward[k]).epsilon(1e-12));
    }

    // without a shift of phase, in calls every 0.5 s: a window of 50 of them holds the whole
    // series at first, and then what the backward pass does not forget
    const auto twice = compileSderivModule(
        "in u, h, on\nimport signal\nevery 0.5\n"
        "def z = signal.zerophase([u, 2 * u], 0.1, 0.5, n = 50)\n"
        "out {newest = z[0][0], tenth = z[9][0], oldest = z[49][0], double = z[49][1],\n"
        "     peak = signal.zerophase_peak(u, 0.1, 0.5, n = 50)}\n");
    CHECK(twice.callInterval() == 0.5);
    // forward, and then backward from the last value
    const auto zerophase = [&](const std::vector<double>& u) {
      const std::vector<double> steps(u.size(), 0.5);
      auto values = passed(u, steps);
      std::ranges::reverse(values);
      values = passed(values, steps);
      std::ranges::reverse(values);
      return values;
    };
    const auto values = inCalls(twice, calls);
    const auto whole = zerophase(u);
    // the same of scipy.signal.sosfilt, there and back
    CHECK(whole[0] == doctest::Approx(0.7290000741661992).epsilon(1e-12));
    CHECK(whole[20] == doctest::Approx(0.6680425047583747).epsilon(1e-12));
    CHECK(whole[69] == doctest::Approx(-0.33504486510111753).epsilon(1e-12));
    CHECK(values[29][2] == 0);
    CHECK(values[29][1] == doctest::Approx(0.6708619393956028).epsilon(1e-11));
    CHECK(values[69][2] == doctest::Approx(0.6680425047583747).epsilon(1e-4));
    double peak = 0;
    for (std::size_t k = 0; k < u.size(); ++k) {
      const auto soFar = zerophase({u.begin(), u.begin() + static_cast<std::ptrdiff_t>(k + 1)});
      if (k < 50) {
        CHECK(values[k][0] == doctest::Approx(soFar[k]).epsilon(1e-11));
        CHECK(values[k][1] == doctest::Approx(k < 9 ? 0.0 : soFar[k - 9]).epsilon(1e-11));
        peak = 0;
        for (const double value : soFar) {
          peak = std::max(peak, std::abs(value));
        }
        CHECK(values[k][4] == doctest::Approx(peak).epsilon(1e-12));
      }
      const double oldest = k < 49 ? 0.0 : whole[k - 49];
      CHECK(std::abs(values[k][2] - oldest) < 1e-4);
      CHECK(values[k][3] == 2 * values[k][2]);
    }
    peak = 0;
    for (const double value : whole) {
      peak = std::max(peak, std::abs(value));
    }
    CHECK(values.back()[4] == doctest::Approx(peak).epsilon(1e-4));
    // of the window the values, and the calls so far once for all numbers of an array
    CHECK(std::count_if(twice.state().begin(), twice.state().end(), [](const auto& state) {
            return state.name.rfind("z.", 0) == 0;
          }) == 2 * 3 + 2 * 49 + 1);

    // a window of less than a period of the corner, 10 s, is an error, as is a program that is not
    // called at the interval of the filter
    const auto window = [](const std::string& head, const std::string& call) {
      return "import signal\nout state def z(u) " + head + "= " + call + "\n";
    };
    CHECK(mustCompile(window("every 2.5 ", "signal.zerophase(u, 0.1, 2.5, n = 5)[4]"))
              .checks()
              .empty());
    mustReject(window("every 2.5 ", "signal.zerophase(u, 0.1, 2.5, n = 4)[3]"),
               "`signal.zerophase` does not meet its check: the window of zerophase() covers a "
               "period of the corner");
    // the length of the window by the program
    CHECK(mustCompile(window("every 0.1 ",
                             "def n = ceil(2.1 / (0.1 * 0.1)) in "
                             "signal.zerophase(u, 0.1, 0.1, n)[n - 1]"))
              .state()
              .size() == 3 + 209 + 1);
    mustReject(window("", "signal.zerophase(u, 0.1, 2.5, n = 5)[4]"),
               "`signal.zerophase` is made for calls every 2.5, and the module gives no interval");
    mustReject(window("every 0.1 ", "signal.zerophase(u, 0.1, 2.5, n = 5)[4]"),
               "`signal.zerophase` is made for calls every 2.5, and the output `z` is called every "
               "0.1");

    // a filter that pauses, by its step
    const auto pauses =
        compileSderivModule("in u, h, on\nimport signal\n"
                            "def s = state s = signal.butterworth_rest\n"
                            "        next if on then signal.butterworth_step(s, u, 0.1, h) else s\n"
                            "out high = s.high\n");
    std::vector<double> some;
    std::vector<double> steps;
    for (const auto& call : calls) {
      if (call[2] != 0) {
        some.push_back(call[0]);
        steps.push_back(call[1]);
      }
    }
    const auto active = passed(some, steps);
    const auto held = inCalls(pauses, calls);
    for (std::size_t k = 0, n = 0; k < calls.size(); ++k) {
      n += calls[k][2] != 0 ? 1 : 0;
      CHECK(held[k][0] == doctest::Approx(active[n - 1]).epsilon(1e-12));
    }
  }

  TEST_CASE("the ground motion of a run: functions with state, loops and an out function") {
    const auto program = compileSderivModule(
        "import motion\nimport signal\n"
        "out state def motions(v1, v2, v3, dt) every 0.1 =\n"
        "  def angles = motion.angles(8)\n"
        "  in {pgv_v_hp = signal.peak(signal.highpass(v3, 0.1, dt)),\n"
        "      rotd50 = motion.rotd50(signal.peak(motion.rotated(v1, v2, angles))),\n"
        "      pgv_v_zp = signal.zerophase_peak(v3, 2.5, 0.1, n = 5)}\n");
    CHECK(program.callInterval() == 0.1);
    const auto names = stateNames(program);
    const auto has = [&](const std::string& name) {
      return std::ranges::find(names, name) != names.end();
    };
    CHECK(has("motions.pgv_v_hp.highpass.s.band"));
    CHECK(has("motions.pgv_v_hp.peak.p"));
    CHECK(has("motions.rotd50.peak.p[7]"));
    CHECK(has("motions.pgv_v_zp.zerophase_peak.z.zerophase.w.window.w[3]"));
    CHECK(names.size() == 3 + 1 + 8 + (3 + 4 + 1) + 1);
    // in the core format, and that read as a module, it is the same program
    const std::string text = printCore(program);
    CHECK(printCore(loadCore(text, "")) == text);
    CHECK(fingerprintText(compileSderivModule(text.substr(text.find('\n') + 1))) ==
          fingerprintText(program));
    // the largest motions along the angles are 3, 4.30, 4.95, 4.84, 4, 2.55, 2.12 and 1.69
    const auto values = inCalls(program, {{3, 4, 1, 0.1}, {1, -2, -3, 0.1}});
    CHECK(values[1][1] == doctest::Approx(3.5).epsilon(1e-14));
  }

  // ------------------------------------------------------------ negative ---

  TEST_CASE("strings are confined to dataset declarations") {
    mustReject(StringInExpression, "only allowed in a `dataset` declaration");
  }

  TEST_CASE("a bare name where a string belongs names the expected kind") {
    // The obvious first mistake with this syntax, so the message says what was
    // wanted rather than "unexpected token".
    mustReject(BareNameForString, "expected a quoted string");
  }

  TEST_CASE("an unknown grid kind is rejected at parse time") {
    mustReject(UnknownKind, "unknown kind");
  }

  TEST_CASE("an interpolation outside the vocabulary is caught before load") {
    mustReject(UnknownInterpolation, "unknown interpolation \"model.nc\"");
  }

  TEST_CASE("a grid must declare at least one component") {
    mustReject(NoComponents, "gives no components");
  }

  TEST_CASE("a duplicate component is rejected") {
    mustReject(DuplicateComponent, "duplicate component");
  }

  TEST_CASE("a grid shares the namespace of the definitions") {
    mustReject(GridNamedLikeDefinition, "has the name of a definition");
  }

  TEST_CASE("a sample names a grid and one of its components, and has coordinates") {
    mustReject(NoSuchComponent, "the dataset `m` has no component `vp`; it has rho");
    mustReject(NoSuchGrid, "`n` is no dataset");
    mustReject(GridAsValue, "`m` is a dataset; a component of it is sampled as m.c(x, y, z)");
    mustReject(ComponentWithoutCoordinates, "sampled with coordinates: m.rho(x, y, z)");
  }

  TEST_CASE("a grid gives its attributes in parentheses") {
    mustReject(PositionalGrid, "its attributes follow in parentheses");
  }

  TEST_CASE("an unterminated string points at its opening quote") {
    mustReject(UnterminatedString, "unterminated string");
  }

  TEST_CASE("the coordinate count is checked against the IR limit") {
    mustReject(WrongCoordinateCount, "1..6");
  }

  TEST_CASE("the defaults of a dataset are what they say, written out") {
    const auto program = mustCompile(R"(
in x, y, z
dataset m (kind = "asagi", path = "model.nc", variable = "z", components = ("rho"),
        interpolation = "linear", boundary = "clamp")
out r = select(lt(z, -1000), m.rho(x, y, z), 2700)
)");
    CHECK(program.fingerprint() == mustCompile(SelectOverLookup).fingerprint());
  }

  // ------------------------------------------------------ out def ----------

  TEST_CASE("a module names its own outputs and they can read each other") {
    const auto program = compileSderivModule(R"SD(
# a small material model
in x, y, z
dataset m (kind = "asagi", path = "model.nc", variable = "data", components = ("rho", "vp", "vs"),
        interpolation = "linear")

def vs = m.vs(x, y, z)

out def rho    = m.rho(x, y, z)
out def mu     = rho * vs * vs
out def lambda = rho * m.vp(x, y, z)**2.0 - 2.0 * mu
)SD");

    REQUIRE(program.outputs().size() == 3);
    CHECK(program.outputs()[0].name == "rho");
    CHECK(program.outputs()[1].name == "mu");
    CHECK(program.outputs()[2].name == "lambda");
    CHECK(program.grids().size() == 1);
    CHECK(program.roots().size() == 3);
  }

  TEST_CASE("an output read by a later output is interned, not duplicated") {
    // The reason the outputs live in ONE module rather than three sources: the
    // shared subexpression must be one node, or a module buys nothing over
    // three of one output each.
    const auto shared = compileSderivModule("in x\nout def a = sqrt(x)\nout def b = a + a\n");
    const auto separate =
        compileSderivModule("in x\nout def a = sqrt(x)\nout def b = sqrt(x) + sqrt(x)\n");
    CHECK(shared.arena().size() == separate.arena().size());
  }

  TEST_CASE("comments and blank lines are ignored") {
    const auto withComments = compileSderivModule(R"SD(
# leading comment
in x, y
out def a = x + 1.0   # trailing comment
#
out def b = y
)SD");
    const auto without = compileSderivModule("in x, y\nout def a = x + 1.0\nout def b = y\n");
    CHECK(withComments.fingerprint() == without.fingerprint());
  }

  TEST_CASE("the parameters of a function that is an output are the inputs of the module") {
    const auto same = [](const std::string& module, const std::string& written) {
      CAPTURE(module);
      const auto program = compileSderivModule(module);
      const auto other = compileSderivModule(written);
      CHECK(program.fingerprint() == other.fingerprint());
      REQUIRE(program.inputs().size() == other.inputs().size());
      for (std::size_t i = 0; i < program.inputs().size(); ++i) {
        CHECK(program.inputs()[i].name == other.inputs()[i].name);
      }
    };
    // short for `in`, the definition and its value as outputs: a number of the name of the
    // function, a record an output per field
    same("out def u(x, y) = x - y\n", "in x, y\nout u = x - y\n");
    same("out def m(x, y, z) = {rho = 2 * z, mu = x}\n",
         "in x, y, z\nout rho = 2 * z\nout mu = x\n");
    same("def f(z) = z * k\ndef k = 3\nout def m(z) : {a, b} = {b = f(z), a = z, c = 1}\n",
         "in z\nout a = z\nout b = z * 3\n");
    // a record of inputs, and parameters of the names of outputs, as at a boundary
    same("type inner = {v1, s_xy}\nout def ghost(s : inner, x) = {v1 = -s.v1, s_xy = s.s_xy + x}\n",
         "in v1, s_xy, x\nout v1 = -v1\nout s_xy = s_xy + x\n");
    same("out def v1(v1, v2) = v1 - v2\nout def v2(v2) = -v2\n",
         "in v1, v2\nout v1 = v1 - v2\nout v2 = -v2\n");
    // several share the inputs of a name, in the order in which they come, and one may call another
    same("out def rho(z) = 2 * z\nout def mu(y, x, z) = rho(z) * x\nout def c = 3\n",
         "in z, y, x\ndef r = 2 * z\nout rho = r\nout mu = r * x\nout c = 3\n");
    // the record of a definition without parameters gives an output per field as well
    same("in x\nout def p = {a = x, b = 2}\nout c = p.a + 1\n",
         "in x\nout a = x\nout b = 2\nout c = x + 1\n");
    // one that keeps a state, named after the function
    const auto sums =
        compileSderivModule("state def sum(v) = state s = 0 next s + v\n"
                            "out state def f(x, y) = {a = sum(x), b = {c = sum(y)}.c}\n");
    CHECK(stateNames(sums) == std::vector<std::string>{"f.a.sum.s", "f.b.c.sum.s"});
    CHECK(inCalls(sums, {{1.0, 2.0}, {3.0, 4.0}}) ==
          std::vector<std::vector<double>>{{1.0, 2.0}, {4.0, 6.0}});
    // a state the module declares may be one of what it computes from nothing of the point
    same("state n = 0\nnext n = n + 1\nout def u(x) = x * n\n",
         "in x\nstate n = 0\nnext n = n + 1\nout u = x * n\n");

    // there are no other inputs, and a definition reads what it is given
    mustReject("out def f(x) = x\nin y\nout v = y\n",
               "the module has the output `f(x)`, so its inputs are the parameters of its outputs, "
               "and it declares none with `in`");
    mustReject("def g(y) = x * y\nout def f(x, z) = g(z)\n",
               "`x` is not declared; the inputs of this module are the parameters of its outputs, "
               "which a definition reads as parameters of its own");
    // they are values of the point, numbers and records of them
    const std::string what = "the parameter `x` of the output `f` is ";
    mustReject("out def f(x : number[3]) = x[0]\n",
               what + "a number or a record of numbers, not a");
    mustReject("out def f(x : fixed) = x\n",
               what + "an input, a value of the point, and none that");
    mustReject("out def f(x : (number) -> number) = x(1)\n",
               what + "an input, a value of the point, and no function");
    mustReject("type t = {x, y}\nout def f(p : t, x) = x\n",
               what + "the input `x`, and so is another one");
    mustReject("state x = 0\nnext x = 1\nout def f(x) = x\n", "`x` is an input and a state");
    // the outputs are numbers, each of a name of its own
    mustReject("out def f(x) = [x, x]\n", "the output `f` is a number, not an array of 2");
    mustReject("out def f(x) = {a = [x, x]}\n", "the output `a` is a number, not an array of 2");
    mustReject("out def f(x) = {a = x}\nout def g(x) = {b = x, a = x}\n",
               "2:5: resolve: the output `a` is given twice");
    mustReject("in x\nout u = x\nout {u = x}\n", "3:5: resolve: the output `u` is given twice");
    // the mark of a state, which the message gives as it is written
    mustReject("out def f(x) = state s = 0 next s + x\n", "`out state def f(x) = ...`");
  }

  TEST_CASE("a program is called at the interval that its module gives") {
    const auto interval = [](const std::string& module) {
      CAPTURE(module);
      return mustCompile(module).callInterval();
    };
    // in the head of every output, of any form, or once for all of them
    CHECK(interval("out def f(x) every 0.1 = x\n") == 0.1);
    CHECK(interval("out state def f(x) : {a, b} every 0.1 =\n"
                   "  {a = state s = 0 next s + x, b = x}\n") == 0.1);
    CHECK(interval("in x\nout a every 1 / 8 = x\nout def b every 0.125 = 2 * x\n") == 0.125);
    CHECK(interval("in x\nevery 0.25\nout a = x\nout {b = x, c = 2 * x}\nout def d = -x\n") ==
          0.25);
    CHECK(interval("in x\nout {a = x}\nevery 0.25\n") == 0.25);
    CHECK(interval("in x\ndef r = {a = x}\nout r\nevery 0.25\n") == 0.25);
    CHECK(interval("every 0.25\nout def f(x) every 0.25 = x\nout def g(x) = -x\n") == 0.25);
    CHECK_FALSE(interval("out def f(x) = x\n").has_value());
    // `every` is no reserved word: a name stays one
    CHECK_FALSE(interval("in every\nout a = 2 * every\n").has_value());
    CHECK_FALSE(interval("def every(x) = 2 * x\nout def f(x) = every(x)\n").has_value());
    CHECK(interval("in x\ndef every = 2\nevery every\nout every every every = x\n") == 2);
    CHECK_FALSE(interval("in x\nout every = x\n").has_value());

    // a number that the program fixes
    CHECK(interval("def h = 0.1\nout def f(x) every h = x\n") == 0.1);
    CHECK(interval("def of(n : fixed) = 1 / n\nevery of(4)\nout def f(x) = x\n") == 0.25);
    const std::string what = "the interval of the calls is a ";
    mustReject("out def f(x, dt) every dt = x\n",
               "1:24: resolve: " + what + "number the program fixes, not one of the point");
    mustReject("every 0\nout def f(x) = x\n", "1:7: resolve: " + what + "positive number, not 0");
    mustReject("every -0.1\nout def f(x) = x\n", what + "positive number, not -0.1");
    mustReject("every 1 / 0\nout def f(x) = x\n", what + "positive number, not inf");
    mustReject("every nan\nout def f(x) = x\n", what + "positive number, not nan");
    mustReject("every [0.1]\nout def f(x) = x\n", "the interval of the calls");

    // the outputs are one program, which has one interval
    const std::string one = "; the outputs of a module are one program, which has one";
    mustReject("in x\nout a every 0.1 = x\nout b every 0.2 = x\n",
               "3:13: resolve: the output `b` is called every 0.2, and the output `a` every 0.1" +
                   one + " interval");
    mustReject("in x\nevery 0.1\nout b every 0.2 = x\n",
               "3:13: resolve: the output `b` is called every 0.2, and the module every 0.1" + one +
                   " interval");
    const std::string all = "`every 0.1`, a declaration of the module, gives it for all of them";
    mustReject("in x\nout a every 0.1 = x\nout b = x\n",
               "3:5: resolve: the output `b` gives no interval, and the output `a` is called every "
               "0.1" +
                   one + ": " + all);
    mustReject("in x\nout {b = x}\nout a every 0.1 = x\n",
               "2:5: resolve: this output gives no interval, and the output `a` is called every "
               "0.1" +
                   one + ": " + all);
    mustReject("every 0.1\nevery 0.1\nout def f(x) = x\n",
               "2:1: parse: the module declares the interval of its calls twice");
  }

  TEST_CASE("a function with state may be made for calls at an interval, which the program has") {
    const std::string sum = "state def sum(u, h : fixed) every h = state s = 0 next s + h * u\n";
    const auto interval = [&](const std::string& module) {
      CAPTURE(module);
      return mustCompile(sum + module).callInterval();
    };
    CHECK(interval("out state def f(x) every 0.5 = sum(x, 0.5)\n") == 0.5);
    CHECK(interval("every 0.5\nout state def f(x) = sum(x, 1 / 2)\n") == 0.5);
    // through functions, which need not say it
    CHECK(interval("state def twice(u) = [sum(u, 0.5), sum(2 * u, 0.5)]\n"
                   "out state def f(x) every 0.5 = twice(x)[1]\n") == 0.5);
    const std::string made = "`sum` is made for calls every 0.25, and ";
    mustReject(sum + "out state def f(x) = sum(x, 0.25)\n",
               "2:22: resolve: " + made +
                   "the module gives no interval: `every 0.25`, a declaration of it, or in the "
                   "heads of its outputs, `out state def f(...) every 0.25 = ...`");
    mustReject(sum + "out state def f(x) every 0.5 = sum(x, 0.5) + sum(x, 0.25)\n",
               "2:46: resolve: " + made + "the output `f` is called every 0.5");
    mustReject(sum + "every 0.5\nout state def f(x) = sum(x, 0.25)\n",
               made + "the module is called every 0.5");
    // the call of the module that leads there
    mustReject(sum + "state def half(u) = sum(u, 0.25)\nout state def f(x) every 0.5 = half(x)\n",
               made + "the output `f` is called every 0.5 (in the call of `half` at 3:32)");
    // one that nothing reads asks for nothing, as it is no part of the program
    CHECK_FALSE(interval("in x\ndef unread = sum(x, 0.25)\nout f = x\n").has_value());
    CHECK_FALSE(interval("in x\nout f = {a = x, b = sum(x, 0.25)}.a\n").has_value());
    // a number of its call, as any other the program fixes
    mustReject("state def sum(u, h) every h = state s = 0 next s + h * u\n"
               "out state def f(x, dt) every 0.5 = sum(x, dt)\n",
               "1:27: resolve: the interval of the calls is a number the program fixes, not one of "
               "the point");
    // where there is no program that is called
    const std::string neither = "`every` in the head of an output, `out def f`, is the interval at "
                                "which the program is called, and in that of a function that keeps "
                                "a state, `state def`, the one it is made for; `f` is neither";
    mustReject("def f(x) every 0.1 = x\nin v\nout u = f(v)\n", "1:10: parse: " + neither);
    mustReject("in v\nout u = def f every 0.1 = v in f\n", "2:15: parse: " + neither);
  }

  TEST_CASE("out def is refused where it would not mean anything") {
    // No outputs at all: the module produces nothing, which is a configuration
    // error rather than an empty program.
    mustReject("in x\ndef a = x\n", "the module declares no outputs");

    // An expression by itself has no name: every output says its own.
    mustReject("in x\nx + 1.0\n", "expected a declaration");
    mustReject("in x\nout def a = x\nx + 1.0\n", "expected a declaration");

    // A duplicate plain def is an error, not last-wins.
    mustReject("def a = 1\ndef a = 2\nout def b = a\n", "duplicate definition `a`");
  }

  TEST_CASE("g is an input: the gravitational acceleration, which a run gives") {
    // an input like any other, which the module declares
    CHECK(compileSderivModule("in g\nout def u = 2 * g\n").inputs()[0].name == "g");
    Program program = compileSderivModule("in x, g, y\nout u = g * x\n");
    REQUIRE(program.inputs().size() == 3);
    // a run gives its value, from the parameter file; the other inputs keep their places
    ScriptSettings before = scriptSettings();
    ScriptSettings run;
    run.runInputs = {{"g", 9.81e-3}};
    setScriptSettings(run);
    supplyRunInputs(program);
    Program called = compileSderivModule("in g, x\nevery 0.5\nout u = g * x\n");
    supplyRunInputs(called);
    setScriptSettings(std::move(before));
    CHECK(called.callInterval() == 0.5);
    REQUIRE(program.inputs().size() == 2);
    CHECK(program.inputs()[0].name == "x");
    CHECK(program.inputs()[1].name == "y");
    reader::datafield::GridStore store;
    CHECK(interpretValues(program, store, {2.0, 0.0}, 1) == std::vector<double>{9.81e-3 * 2.0});
    // and without it, a program keeps the input
    Program kept = compileSderivModule("in g\nout u = g\n");
    supplyRunInputs(kept);
    CHECK(kept.inputs().size() == 1);
  }

  TEST_CASE("a definition without parameters may take the name of a constant or function") {
    // where the name is read, it is the definition; where it is called, the function -- as in the
    // core format, whose names of operations are no reserved words
    reader::datafield::GridStore store;
    CHECK(interpretValues(
              compileSderivModule("in x\ndef g = 2.0 * x\nout def u = g\n"), store, {3.0}, 1) ==
          std::vector<double>{6.0});
    CHECK(interpretValues(compileSderivModule("in x\ndef exp = x\nout def u = exp + exp(0.0)\n"),
                          store,
                          {3.0},
                          1) == std::vector<double>{4.0});
    CHECK(interpretValues(
              compileSderivModule("in x\nout def pi = x\nout def u = pi\n"), store, {3.0}, 1) ==
          std::vector<double>{3.0, 3.0});
    CHECK(interpretValues(compileSderivModule("in x\ndef max = x\nout def u = max(max, 2.0)\n"),
                          store,
                          {3.0},
                          1) == std::vector<double>{3.0});
    // one with parameters may not: a call would no longer reach the function
    for (const std::string name : {"exp", "pi", "f32", "select", "lt", "gt", "ge", "lnot"}) {
      mustReject(concat({"def ", name, "(v) = v\nout def u = ", name, "(1)\n"}),
                 "the definition `" + name + "` takes parameters and has the name");
    }
  }

  TEST_CASE("a definition that reads itself is an error, not a recursion") {
    mustReject("out def a = a + 1.0\n", "`a` is defined in terms of itself");
    mustReject("def a = b * 2.0\ndef b = c\ndef c = a\nout def d = a\n",
               "`a` is defined in terms of itself, through `b`, `c`");
    mustReject("def f(p) = f(p) + 1.0\nout def c = f(1)\n", "`f` is defined in terms of itself");
    // in what nothing reads, too
    mustReject("def a = a\nout def b = 1\n", "`a` is defined in terms of itself");
    // a function applied to itself is not a cycle
    CHECK_NOTHROW(
        static_cast<void>(compileSderivModule("in x\ndef f(p) = 2.0 * p\nout def c = f(f(x))\n")));
  }

  TEST_CASE("an output may have the name of an input, which the module reads as the input") {
    // the inner state of a boundary onto its ghost state, as one parallel assignment
    const auto program = compileSderivModule(
        "in v1, s_xy\nout v1 = -v1\nout s_xy = s_xy + 0.5 * v1\nout s_yy = 3.0\n");
    std::set<std::string> inputs;
    for (const auto& input : program.inputs()) {
      inputs.insert(input.name);
    }
    CHECK(inputs == std::set<std::string>{"v1", "s_xy"});
    REQUIRE(program.outputs().size() == 3);
    CHECK(channelsRead(program, {program.roots()[1]}) == std::set<std::string>{"v1", "s_xy"});

    // evaluated under other names for the outputs, as a table has one column per name
    Program renamed;
    renamed.arena() = program.arena();
    for (const auto& input : program.inputs()) {
      renamed.addInput(input.name, input.type);
    }
    for (std::size_t i = 0; i < program.outputs().size(); ++i) {
      renamed.addOutput(
          "ghost_" + program.outputs()[i].name, program.outputs()[i].type, program.roots()[i]);
    }
    const double v1 = 2.0;
    const double sxy = 3.0;
    std::vector<double> ghost(3, -1.0);
    reader::scripting::DataTable table(1);
    table.bindViewConst<double>("v1", reader::scripting::Direction::In, &v1);
    table.bindViewConst<double>("s_xy", reader::scripting::Direction::In, &sxy);
    for (std::size_t i = 0; i < ghost.size(); ++i) {
      table.bindView<double>(
          renamed.outputs()[i].name, reader::scripting::Direction::Out, &ghost[i]);
    }
    auto binding = Binding::bind(renamed, table);
    reader::datafield::GridStore store;
    const auto kernel = makeKernel(renamed, binding, store, BackendOptions{});
    kernel->precompute(table);
    kernel->run(table);
    CHECK(ghost[0] == -2.0);
    // the input v1, not the ghost value
    CHECK(ghost[1] == 4.0);
    CHECK(ghost[2] == 3.0);
  }

  TEST_CASE("every definition is lowered once, however often it is read") {
    // every definition reads the previous one three times: lowered again at every read, the chain
    // would take 3^60 steps
    std::string source = "in x\ndef v0 = x\n";
    for (int i = 1; i <= 60; ++i) {
      const auto previous = "v" + std::to_string(i - 1);
      source += concat(
          {"def v", std::to_string(i), " = ", previous, " * ", previous, " - ", previous, "\n"});
    }
    source += "out def u = v60\n";
    const auto program = compileSderivModule(source);
    REQUIRE(program.outputs().size() == 1);
    // two operations per definition, the input and nothing else
    CHECK(program.arena().size() <= 3 * 60 + 2);

    // as does a function, per argument
    std::string calls = "in x\ndef f(p) = p * p + 1.0\ndef w0 = x\n";
    for (int i = 1; i <= 40; ++i) {
      const auto previous = "w" + std::to_string(i - 1);
      calls += concat({"def w", std::to_string(i), " = f(", previous, ") + f(", previous, ")\n"});
    }
    calls += "out def u = w40\n";
    CHECK_NOTHROW(static_cast<void>(compileSderivModule(calls)));
  }

  TEST_CASE("long chains of definitions and of terms take no stack") {
    constexpr int Chain = 30000;
    std::string chain = "in x\ndef d0 = x\n";
    for (int i = 1; i <= Chain; ++i) {
      chain += "def d" + std::to_string(i) + " = d" + std::to_string(i - 1) + " + 1.0\n";
    }
    chain += "out def u = d" + std::to_string(Chain) + "\n";
    std::string sum = "in x\nout def u = x";
    for (int i = 0; i < 100000; ++i) {
      sum += " + 1.0";
    }
    sum += '\n';
    for (const auto& [source, expected] :
         {std::pair{chain, Chain + 0.5}, std::pair{sum, 100000.5}}) {
      const auto program = compileSderivModule(source);
      const double x = 0.5;
      double u = 0;
      reader::scripting::DataTable table(1);
      table.bindViewConst<double>("x", reader::scripting::Direction::In, &x);
      table.bindView<double>("u", reader::scripting::Direction::Out, &u);
      auto binding = Binding::bind(program, table);
      reader::datafield::GridStore store;
      const auto kernel = makeKernel(program, binding, store, BackendOptions{});
      kernel->precompute(table);
      kernel->run(table);
      CHECK(u == expected);
    }
  }

  TEST_CASE("an expression nested too deep is an error, not a crash") {
    const auto nested = [](int depth) {
      return "in x\nout def u = " + std::string(static_cast<std::size_t>(depth), '(') + "x" +
             std::string(static_cast<std::size_t>(depth), ')') + "\n";
    };
    CHECK_NOTHROW(static_cast<void>(compileSderivModule(nested(256))));
    mustReject(nested(100000), "nested");
    mustReject("in x\nout def u = " + std::string(100000, '-') + "x\n", "nested");
  }

  TEST_CASE("calls nested too deep are an error, not a crash") {
    // functions, each of which calls the one before, whose value is evaluated in its own
    const auto chain = [](int length) {
      std::string source = "in x\ndef call0(p) = p + 1\n";
      for (int i = 1; i < length; ++i) {
        source +=
            "def call" + std::to_string(i) + "(p) = call" + std::to_string(i - 1) + "(p) + 1\n";
      }
      return source + "out u = call" + std::to_string(length - 1) + "(x)\n";
    };
    reader::datafield::GridStore store;
    CHECK(interpretValues(compileSderivModule(chain(1000)), store, {3.0}, 1) ==
          std::vector<double>{1003.0});
    mustReject(chain(5000), "nested deeper than 4096 levels, those of the definitions it calls");
  }

  TEST_CASE("the values a module fixes are found once each, and without recursion") {
    reader::datafield::GridStore store;
    // each reads the one before twice: found again at every read, they would take 2^60 steps
    std::string doubled = "in x\ndef a0 = 1\n";
    std::string chosen = "in x\ndef t0 = x > 0\n";
    for (int i = 1; i <= 60; ++i) {
      const std::string last = std::to_string(i - 1);
      const std::string next = std::to_string(i);
      doubled += concat({"def a", next, " = a", last, " + a", last, "\n"});
      chosen += concat({"def t",
                        next,
                        " = if x > ",
                        next,
                        " then t",
                        last,
                        " else (if x < ",
                        next,
                        " then t",
                        last,
                        " else 0)\n"});
    }
    const auto state = compileSderivModule(doubled + "state s = a60\nnext s = s + x\nout u = s\n");
    REQUIRE(state.state().size() == 1);
    CHECK(state.state().front().initial == std::ldexp(1.0, 60));
    CHECK(
        interpretValues(compileSderivModule(chosen + "out u = t60 and x > 0\n"), store, {3.5}, 1) ==
        std::vector<double>{1.0});
    // an index that is a sum of 65536 numbers, a chain of operations as long
    CHECK(interpretValues(
              compileSderivModule("in x\nout u = [x, 2 * x][sum(range(65536)) - 2147450879]\n"),
              store,
              {3.0},
              1) == std::vector<double>{6.0});
  }
}

} // namespace seissol::unit_test
