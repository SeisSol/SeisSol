// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The core format of sderiv (Expr/Core.h): what the loader reads and rejects, with the line and the
// column, and the normal form the printer writes, which reads back into the same program.

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Core.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Record.h"
#include "Expr/SderivFrontend.h"
#include "Expr/Sha256.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "Setup.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <unistd.h>
#include <utility>
#include <vector>

namespace seissol::unit_test {

using namespace seissol::expr;

namespace {

/// The outputs of `program` at one point, with the inputs `inputs` (by name), by the interpreter,
/// in the order of program.outputs().
std::vector<double> evaluateAt(const Program& program,
                               const std::vector<std::pair<std::string, double>>& inputs) {
  reader::scripting::DataTable table(1);
  std::vector<double> in(inputs.size());
  for (std::size_t i = 0; i < inputs.size(); ++i) {
    in[i] = inputs[i].second;
    table.bindViewConst<double>(inputs[i].first, reader::scripting::Direction::In, &in[i]);
  }
  std::vector<double> out(program.outputs().size(), -1.0);
  for (std::size_t o = 0; o < out.size(); ++o) {
    table.bindView<double>(program.outputs()[o].name, reader::scripting::Direction::Out, &out[o]);
  }
  auto binding = Binding::bind(program, table);
  reader::datafield::GridStore store;
  BackendOptions options;
  options.quiet = true;
  const auto kernel = makeKernel(program, binding, store, options);
  kernel->precompute(table);
  kernel->run(table);
  return out;
}

bool sameBits(double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; }

/// The error loading `text` gives: its line, its column and its message.
struct Failure {
  int line{0};
  int column{0};
  std::string message;
};

Failure failureOf(const std::string& text) {
  try {
    static_cast<void>(loadCore(text, "model.sderiv"));
  } catch (const CoreError& error) {
    return Failure{
        .line = error.where().line, .column = error.where().column, .message = error.what()};
  }
  FAIL("the core text loaded: " << text);
  return {};
}

/// The material of the specification, without its check and with the whole hash.
constexpr auto Material = R"(#!sderiv 1
meta generator = "easi 1.8.0"
meta source = "material.yaml", "sha256:9f86d081884c7d659a2feaa0c55ad015a3bf4f1b2b0b822cd15d6c15b0f00a08"
in x, y, z
dataset m (kind = "asagi", path = "vmodel.nc", variable = "data",
           components = ("rho", "mu", "lambda"),
           interpolation = "linear", boundary = "clamp")
def t0 = lt(z, -2000)
def t1 = m.rho(x, y, z)
def t2 = -0.5 * z
def t3 = 2600 + t2
def t4 = select(t0, t1, t3)
out rho = t4
)";

/// `text` without its first line, the header: a module of the full language.
std::string withoutHeader(const std::string& text) { return text.substr(text.find('\n') + 1); }

/// `text` without its `meta line`s: the full language gives the positions in the file itself,
/// where a core file without them has none.
std::string withoutLines(const std::string& text) {
  std::string out;
  std::istringstream lines(text);
  for (std::string line; std::getline(lines, line);) {
    if (line.rfind("meta line", 0) != 0) {
      out += line + "\n";
    }
  }
  return out;
}

/// That the core text `text` of the file `file` is, without its header, a module of the full
/// language, of the same program: the same normal form but for the positions, and the same
/// fingerprint.
void sameInFullLanguage(const std::string& text, const std::string& file = "") {
  CAPTURE(text);
  SderivOptions options;
  options.file = file;
  const Program core = loadCore(text, file);
  const Program full = compileSderivModule(withoutHeader(text), options);
  CHECK(full.fingerprint() == core.fingerprint());
  CHECK(withoutLines(printCore(full)) == withoutLines(printCore(core)));
}

/// The derived output of the specification: the peak ground velocity.
constexpr auto PeakVelocity = R"(#!sderiv 1
in v1, v2, v3
state pgv = 0
def t0 = v1 * v1
def t1 = v2 * v2
def t2 = t0 + t1
def t3 = v3 * v3
def t4 = t2 + t3
def t5 = sqrt(t4)
def t6 = max(pgv, t5)
next pgv = t6
out pgv = t6
)";

} // namespace

TEST_SUITE("ExprCore") {

  TEST_CASE("the examples of the specification load, and print as they are written") {
    for (const char* text : {Material, PeakVelocity}) {
      CAPTURE(text);
      const Program program = loadCore(text, "");
      // the normal form is what the specification writes
      CHECK(printCore(program) == text);
    }
    const Program material = loadCore(Material, "/data/run/material.sderiv");
    REQUIRE(material.grids().size() == 1);
    // a relative path is relative to the directory of the core file
    CHECK(material.grids()[0].path == "/data/run/vmodel.nc");
    CHECK(material.grids()[0].variable == "data");
    REQUIRE(material.meta().size() == 2);
    CHECK(material.meta()[1].values[1].text ==
          "sha256:9f86d081884c7d659a2feaa0c55ad015a3bf4f1b2b0b822cd15d6c15b0f00a08");
  }

  TEST_CASE("a program prints, loads back the same, and prints the same again") {
    // from the full language: names, nesting, functions, constants, states and types
    const Program program = compileSderivModule(R"(
in x, y, t, z
dataset m (kind = "asagi", path = "/data/vmodel.nc", variable = "data",
           components = ("rho", "vs"), interpolation = "cubic", boundary = "fail", time = 2)
def f(p) = p * p + 1.5
def two = 2
state f64 sum = 0.0
next sum = f64(m.rho(x, y, t) * f(z)) + sum
out def u = real(sum) - pi * select(lt(x, y), m.vs(x, y, t), -0.25)
out def w = exp(-x) / two
)");
    const std::string text = printCore(program);
    CAPTURE(text);
    const Program loaded = loadCore(text, "");
    CHECK(printCore(loaded) == text);
    CHECK(
        text.find("dataset m (kind = \"asagi\", path = \"/data/vmodel.nc\", variable = \"data\",\n"
                  "           components = (\"rho\", \"vs\"),\n"
                  "           interpolation = \"cubic\", boundary = \"fail\", time = 2)\n") !=
        std::string::npos);
    CHECK(text.find("state f64 sum = 0\n") != std::string::npos);

    // and computes the same bits
    const Program plain = compileSderivModule("in x, y, z\n"
                                              "out def u = (x - y) * exp(-x) / (z + 0.1)\n"
                                              "out def v = select(le(x, 0.3), pow(y, 2), -z)\n");
    const Program back = loadCore(printCore(plain), "");
    const auto expected = evaluateAt(plain, {{"x", 0.25}, {"y", -1.5}, {"z", 3.0}});
    const auto actual = evaluateAt(back, {{"x", 0.25}, {"y", -1.5}, {"z", 3.0}});
    REQUIRE(expected.size() == actual.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
      CHECK(sameBits(expected[i], actual[i]));
    }
  }

  TEST_CASE("numbers are read with correct rounding, and print in their shortest form") {
    const auto valueOf = [](const std::string& number) {
      const Program program = loadCore("#!sderiv 1\nout u = " + number + "\n", "");
      return program.arena()[program.roots()[0]].value;
    };
    CHECK(valueOf(".5") == 0.5);
    CHECK(valueOf("2.") == 2.0);
    CHECK(valueOf("1e-3") == 1e-3);
    CHECK(valueOf("2.5E+3") == 2500.0);
    CHECK(valueOf("0x1.8p+1") == 3.0);
    CHECK(valueOf("0X1P-1") == 0.5);
    CHECK(valueOf("0.1") == 0.1);
    CHECK(valueOf("-2.5") == -2.5);
    CHECK(std::isinf(valueOf("inf")));
    CHECK(valueOf("-inf") < 0);
    CHECK(std::isnan(valueOf("nan")));
    // beyond the range: an infinity or zero, not an error
    CHECK(valueOf("1e999") == std::numeric_limits<double>::infinity());
    CHECK(valueOf("-1e999") == -std::numeric_limits<double>::infinity());
    CHECK(valueOf("1e-999") == 0.0);
    CHECK(valueOf("0x1p-1080") == 0.0);
    CHECK(valueOf("4.9e-324") == std::numeric_limits<double>::denorm_min());
    // negation of a number is a number; of anything else an operation
    const Program negation = loadCore("#!sderiv 1\nin x\nout u = -(2.5)\nout v = -x\n", "");
    CHECK(negation.arena()[negation.roots()[0]].kind == Kind::Const);
    CHECK(negation.arena()[negation.roots()[1]].kind == Kind::PW);

    const auto printed = [](double value) {
      Program program;
      program.addOutput("u", reader::scripting::DataType::F64, program.arena().konst(value));
      const std::string text = printCore(program);
      return text.substr(text.find("out u = ") + 8, text.size() - text.find("out u = ") - 9);
    };
    CHECK(printed(0.1) == "0.1");
    CHECK(printed(1e23) == "1e+23");
    CHECK(printed(-0.0) == "-0");
    CHECK(printed(std::numeric_limits<double>::infinity()) == "inf");
    CHECK(printed(-std::numeric_limits<double>::infinity()) == "-inf");
    CHECK(printed(std::numeric_limits<double>::quiet_NaN()) == "nan");
    for (const double value : {0.1, 1.0 / 3.0, 5e-324, -1e308, 123456789.0}) {
      CHECK(sameBits(valueOf(printed(value)), value));
    }
  }

  TEST_CASE("names: escaped where they are reserved, and operations are not reserved") {
    const Program program =
        loadCore("#!sderiv 1\nin `in`, `next`, max, `a b`\nout u = max(max, `in`) + `a b`\n"
                 "out `out` = `next`\n",
                 "");
    REQUIRE(program.inputs().size() == 4);
    CHECK(program.inputs()[0].name == "in");
    const std::string text = printCore(program);
    // in the order of the program
    CHECK(text.find("in `in`, `next`, max, `a b`\n") != std::string::npos);
    CHECK(text.find("def t0 = max(max, `in`)\n") != std::string::npos);
    CHECK(text.find("out `out` = `next`\n") != std::string::npos);
    CHECK(printCore(loadCore(text, "")) == text);
  }

  TEST_CASE("names: the reserved words are those of the full language, in both") {
    for (const std::string word : {"meta",   "in",  "dataset", "def",  "state", "next", "out",
                                   "check",  "inf", "nan",     "type", "for",   "fold", "fixed",
                                   "import", "if",  "then",    "else", "and",   "or",   "not"}) {
      CAPTURE(word);
      // escaped as it is printed, and read back, by the full language too
      Program program;
      program.addInput(word, reader::scripting::DataType::F64);
      program.addOutput("u", reader::scripting::DataType::F64, program.arena().field(word));
      const std::string text = printCore(program);
      CHECK(text.find("in `" + word + "`") != std::string::npos);
      CHECK(printCore(loadCore(text, "")) == text);
      const std::string body = text.substr(text.find('\n') + 1);
      CHECK(compileSderivModule(body).inputs().front().name == word);
      // and no name otherwise
      const std::string plain = "in " + word + "\nout u = 1\n";
      CHECK_THROWS_AS(static_cast<void>(loadCore("#!sderiv 1\n" + plain, "")), CoreError);
      CHECK_THROWS_AS(static_cast<void>(compileSderivModule(plain)), SderivError);
    }
    // `let`, which was reserved once, is a name like any other
    CHECK(loadCore("#!sderiv 1\nin let\nout u = let\n", "").inputs().front().name == "let");
    CHECK(compileSderivModule("in let\nout u = let\n").inputs().front().name == "let");
    // where a name is meant, the error says that the word is none
    const auto errorOf = [](const std::string& source) -> std::string {
      try {
        static_cast<void>(compileSderivModule(source));
      } catch (const SderivError& error) {
        return error.what();
      }
      return "";
    };
    CHECK(errorOf("in x\nout u = fold * x\n").find("`fold` is a reserved word") !=
          std::string::npos);
    CHECK(errorOf("in fixed\nout u = 1\n").find("`fixed` is a reserved word") != std::string::npos);
  }

  TEST_CASE("SHA-256 in pieces, and of a file") {
    std::string data;
    for (int i = 0; i < 1000; ++i) {
      data.push_back(static_cast<char>(i * 37 % 251));
    }
    // pieces that end inside a block, on its end, and beyond it
    Sha256 pieces;
    std::size_t at = 0;
    for (const std::size_t size : {1, 63, 64, 65, 7, 800}) {
      pieces.update(data.data() + at, size);
      at += size;
    }
    CHECK(at == data.size());
    CHECK(pieces.finish() == sha256(data));
    CHECK(sha256("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");

    const std::string path = "seissol-test-sha256-" + std::to_string(::getpid()) + ".bin";
    {
      std::ofstream file(path, std::ios::binary);
      file << data;
    }
    CHECK(sha256OfFile(path) == sha256(data));
    // again, from the cache where there is one
    CHECK(sha256OfFile(path) == sha256(data));
    std::filesystem::remove(path);
    CHECK(sha256OfFile(path).empty());
  }

  TEST_CASE("a program read back from its normal form keeps its fingerprint") {
    // inputs and outputs in an order other than that of their names; a number negated in the full
    // language, which the core format reads as a number
    for (const Program& program :
         {loadCore("#!sderiv 1\nin x, group\nout u = select(lt(x, 0.5), x, 2 * x)\n"
                   "out g = group * 1\n",
                   ""),
          compileSderivModule("in t, x\nout def u = -5.4 * t - 3.14 * x\nout def a = -(2 * t)\n",
                              SderivOptions{})}) {
      const Program again = loadCore(printCore(program), "");
      CAPTURE(printCore(program));
      CAPTURE(program.canonicalForm());
      CAPTURE(again.canonicalForm());
      CHECK(again.fingerprint() == program.fingerprint());
    }
  }

  TEST_CASE("every operation of the program has a spelling, and reads back") {
    for (int f = 0; f <= static_cast<int>(Fn::Select); ++f) {
      const auto fn = static_cast<Fn>(f);
      CAPTURE(name(fn));
      Program program;
      program.addInput("x", reader::scripting::DataType::F64);
      program.addInput("y", reader::scripting::DataType::F64);
      program.addInput("z", reader::scripting::DataType::F64);
      Arena& arena = program.arena();
      const NodeId x = arena.field("x");
      const NodeId y = arena.field("y");
      const NodeId z = arena.field("z");
      const NodeId value = arity(fn) == 1   ? arena.pw(fn, x)
                           : arity(fn) == 2 ? arena.pw(fn, x, y)
                                            : arena.pw(fn, x, y, z);
      program.addOutput("u", reader::scripting::DataType::F64, value);
      const std::string text = printCore(program);
      const Program loaded = loadCore(text, "");
      const Node& node = loaded.arena()[loaded.roots()[0]];
      CHECK(node.kind == Kind::PW);
      CHECK(node.fn == fn);
    }
  }

  TEST_CASE("the types of values: conversions and states of a type of their own") {
    const std::string text = R"(#!sderiv 1
in t
state f64 sum = 0
def t0 = f64(t)
def t1 = sum + t0
def t2 = real(t1)
def t3 = f32(t2)
next sum = t1
out s = t3
out u = t2
)";
    const Program program = loadCore(text, "");
    REQUIRE(program.state().size() == 1);
    CHECK(program.state()[0].type == ValueType::F64);
    CHECK(printCore(program) == text);
  }

  TEST_CASE("an error names the file, the line and the column") {
    struct Case {
      std::string text;
      int line;
      int column;
      std::string fragment;
    };
    const std::vector<Case> cases = {
        {.text = "in x\n", .line = 1, .column = 1, .fragment = "starts with the header"},
        {.text = "\xEF\xBB\xBF#!sderiv 1\n", .line = 1, .column = 1, .fragment = "byte order mark"},
        {.text = "#!sderiv\n", .line = 1, .column = 9, .fragment = "names the version"},
        {.text = "#!sderiv 2\n", .line = 1, .column = 10, .fragment = "needs version 2"},
        {.text = "#!sderiv 1\nin x\nout u = x + y\n",
         .line = 3,
         .column = 13,
         .fragment = "`y` is not declared"},
        {.text = "#!sderiv 1\nin x\nout u = x\nout v = u\n",
         .line = 4,
         .column = 9,
         .fragment = "an output cannot be read"},
        {.text = "#!sderiv 1\nin x, x\n", .line = 2, .column = 7, .fragment = "declared twice"},
        {.text = "#!sderiv 1\nin x\ndef x = 1\n",
         .line = 3,
         .column = 5,
         .fragment = "declared twice"},
        {.text = "#!sderiv 1\nstate s = 0\n",
         .line = 2,
         .column = 7,
         .fragment = "has no next value"},
        {.text = "#!sderiv 1\nin x\nnext x = 1\n", .line = 3, .column = 6, .fragment = "is none"},
        {.text = "#!sderiv 1\nin x\nout u = foo(x)\n",
         .line = 3,
         .column = 9,
         .fragment = "no operation `foo`"},
        {.text = "#!sderiv 1\nin x\nout u = max(x)\n",
         .line = 3,
         .column = 9,
         .fragment = "takes 2 arguments, not 1"},
        {.text = "#!sderiv 1\nin x\nout u = percentile(50)\n",
         .line = 3,
         .column = 9,
         .fragment = "the percentile and 1 to 1024 values"},
        {.text = "#!sderiv 1\nin x\nout u = x\nmeta a = \"b\"\n",
         .line = 4,
         .column = 1,
         .fragment = "directly after the header"},
        {.text = "#!sderiv 1\nin x\nout u = x $ 1\n",
         .line = 3,
         .column = 11,
         .fragment = "unexpected character `$`"},
        {.text = "#!sderiv 1\nin x\nout u = 2x\n",
         .line = 3,
         .column = 10,
         .fragment = "followed by `x`"},
        {.text = "#!sderiv 1\nevery 1\nevery 1\n",
         .line = 3,
         .column = 1,
         .fragment = "interval of the calls is declared twice"},
        {.text = "#!sderiv 1\nevery 0\n",
         .line = 2,
         .column = 7,
         .fragment = "the interval of the calls is a positive number, not 0"},
        {.text = "#!sderiv 1\nin x\nevery x\n",
         .line = 3,
         .column = 7,
         .fragment = "the interval of the calls, a positive number"},
        {.text = "#!sderiv 1\nin x\nout u = 0x1.8\n",
         .line = 3,
         .column = 9,
         .fragment = "binary exponent"},
        {.text = "#!sderiv 1\nin x\nout u = \"x\n",
         .line = 3,
         .column = 9,
         .fragment = "ends with \" on its line"},
        {.text = "#!sderiv 1\nin def\n", .line = 2, .column = 4, .fragment = "reserved word"},
        {.text = "#!sderiv 1\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
                 "components = (\"rho\"), interpolation = \"linear\")\n",
         .line = 2,
         .column = 9,
         .fragment = "gives no boundary"},
        {.text = "#!sderiv 1\ndataset m (kind = \"asagi\", colour = \"red\")\n",
         .line = 2,
         .column = 28,
         .fragment = "no attribute `colour`"},
        {.text = "#!sderiv 1\ndataset m (kind = \"netcdf\", path = \"a.nc\", variable = \"z\", "
                 "components "
                 "= "
                 "(\"rho\"), interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 12,
         .fragment = "\"asagi\", \"scec\", \"table\", \"inline\" or \"cells\""},
        // the attributes of the kind, and the values of an inline grid as its axes nest them
        {.text = "#!sderiv 1\ndataset f (kind = \"scec\", path = \"f.txt\", variable = \"z\", "
                 "components = "
                 "(\"mu_s\"), interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 43,
         .fragment = "a dataset of the kind \"scec\" has no attribute `variable`"},
        {.text = "#!sderiv 1\ndataset t (kind = \"table\", path = \"t.csv\", components = (\"v\"), "
                 "interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 9,
         .fragment = "gives no coordinates"},
        {.text = "#!sderiv 1\ndataset m (kind = \"inline\", components = (\"a\", \"b\"), knots = "
                 "((1, 2)), "
                 "values = ((0, 1), (2)), interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 90,
         .fragment = "expected the 2 components of a node (a, b), not 1"},
        {.text =
             "#!sderiv 1\ndataset m (kind = \"inline\", components = (\"a\"), knots = ((1, 2)), "
             "values = (0, 1), interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 77,
         .fragment = "expected a tuple of the 1 components of a node (a)"},
        {.text =
             "#!sderiv 1\nin x\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
             "components "
             "= (\"rho\"), interpolation = \"linear\", boundary = \"clamp\")\nout u = m.vp(x)\n",
         .line = 4,
         .column = 11,
         .fragment = "no component `vp`"},
        {.text = "#!sderiv 1\nin x\nout u = x\nout u = x\n",
         .line = 4,
         .column = 5,
         .fragment = "given twice"},
        {.text = "#!sderiv 1\nin x\n# ä comment\nout u = ä\n",
         .line = 4,
         .column = 9,
         .fragment = "unexpected character `ä`"},
        // every other error of the loader
        {.text = "#!sderiv 1.5\n", .line = 1, .column = 10, .fragment = "as a whole number"},
        {.text = "#!sderiv 0\n", .line = 1, .column = 10, .fragment = "no version 0"},
        {.text = "#!sderiv 1\nin `x\n",
         .line = 2,
         .column = 4,
         .fragment = "ends with ` on its line"},
        {.text = "#!sderiv 1\nin ``\n", .line = 2, .column = 4, .fragment = "is not empty"},
        {.text = "#!sderiv 1\nin x\nout u = 1e\n",
         .line = 3,
         .column = 9,
         .fragment = "the exponent of a number has digits"},
        {.text = "#!sderiv 1\nin x\nout u = 0x\n",
         .line = 3,
         .column = 9,
         .fragment = "a hexadecimal number has digits"},
        {.text = "#!sderiv 1\nin x\nfoo x\n",
         .line = 3,
         .column = 1,
         .fragment = "a declaration starts with"},
        {.text = "#!sderiv 1\nin\n", .line = 3, .column = 1, .fragment = "expected"},
        {.text = "#!sderiv 1\nmeta body = \"x\"\nin x\nout u = x\n",
         .line = 2,
         .column = 1,
         .fragment = "the hash of the body"},
        {.text = "#!sderiv 1\nmeta source = \"a.py\"\nin x\nout u = x\n",
         .line = 2,
         .column = 1,
         .fragment = "a file and its hash"},
        {.text = "#!sderiv 1\nmeta a = b\n",
         .line = 2,
         .column = 10,
         .fragment = "a string or a whole number"},
        {.text = "#!sderiv 1\ndataset m (kind = \"asagi\", kind = \"asagi\")\n",
         .line = 2,
         .column = 28,
         .fragment = "given twice"},
        {.text = "#!sderiv 1\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
                 "components = "
                 "(\"rho\"), interpolation = \"linear\", boundary = \"clamp\", time = 1.5)\n",
         .line = 2,
         .column = 134,
         .fragment = "a whole number"},
        {.text = "#!sderiv 1\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
                 "components = "
                 "(\"rho\"), interpolation = \"linear\", boundary = \"clamp\", time = 9)\n",
         .line = 2,
         .column = 134,
         .fragment = "at most 6 axes"},
        {.text = "#!sderiv 1\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
                 "components = "
                 "(\"rho\", \"rho\"), interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 9,
         .fragment = "names a component twice"},
        {.text = "#!sderiv 1\ndataset m (kind = \"inline\", components = (\"a\"), knots = ((2, "
                 "1)), values "
                 "= "
                 "((0), (1)), interpolation = \"linear\", boundary = \"clamp\")\n",
         .line = 2,
         .column = 9,
         .fragment = "do not increase strictly"},
        {.text = "#!sderiv 1\nstate f16 s = 0\n",
         .line = 2,
         .column = 7,
         .fragment = "f64, f32 or real"},
        {.text = "#!sderiv 1\nin x\nstate s = 0\nnext s = x\nnext s = x\n",
         .line = 5,
         .column = 6,
         .fragment = "has its next value already"},
        {.text = "#!sderiv 1\nin x\nout u = `sin`(x)\n",
         .line = 3,
         .column = 9,
         .fragment = "an escaped name is no operation"},
        {.text = "#!sderiv 1\nin x\nout u = )\n",
         .line = 3,
         .column = 9,
         .fragment = "expected a value"},
        {.text = "#!sderiv 1\nin x\nout u = x.rho(x)\n",
         .line = 3,
         .column = 9,
         .fragment = "is no dataset"},
        {.text =
             "#!sderiv 1\nin x\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
             "components = (\"rho\"), interpolation = \"linear\", boundary = \"clamp\")\nout u = "
             "m.rho()\n",
         .line = 4,
         .column = 9,
         .fragment = "a sample takes 1 to"},
        {.text =
             "#!sderiv 1\nin x\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
             "components = (\"rho\"), interpolation = \"linear\", boundary = \"clamp\")\nout u = "
             "m(x)\n",
         .line = 4,
         .column = 9,
         .fragment = "is sampled with a component"},
        {.text =
             "#!sderiv 1\nin x\ndataset m (kind = \"asagi\", path = \"a.nc\", variable = \"z\", "
             "components = (\"rho\"), interpolation = \"linear\", boundary = \"clamp\")\nout u = m "
             "+ "
             "x\n",
         .line = 4,
         .column = 9,
         .fragment = "is sampled with a component"},
        {.text = "#!sderiv 2x\n", .line = 1, .column = 10, .fragment = "as a whole number"},
        {.text = "#!sderiv 1\nin x\nout u = 0x1p\n",
         .line = 3,
         .column = 9,
         .fragment = "the exponent of a number has digits"},
    };
    for (const auto& c : cases) {
      CAPTURE(c.text);
      const Failure failure = failureOf(c.text);
      CAPTURE(failure.message);
      CHECK(failure.line == c.line);
      CHECK(failure.column == c.column);
      CHECK(failure.message.find(c.fragment) != std::string::npos);
      CHECK(failure.message.rfind("model.sderiv:" + std::to_string(c.line) + ":", 0) == 0);
    }
  }

  TEST_CASE("meta line: where a construct comes from, kept through the normal form") {
    // the definitions take the names of the normal form, and their positions with them
    const std::string text = "#!sderiv 1\n"
                             "meta line = \"a\", \"model.sderiv\", 2, 5\n"
                             "meta line = \"b\", \"model.sderiv\", 3, 5\n"
                             "meta line = \"b\", \"other.sderiv\", 7, 1\n"
                             "meta line = \"s\", \"model.sderiv\", 1, 7\n"
                             "meta line = \"u\", \"model.sderiv\", 4, 9\n"
                             "in x\n"
                             "state s = 0\n"
                             "def b = x * 2\n"
                             "def a = b + s\n"
                             "next s = a\n"
                             "out u = a\n";
    const Program program = loadCore(text, "");
    REQUIRE(program.sources().size() == 5);
    const std::string printed = printCore(program);
    CAPTURE(printed);
    CHECK(printed == "#!sderiv 1\n"
                     "meta line = \"s\", \"model.sderiv\", 1, 7\n"
                     "meta line = \"t0\", \"model.sderiv\", 3, 5\n"
                     "meta line = \"t0\", \"other.sderiv\", 7, 1\n"
                     "meta line = \"t1\", \"model.sderiv\", 2, 5\n"
                     "meta line = \"u\", \"model.sderiv\", 4, 9\n"
                     "in x\n"
                     "state s = 0\n"
                     "def t0 = x * 2\n"
                     "def t1 = t0 + s\n"
                     "next s = t1\n"
                     "out u = t1\n");
    // the same program, and the normal form prints as itself
    const Program again = loadCore(printed, "");
    CHECK(again.fingerprint() == program.fingerprint());
    CHECK(printCore(again) == printed);
    // the positions of the output: its own, then those of its definition
    REQUIRE(again.sourcesOfOutput(0).size() == 2);
    CHECK(again.sourcesOfOutput(0)[0].text() == "model.sderiv:4:9");
    CHECK(again.sourcesOfOutput(0)[1].text() == "model.sderiv:2:5");
    CHECK(fromText(again.sourcesOfOutput(0)) == " (from model.sderiv:4:9, model.sderiv:2:5)");
    // positions are no part of the program: without them, the same fingerprint
    CHECK(loadCore("#!sderiv 1\nin x\nstate s = 0\ndef b = x * 2\ndef a = b + s\nnext s = a\n"
                   "out u = a\n",
                   "")
              .fingerprint() == program.fingerprint());
    // what a rewrite keeps of the program keeps its positions
    CHECK(definitionsOf(program, "u").find("meta line = \"u\", \"model.sderiv\", 4, 9") !=
          std::string::npos);

    // a position per definition costs no more than the definition: 100000 of them, given twice
    constexpr int Chain = 100000;
    std::string head = "#!sderiv 1\n";
    std::string body = "in x\ndef t0 = x + 1\n";
    for (int i = 0; i < Chain; ++i) {
      for (int twice = 0; twice < 2; ++twice) {
        head += "meta line = \"t" + std::to_string(i) + "\", \"chain.sderiv\", " +
                std::to_string(i + 1) + ", 1\n";
      }
      if (i > 0) {
        body += "def t" + std::to_string(i) + " = t" + std::to_string(i - 1) + " + 1\n";
      }
    }
    body += "out u = t" + std::to_string(Chain - 1) + "\n";
    const Program chain = loadCore(head + body, "");
    CHECK(chain.sources().size() == 2 * static_cast<std::size_t>(Chain));
    const std::string chainPrinted = printCore(chain);
    CHECK(chainPrinted.find("meta line = \"t99999\", \"chain.sderiv\", 100000, 1\n") !=
          std::string::npos);
    // once each
    CHECK(static_cast<std::size_t>(std::count(chainPrinted.begin(), chainPrinted.end(), '\n')) ==
          1 + static_cast<std::size_t>(Chain) + 1 + static_cast<std::size_t>(Chain) + 1);

    // a meta line of another form, or of a name the file does not declare, is an error
    CHECK(failureOf("#!sderiv 1\nmeta line = \"u\", \"m.sderiv\", 1\nin x\nout u = x\n")
              .message.find("names a definition, state or output") != std::string::npos);
    CHECK(failureOf("#!sderiv 1\nmeta line = \"v\", \"m.sderiv\", 1, 1\nin x\nout u = x\n")
              .message.find("which is no definition, state or output") != std::string::npos);
    CHECK(failureOf("#!sderiv 1\nmeta line = \"x\", \"m.sderiv\", 1, 1\nin x\nout u = x\n")
              .message.find("which is no definition, state or output") != std::string::npos);
  }

  TEST_CASE("deep nesting is an error, and long chains take no stack") {
    std::string deep = "#!sderiv 1\nin x\nout u = ";
    for (int i = 0; i < 5000; ++i) {
      deep += "(";
    }
    deep += "x";
    for (int i = 0; i < 5000; ++i) {
      deep += ")";
    }
    CHECK(failureOf(deep + "\n").message.find("nests deeper") != std::string::npos);
    // 256 levels load
    std::string nested = "#!sderiv 1\nin x\nout u = ";
    for (int i = 0; i < 256; ++i) {
      nested += "sqrt(";
    }
    nested += "x";
    for (int i = 0; i < 256; ++i) {
      nested += ")";
    }
    CHECK_NOTHROW(static_cast<void>(loadCore(nested + "\n", "")));

    // a chain of definitions, as deep as it is long, loads and prints
    constexpr int Chain = 100000;
    std::string chain = "#!sderiv 1\nin x\ndef t0 = x + 1\n";
    for (int i = 1; i < Chain; ++i) {
      chain += "def t" + std::to_string(i) + " = t" + std::to_string(i - 1) + " + 1\n";
    }
    chain += "out u = t" + std::to_string(Chain - 1) + "\n";
    const Program program = loadCore(chain, "");
    CHECK(printCore(program) == chain);
  }

  TEST_CASE("the printer refuses what the format cannot express") {
    Program program;
    const MatrixId matrix =
        program.internMatrix("basis", MatrixShape{.rows = 1, .cols = 4, .leadingDimension = 1});
    const BlockId block = program.internBlock("dofs", 4);
    program.addOutput(
        "u", reader::scripting::DataType::F64, program.arena().contract(matrix, block));
    CHECK_THROWS_AS(static_cast<void>(printCore(program)), std::invalid_argument);
  }

  TEST_CASE("checks: in the order given, after the next values, before the outputs") {
    // the material of the specification with its check
    const std::string text = R"(#!sderiv 1
in x, y, z
dataset m (kind = "asagi", path = "vmodel.nc", variable = "data",
           components = ("rho", "mu", "lambda"),
           interpolation = "linear", boundary = "clamp")
state s = 0
def t0 = lt(z, -2000)
def t1 = m.rho(x, y, z)
def t2 = -0.5 * z
def t3 = 2600 + t2
def t4 = select(t0, t1, t3)
def t5 = s + 1
def t6 = le(z, 0)
next s = t5
check t6, "no material above the surface"
check x, "x is \"zero\""
out rho = t4
)";
    const Program program = loadCore(text, "");
    REQUIRE(program.checks().size() == 2);
    CHECK(program.checks()[0].message == "no material above the surface");
    CHECK(program.checks()[1].message == "x is \"zero\"");
    CHECK(printCore(program) == text);
    // a check is part of what the kernel computes
    const Program without = loadCore("#!sderiv 1\nin x\nout u = x\n", "");
    const Program with = loadCore("#!sderiv 1\nin x\ncheck x, \"a\"\nout u = x\n", "");
    CHECK(without.fingerprint() != with.fingerprint());

    // the full language has them as well
    const Program full =
        compileSderivModule("in x\ncheck lt(x, 2), \"x below 2\"\nout def u = x\n");
    REQUIRE(full.checks().size() == 1);
    CHECK(printCore(full).find("def t0 = lt(x, 2)\ncheck t0, \"x below 2\"\n") !=
          std::string::npos);
  }

  TEST_CASE("the interval of the calls: after the datasets, before the states") {
    const std::string text = R"(#!sderiv 1
in v1
dataset m (kind = "asagi", path = "vmodel.nc", variable = "data",
           components = ("rho"),
           interpolation = "linear", boundary = "clamp")
every 0.1
state s = 0
def t0 = s + v1
def t1 = m.rho(v1, v1)
next s = t0
out u = t0
out w = t1
)";
    const Program program = loadCore(text, "");
    CHECK(program.callInterval() == 0.1);
    CHECK(printCore(program) == text);
    sameInFullLanguage(text);
    CHECK_FALSE(loadCore(PeakVelocity, "").callInterval().has_value());
    // programs of other values between their calls are other programs
    std::set<std::uint64_t> fingerprints;
    for (const std::string interval : {"", "every 0.1\n", "every 0.2\n"}) {
      fingerprints.insert(
          loadCore("#!sderiv 1\nin x\n" + interval + "out u = x\n", "").fingerprint());
    }
    CHECK(fingerprints.size() == 3);
    // anywhere among the declarations, and a name everywhere else
    CHECK(loadCore("#!sderiv 1\nin x\nout u = x\nevery 0x1p-3\n", "").callInterval() == 0.125);
    const std::string names = "#!sderiv 1\nin every\nevery 2\nout every = every\n";
    CHECK(printCore(loadCore(names, "")) == names);
    sameInFullLanguage(names);
  }

  TEST_CASE("the full language reads numbers, rcp and lnot as the specification has them") {
    const auto valueOf = [](const std::string& number) {
      const Program program = compileSderivModule("out def u = " + number + "\n");
      return program.arena()[program.roots()[0]].value;
    };
    CHECK(valueOf(".5") == 0.5);
    CHECK(valueOf("2.") == 2.0);
    CHECK(valueOf("0x1.8p+1") == 3.0);
    CHECK(valueOf("1e999") == std::numeric_limits<double>::infinity());
    CHECK(valueOf("1e-999") == 0.0);
    CHECK(std::isinf(valueOf("inf")));
    CHECK(std::isnan(valueOf("nan")));

    const Program program = compileSderivModule("in x\nout def u = rcp(x)\nout def v = lnot(x)\n");
    const auto& arena = program.arena();
    CHECK(arena[program.roots()[0]].fn == Fn::Rcp);
    // eq(x, 0): true where x is false, also for values other than 0 and 1
    CHECK(arena[program.roots()[1]].fn == Fn::Eq);
    const auto values = evaluateAt(program, {{"x", 2.0}});
    CHECK(values[0] == 0.5);
    CHECK(values[1] == 0.0);
    CHECK(evaluateAt(program, {{"x", 0.0}})[1] == 1.0);
  }

  TEST_CASE("the position of a byte: its line, and its column in characters") {
    // two bytes per umlaut, an empty line, and no end of the last line
    const std::string text = "a = b\n\nd\xc3\xa4 = \xc3\xbc\nlast";
    const LineTable lines(text);
    const auto at = [&](std::size_t offset) {
      const CorePosition one = positionOf(text, offset, "f");
      const CorePosition many = lines.positionOf(offset, "f");
      CHECK(one.file == "f");
      CHECK(one.line == many.line);
      CHECK(one.column == many.column);
      return std::pair{many.line, many.column};
    };
    CHECK(at(0) == std::pair{1, 1});
    CHECK(at(4) == std::pair{1, 5});
    // the end of a line belongs to it
    CHECK(at(5) == std::pair{1, 6});
    CHECK(at(6) == std::pair{2, 1});
    CHECK(at(text.find("d\xc3")) == std::pair{3, 1});
    CHECK(at(text.find('=', 8)) == std::pair{3, 4});
    CHECK(at(text.find("last")) == std::pair{4, 1});
    // the end of the text, and beyond it
    CHECK(at(text.size()) == std::pair{4, 5});
    CHECK(at(text.size() + 10) == std::pair{4, 5});
    CHECK(positionOf("", 3, "").line == 1);
  }

  TEST_CASE("an error of the full language names the line and the column") {
    SderivOptions options;
    options.file = "model.sderiv";
    try {
      static_cast<void>(compileSderivModule("def a = 1\nout u = a +\n  * 2\n", options));
      FAIL("the module compiled");
    } catch (const CoreError& error) {
      CHECK(error.where().line == 3);
      CHECK(error.where().column == 3);
      CHECK(std::string(error.what()).rfind("model.sderiv:3:3:", 0) == 0);
    }
    // and a relative grid path is relative to the file
    options.file = "/data/run/model.sderiv";
    const Program program =
        compileSderivModule("in x\n"
                            "dataset m (kind = \"asagi\", path = \"vmodel.nc\", components = "
                            "(\"rho\"), interpolation = \"linear\")\n"
                            "out def u = m.rho(x)\n",
                            options);
    CHECK(program.grids()[0].path == "/data/run/vmodel.nc");
  }

  TEST_CASE("SHA-256 gives the digests of FIPS 180-4") {
    CHECK(sha256("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    CHECK(sha256("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    CHECK(sha256("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
          "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
    CHECK(sha256(std::string(1000000, 'a')) ==
          "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
  }

  TEST_CASE("provenance: a stale source is an error that names the command, the body its hash") {
    const std::string source = "seissol-test-core-source.txt";
    {
      std::ofstream file(source);
      file << "the model, version 1\n";
    }
    const std::string text = "#!sderiv 1\nmeta source = \"" + source +
                             "\", \"sha256:" + sha256("the model, version 1\n") +
                             "\"\nmeta command = \"python -m model -o m.sderiv\"\nin x\nout u "
                             "= x\n";
    CHECK_NOTHROW(static_cast<void>(loadCore(text, "")));
    {
      std::ofstream file(source);
      file << "the model, version 2\n";
    }
    const Failure stale = failureOf(text);
    CHECK(stale.line == 2);
    CHECK(stale.message.find("changed since") != std::string::npos);
    CHECK(stale.message.find("python -m model -o m.sderiv") != std::string::npos);
    std::remove(source.c_str());
    // a source that is not there is no error: a generated file may travel without it
    CHECK_NOTHROW(static_cast<void>(loadCore(text, "")));
    // a hash that is not one is
    CHECK(failureOf("#!sderiv 1\nmeta source = \"a.py\", \"sha256:abc\"\nin x\nout u = x\n")
              .message.find("64 hexadecimal digits") != std::string::npos);

    // the printer records the hash of the body it writes, where the program records one
    Program program = loadCore("#!sderiv 1\nin x\nout u = x * x\n", "");
    program.addMeta(
        MetaEntry{.key = "body",
                  .values = {MetaValue{.text = "sha256:" + std::string(64, '0'), .quoted = true}}});
    const std::string printed = printCore(program);
    const std::string body = "in x\ndef t0 = x * x\nout u = t0\n";
    CHECK(printed == "#!sderiv 1\nmeta body = \"sha256:" + sha256(body) + "\"\n" + body);
    CHECK(printCore(loadCore(printed, "")) == printed);
  }

  TEST_CASE("the evaluation record of a program, written at the first call of its kernel") {
    const std::string directory =
        "seissol-test-records-" + std::to_string(static_cast<long long>(::getpid()));
    setRecordDirectory(directory, {"build = the test"});
    // a program without state, which the sample would advance
    const Program once =
        loadCore("#!sderiv 1\nin v1, v2\nout speed = sqrt(v1 * v1 + v2 * v2)\n", "");
    const auto values = evaluateAt(once, {{"v1", 3.0}, {"v2", 4.0}});
    CHECK(values[0] == 5.0);
    setRecordDirectory("");

    std::array<char, 32> fingerprint{};
    std::snprintf(fingerprint.data(),
                  fingerprint.size(),
                  "%016llx",
                  static_cast<unsigned long long>(once.fingerprint()));
    const std::string path = directory + "/" + fingerprint.data() + "-interpreter-r0.txt";
    std::ifstream file(path);
    REQUIRE(file.good());
    const std::string record((std::istreambuf_iterator<char>(file)),
                             std::istreambuf_iterator<char>());
    CAPTURE(record);
    CHECK(record.find(std::string("fingerprint = ") + fingerprint.data()) != std::string::npos);
    CHECK(record.find("backend = interpreter\n") != std::string::npos);
    CHECK(record.find("build = the test\n") != std::string::npos);
    // the program in the normal form, and the sample in hexadecimal
    CHECK(record.find(printCore(once)) != std::string::npos);
    // the point, its identity -- its index, where the table gives none -- and its values
    CHECK(record.find("point identity v1 v2 speed:interpreter\n0 0 0x1.8p+1 0x1p+2 0x1.4p+2\n") !=
          std::string::npos);
    std::filesystem::remove_all(directory);
  }

  TEST_CASE("the sample of a call: hashes of identities, branches, groups, extremes") {
    const Program program = loadCore("#!sderiv 1\nin x, group\nout u = select(lt(x, 0.5), x, 2 * "
                                     "x)\nout g = group * 1\n",
                                     "");
    constexpr std::size_t Points = 10000;
    // the points of a run, in some order: their identity, x and group
    const auto sampleOf = [&](bool reversed) {
      std::vector<double> x(Points);
      std::vector<double> group(Points);
      std::vector<std::uint64_t> identity(Points);
      for (std::size_t i = 0; i < Points; ++i) {
        const std::size_t point = reversed ? Points - 1 - i : i;
        identity[i] = 1000003ULL * point + 7;
        x[i] = std::fmod(0.6180339887 * static_cast<double>(point), 1.0);
        group[i] = static_cast<double>(point % 5);
      }
      std::vector<double> u(Points);
      std::vector<double> g(Points);
      reader::scripting::DataTable table(Points);
      table.bindViewConst<double>("x", reader::scripting::Direction::In, x.data());
      table.bindViewConst<double>("group", reader::scripting::Direction::In, group.data());
      table.bindView<double>("u", reader::scripting::Direction::Out, u.data());
      table.bindView<double>("g", reader::scripting::Direction::Out, g.data());
      table.setIdentity([&identity](std::size_t p) { return identity[p]; });
      auto binding = Binding::bind(program, table);
      reader::datafield::GridStore store;
      BackendOptions options;
      options.quiet = true;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      kernel->run(table);
      auto comparison = compareWithInterpreter(program, binding, store, &table, nullptr);
      REQUIRE(comparison.has_value());
      return *comparison;
    };
    const BackendComparison forward = sampleOf(false);
    CHECK(forward.compared == 4096);
    CHECK(forward.deviating == 0);
    const std::set<std::uint64_t> chosen(forward.identities.begin(), forward.identities.end());
    // the 64 smallest hashes of all points
    std::vector<std::pair<std::uint64_t, std::uint64_t>> hashes;
    for (std::size_t point = 0; point < Points; ++point) {
      const std::uint64_t identity = 1000003ULL * point + 7;
      hashes.emplace_back(splitMix64(identity), identity);
    }
    std::sort(hashes.begin(), hashes.end());
    for (std::size_t i = 0; i < 64; ++i) {
      CHECK(chosen.count(hashes[i].second) == 1);
    }
    // both branches of the select, every group twice
    const std::size_t n = forward.points.size();
    bool below = false;
    bool above = false;
    std::map<double, int> groups;
    for (std::size_t k = 0; k < n; ++k) {
      below = below || forward.inputs[k] < 0.5;
      above = above || forward.inputs[k] >= 0.5;
      ++groups[forward.inputs[n + k]];
    }
    CHECK(below);
    CHECK(above);
    REQUIRE(groups.size() == 5);
    for (const auto& [value, count] : groups) {
      CAPTURE(value);
      CHECK(count >= 2);
    }
    // whatever the order of the points: the same sample
    const BackendComparison backward = sampleOf(true);
    const std::set<std::uint64_t> again(backward.identities.begin(), backward.identities.end());
    CHECK(again == chosen);
  }

  TEST_CASE("a percentile of any number of values reads and prints as written") {
    const std::string text = "#!sderiv 1\n"
                             "in p, a, b\n"
                             "def t0 = percentile(p, a, b, -0)\n"
                             "def t1 = percentile(50, a)\n"
                             "out u = t0\n"
                             "out v = t1\n";
    const Program program = loadCore(text, "");
    CHECK(printCore(program) == text);
    const Node& node = program.arena()[program.roots()[0]];
    REQUIRE(node.kind == Kind::Percentile);
    CHECK(node.argCount == 3);
    CHECK(program.canonicalForm().find("=percentile ") != std::string::npos);
    // the order of the values is part of the program
    const Program swapped = loadCore("#!sderiv 1\nin p, a, b\nout u = percentile(p, b, a)\n", "");
    const Program same = loadCore("#!sderiv 1\nin p, a, b\nout u = percentile(p, a, b)\n", "");
    CHECK(swapped.fingerprint() != same.fingerprint());
  }

  TEST_CASE("a module in the core format reads through the sderiv entry point") {
    SderivOptions options;
    options.file = "/data/model.sderiv";
    const Program program = compileSderivModule(PeakVelocity, options);
    REQUIRE(program.outputs().size() == 1);
    CHECK(program.outputs()[0].name == "pgv");
    REQUIRE(program.state().size() == 1);
    CHECK(program.inputs().size() == 3);
  }

  TEST_CASE("every core file is, without its header, a module of the full language") {
    // the examples of the specification, and the golden files of the conformance tests
    sameInFullLanguage(Material, "/data/run/material.sderiv");
    sameInFullLanguage(PeakVelocity);
    const auto golden =
        std::filesystem::path(unit_test::TestSetup::SourcePath) / "Expr" / "Conformance";
    std::size_t files = 0;
    for (const auto& entry : std::filesystem::directory_iterator(golden)) {
      if (entry.path().extension() == ".sderiv") {
        std::ifstream stream(entry.path());
        sameInFullLanguage(std::string(std::istreambuf_iterator<char>(stream), {}),
                           entry.path().string());
        ++files;
      }
    }
    CHECK(files >= 6);
    // names the full language has otherwise, or reserves: constants, functions, conversions,
    // `material`, words in backquotes; an input nothing reads, the inputs in another order than
    // read; states of their own type and their next values; outputs of the names of inputs; a
    // check, a percentile, numbers of every spelling; and where they come from
    sameInFullLanguage(R"(#!sderiv 1
meta generator = "test"
in z, g, pi, max, material, f64, `if`, `type`, `for`, `x y`, unused
state sum = 1
state f32 `let` = -2
def t0 = max(max, g) + pi * f64 + `if` - `type` / `for`
def len = `x y` + material
next sum = sum + t0
next `let` = `let` * 2
out max = t0 + len
out g = sum
out `then` = real(f64(z)) + real(`let`)
check le(z, 0), "below the surface"
out p = percentile(50, z, g, pi)
out h = 0x1.8p+1 + inf - nan * 2. + .5 + 1e-3 - -2.5
)");
  }

  TEST_CASE("the full language reads the declarations of the core format") {
    reader::datafield::GridStore store;
    // a module that declares its inputs has those, in their order, and no others
    const Program declared = compileSderivModule("in b, a, unused\nout u = a - b\n");
    REQUIRE(declared.inputs().size() == 3);
    CHECK(declared.inputs()[0].name == "b");
    CHECK(declared.inputs()[2].name == "unused");
    CHECK(interpretValues(declared, store, {1.0, 3.0, 0.0}, 1) == std::vector<double>{2.0});
    const auto errorOf = [](const std::string& source) {
      try {
        static_cast<void>(compileSderivModule(source));
      } catch (const SderivError& error) {
        return std::string(error.what());
      }
      return std::string();
    };
    CHECK(errorOf("in x\nout u = x + y\n").find("`y` is not declared") != std::string::npos);
    CHECK(errorOf("in x, x\nout u = x\n").find("declared twice") != std::string::npos);
    CHECK(errorOf("in x\ndef x = 1\nout u = x\n").find("`x` is an input and a definition") !=
          std::string::npos);
    CHECK(errorOf("in s\nstate s = 0\nnext s = 1\nout u = s\n").find("an input and a state") !=
          std::string::npos);
    // an input the module declares is the input, not the constant of its name
    CHECK(interpretValues(compileSderivModule("in g\nout u = 2 * g\n"), store, {3.0}, 1) ==
          std::vector<double>{6.0});
    // next: the next value of a state, and of nothing else
    const Program counter = compileSderivModule("state n = 0\nnext n = n + 1\nout u = n\n");
    REQUIRE(counter.state().size() == 1);
    CHECK(counter.fingerprint() ==
          compileSderivModule("state n = 0\nnext n = n + 1\nout def u = n\n").fingerprint());
    CHECK(errorOf("next n = 1\nout u = 1\n").find("`next` gives the next value of a state") !=
          std::string::npos);
    CHECK(errorOf("state n = 0\nnext n = 1\nnext n = 2\nout u = n\n").find("is given twice") !=
          std::string::npos);
    // a definition `pi` of the module leaves the constant to the library, which reads it
    const std::string am = "in x\nimport stress\n"
                           "out stress.str_dip_slip_am({mu_d = 0.2, mu_s = 0.6, "
                           "strike = x, dip = 60, s_zz = -1e8, cohesion = 0, R = 0.7, "
                           "DipSlipFaulting = 0, s2ratio = 0.5})\n";
    CHECK(compileSderivModule("def pi = 2 * x\n" + am).fingerprint() ==
          compileSderivModule(am).fingerprint());
    // an output of `out v = e` is no definition: its name reads the input
    CHECK(interpretValues(compileSderivModule("in rho\nout rho = 1.1 * rho\n"), store, {2.0}, 1) ==
          std::vector<double>{1.1 * 2.0});
    // meta before the declarations, and a meta line that names what the module has
    const Program meta = compileSderivModule(
        "meta generator = \"test\", 1\nmeta line = \"u\", \"a.yaml\", 3, 4\nin x\nout u = x\n");
    REQUIRE(meta.meta().size() == 1);
    CHECK(meta.meta()[0].values[1].text == "1");
    REQUIRE(meta.sources().size() == 1);
    CHECK(meta.sources()[0].position == SourcePosition{"a.yaml", 3, 4});
    CHECK(errorOf("out u = 1\nmeta generator = \"test\"\n").find("meta lines come before") !=
          std::string::npos);
    CHECK(errorOf("meta line = \"v\", \"a.yaml\", 3, 4\nout u = 1\n").find("no definition") !=
          std::string::npos);
    // `meta`, `next` and `in` are words of the full language, which backquotes make names
    CHECK(!errorOf("def next = 1\nout u = next\n").empty());
    CHECK(interpretValues(compileSderivModule("in `in`, `meta`\nout `next` = `in` - `meta`\n"),
                          store,
                          {5.0, 2.0},
                          1) == std::vector<double>{3.0});
    // and the words of the full language are reserved in the core format, which escapes them
    CHECK(failureOf("#!sderiv 1\nin type\nout u = type\n").message.find("reserved word") !=
          std::string::npos);
    CHECK(failureOf("#!sderiv 1\nin x\nlet u = x\n").message.find("a declaration starts with") !=
          std::string::npos);
    Program words;
    words.addInput("type", reader::scripting::DataType::F64);
    words.addInput("for", reader::scripting::DataType::F64);
    words.addOutput(
        "u",
        reader::scripting::DataType::F64,
        words.arena().pw(Fn::Add, words.arena().field("type"), words.arena().field("for")));
    const std::string printed = printCore(words);
    CHECK(printed.find("in `type`, `for`") != std::string::npos);
    sameInFullLanguage(printed);
  }
}

} // namespace seissol::unit_test
