// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The proofs of the checks of a program (Expr/Proofs.h): a check that is proven holds at every
// point that passes those before it, whatever backend computes it, and one that fails does so at
// the point that is named. What is left open says why.

#include <doctest.h>

#include "Expr/Bounds.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Proofs.h"
#include "Expr/SderivFrontend.h"
#include "Expr/Types.h"
#include "Machine.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <random>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr::test::proofs {

constexpr double Inf = std::numeric_limits<double>::infinity();

/// A program of the full language on the inputs x, y, z and group, dt, and v, of which nothing is
/// known.
inline Program translated(const std::string& body, ComputeType type = ComputeType::F64) {
  SderivOptions options;
  options.file = "script.sderiv";
  Program program = compileSderivModule("in x, y, z, group, v, dt\n" + body, options);
  program.setComputeType(type);
  return program;
}

/// x and y from -1e5 to 1e5, z from -20000 to 0, the groups 1, 2 and 3.
inline Domain mesh() {
  Domain domain;
  domain.inputs = {{"x", {Interval::number(-1e5, 1e5)}},
                   {"y", {Interval::number(-1e5, 1e5)}},
                   {"z", {Interval::number(-20000.0, 0.0)}},
                   {"group", {Interval::of(1.0), Interval::of(2.0), Interval::of(3.0)}},
                   {"dt", {Interval::number(0.0, 0.01)}}};
  return domain;
}

/// What is known of the checks of `body` on `domain`: per check `proven`, `fails at x = 1`,
/// `fails everywhere at x = 1` or `open: ` and why, one per line.
inline std::string verdicts(const std::string& body,
                            const Domain& domain = mesh(),
                            const ProofOptions& options = {},
                            ComputeType type = ComputeType::F64) {
  const Proofs proofs = prove(translated(body, type), domain, options);
  std::string text;
  for (const Proof& proof : proofs.checks) {
    text += text.empty() ? "" : "\n";
    switch (proof.verdict) {
    case Verdict::Proven:
      text += "proven";
      break;
    case Verdict::Fails:
      text += std::string("fails") + (proof.everywhere ? " everywhere" : "") +
              (proof.point.empty() ? "" : " at " + pointText(proof.point));
      break;
    case Verdict::Open:
      text += "open: " + proof.reason;
      break;
    }
  }
  return text;
}

/// The verdict of the check that `condition` holds.
inline std::string verdict(const std::string& condition,
                           const Domain& domain = mesh(),
                           ComputeType type = ComputeType::F64) {
  return verdicts("check " + condition + ", \"it holds\"\nout a = x\n", domain, {}, type);
}

TEST_SUITE("expr proofs") {
  TEST_CASE("a check is proven, fails at a point, or is open for a reason") {
    // a density that grows downwards and one that falls
    CHECK(verdict("2760 - 0.3 * z > 0") == "proven");
    CHECK(verdict("2760 + 0.3 * z > 0") == "fails at z = -10000");
    Domain shallow = mesh();
    shallow.inputs["z"] = {Interval::number(-5000.0, 0.0)};
    CHECK(verdict("2760 + 0.3 * z > 0", shallow) == "proven");

    // a singularity in the domain, and beyond it
    CHECK(verdict("3000 / (x - 15000) < 1e9").substr(0, 21) == "fails at x = 15000.00");
    Domain left = mesh();
    left.inputs["x"] = {Interval::number(-1e5, 14000.0)};
    CHECK(verdict("abs(3000 / (x - 15000)) <= 3", left) == "proven");

    // of an input that the domain does not have, nothing is known
    CHECK(verdict("v < 5") == "open: `v` may have any value (from script.sderiv:2:9)");
    CHECK(verdict("x + v < 5") == "open: `v` may have any value (from script.sderiv:2:13)");
    CHECK(verdict("v * 0 == 0") == "open: `v` may have any value (from script.sderiv:2:13)");
    // but some conditions hold for any value, or for none
    CHECK(verdict("max(v, 1) >= 1") == "proven");
    CHECK(verdict("v >= 0 or v < 0 or v != v") == "proven");
    CHECK(verdict("min(v, 1) > 2") == "fails everywhere");

    CHECK(verdict("x < 2e5") == "proven");
    CHECK(verdict("x > 2e5") == "fails everywhere at x = 0");
    CHECK(verdict("x + y < 1e5") == "fails at x = 100000, y = 100000");
    // the condition is true where it is not zero
    CHECK(verdict("x * x + 1") == "proven");
    CHECK(verdict("x") == "fails at x = 0");
  }

  TEST_CASE("the verdict is one of the arithmetic, in the type of the program") {
    Domain domain = mesh();
    domain.inputs["x"] = {Interval::number(0.0, 1.0)};
    // no rounding makes more than one of it
    CHECK(verdict("1 - x * x >= 0", domain) == "proven");
    CHECK(verdict("1 - x * x >= 0", domain, ComputeType::F32) == "proven");
    CHECK(verdict("x / 3 * 3 <= 1", domain) == "proven");
    // an exponential that is beyond the range of one type only
    CHECK(verdict("exp(100 * x) < inf", domain) == "proven");
    CHECK(verdict("exp(100 * x) < inf", domain, ComputeType::F32) == "fails at x = 1");
    // the rim of a circle, with and without it: r * r / 16e6 is one at the radius 4000
    const std::string rim =
        "def r = sqrt((x + 8000)**2 + (z + 10000)**2)\ndef square(x) = x * x\n"
        "check (if r < 4000 then 1 / (1 - square(r / 4000)) else 0) < inf, \"without\"\n"
        "check (if r <= 4000 then 1 / (1 - square(r / 4000)) else 0) < inf, \"with\"\nout a = r\n";
    for (const ComputeType type : {ComputeType::F64, ComputeType::F32}) {
      CHECK(verdicts(rim, mesh(), {}, type) == "proven\nfails at x = -12000, z = -10000");
    }
    // a square is a product; any other power is computed by a library, and may be one of less than
    // one
    CHECK(verdict("(if x < 1 then 1 / (1 - x**2) else 0) < inf", domain) == "proven");
    CHECK(verdict("(if x < 1 then 1 / (1 - x**4) else 0) < inf", domain).substr(0, 40) ==
          "open: `1 - x**4` may be 0 in `1 / (1 - x");
  }

  TEST_CASE("what is open for the whole domain is proven in cases") {
    // the values of a group go together
    const std::string groups =
        "def vp = if group == 1 then 6000 else if group == 2 then 3000 else 800\n"
        "def vs = if group == 1 then 3500 else if group == 2 then 1700 else 400\n";
    CHECK(verdicts(groups + "check vp * vp - 2 * vs * vs > 0, \"lambda\"\nout a = vp\n") ==
          "proven");
    CHECK(verdicts(groups + "check vp - 2 * vs > 0, \"lambda\"\nout a = vp\n") ==
          "fails at group = 2");
    // so do those at a depth: at the constants of comparisons, and at the knots of a table
    CHECK(verdicts("def rho = if z > -1000 then 2000 + z else if z > -5000 then z + 6000 else 1\n"
                   "check rho > 0, \"rho\"\nout a = rho\n") == "proven");
    const std::string layers =
        "dataset layers (kind = \"inline\", components = (\"slope\", \"intercept\"),\n"
        "                knots = ((-20000, -10000, -5000, 0)),\n"
        "                values = ((0, 3000), (-0.01, 2800), (-0.2, 900), (-1, -3000)),\n"
        "                interpolation = \"next\", boundary = \"clamp\")\n";
    // -3000 - z from -5000 to 0 is -3000 to 2000
    CHECK(verdicts(layers + "check layers.intercept(z) + layers.slope(z) * z > -3100, \"rho\"\n"
                            "out a = x\n") == "proven");
    CHECK(verdicts(layers + "check layers.intercept(z) + layers.slope(z) * z > 0, \"rho\"\n"
                            "out a = x\n")
              .substr(0, 9) == "fails at ");
    // at the constant of two selects, whose operands go together
    CHECK(verdicts("def a = if z > -3333 then 1 else 2\ndef b = if z > -3333 then 0.5 else 1.5\n"
                   "check exp(a) - exp(b) > 0.5, \"together\"\nout a = a\n") == "proven");
    // at a knot that no halving meets, where a jump of the one column is one of the other, too
    const std::string jump =
        "dataset jump (kind = \"inline\", components = (\"slope\", \"intercept\"),\n"
        "              knots = ((-20000, -12345, 0)),\n"
        "              values = ((0, 3000), (0, 3000), (-1, 1000)),\n"
        "              interpolation = \"next\", boundary = \"clamp\")\n";
    CHECK(verdicts(jump + "check jump.intercept(z) - jump.slope(z) * 1500 > 2400, \"rho\"\n"
                          "out a = x\n") == "proven");
    // between the values of an input, of which a function takes no notice
    Domain odd = mesh();
    odd.inputs["group"] = {Interval::of(1.0), Interval::of(3.0), Interval::of(5.0)};
    CHECK(verdict("cos(3.14159 * group) < 0", odd) == "proven");
    // what it takes for a condition to fail leaves no point, though it is open as it stands
    CHECK(verdict("not (x + y < 10 and x > 5 and y > 5)") == "proven");
    // (no number of binary32 is a tenth; an input is one of binary64)
    CHECK(verdict("f64(2 * x) != 0.1", mesh(), ComputeType::F32) == "proven");
    CHECK(verdict("f64(x) != 0.1", mesh(), ComputeType::F32) == "fails at x = 0.1");
    // a value that is used twice
    CHECK(verdict("x * x - x >= -0.25001") == "proven");
    CHECK(verdict("x * x - x >= -0.24999").substr(0, 13) == "fails at x = ");
    CHECK(verdict("sin(x) < 0.99").substr(0, 13) == "fails at x = ");
  }

  TEST_CASE("no case is left out of a proof") {
    // a root of a negative number only around x = 3, where no point is tried
    Domain domain = mesh();
    domain.inputs["x"] = {Interval::number(0.0, 10.0)};
    const std::string root = "def s = sqrt(abs(x - 2.99713) - 0.0001)\n";
    CHECK(
        verdicts(root + "check s <= 1 or s > 1, \"a number\"\nout a = x\n", domain).substr(0, 5) ==
        "open:");
    // a case that is open, after the points of the whole domain held
    ProofOptions options;
    options.checkBudget = 3000;
    CHECK(verdicts("check x * x - x + y * y - y + z * z - z >= -0.7501, \"it holds\"\n"
                   "out a = x\n",
                   mesh(),
                   options) == "open: it is not decided after 3000 operations");
    // a point of a case fails only for some values of the input of which nothing is known
    domain.inputs["x"] = {Interval::number(0.0, 7.0)};
    const std::string some = verdicts("check v == v, \"a number\"\n"
                                      "check v < 3 or sin(x) + 0.001 * x < 0.9, \"it holds\"\n"
                                      "out a = x\n",
                                      domain);
    CHECK(some.substr(some.find('\n') + 1, 5) == "open:");
    // but this one for all of them
    CHECK(verdicts("check v == v, \"a number\"\n"
                   "check sin(x) + 0.001 * x < 0.9 or v * 0 == 1, \"it holds\"\nout a = x\n",
                   domain)
              .find("fails at x = ") != std::string::npos);
  }

  TEST_CASE("a point is computed as it is written where the intervals leave it open") {
    // they do not know the sign of a zero; and a number is a condition, a negative one, too
    Domain domain = mesh();
    domain.inputs["x"] = {Interval::number(-1.0, 1.0)};
    domain.inputs["y"] = {Interval::number(-2.0, -1.0)};
    CHECK(verdict("1 / x < 5", domain).substr(0, 9) == "fails at ");
    CHECK(verdict("(if y then 1 / x else 0) < inf", domain) == "fails at x = 0, y = -1.5");
  }

  TEST_CASE("the conditions a check combines are not taken for cases") {
    // `mu >= 0` is what is to be shown: its two sides are no cases
    const std::string layer =
        "def mu = if z > -10000 then 1000 + 0.5 * z + 6000 else 40000 + 1.5 * z\n";
    CHECK(verdicts(layer + "check mu >= 0 and mu < 40000, \"mu\"\nout a = mu\n") == "proven");
    CHECK(verdicts(layer + "check not (mu < 0 or mu > 40000), \"mu\"\nout a = mu\n") == "proven");
    CHECK(verdicts(layer + "check mu > 10000 or z > -13000, \"mu\"\nout a = mu\n").substr(0, 9) ==
          "fails at ");
    CHECK(verdicts(layer + "check mu > 7000 or z < 0, \"mu\"\nout a = mu\n") == "fails at z = 0");
    // of a modulus that is a parabola, 1000 at least, which its intervals do not say
    const std::string parabola = "def mu = 6000 + z + 0.00005 * z * z\n";
    for (const char* const condition : {"mu >= 0",
                                        "(mu >= 0 and mu <= 10000) and x < 2e5",
                                        "x < 2e5 and (mu >= 0 and mu <= 10000)",
                                        "not ((mu < 0 or mu > 10000) or x > 2e5)",
                                        "not (x > 2e5 or (mu < 0 or mu > 10000))"}) {
      CAPTURE(condition);
      CHECK(verdicts(parabola + "check " + condition + ", \"mu\"\nout a = mu\n") == "proven");
    }
  }

  TEST_CASE("a proof uses the checks before it, and neither itself nor those after it") {
    const std::string positive = "check x > 0, \"x\"\n";
    const std::string root = "check log(x) < 1e9, \"log\"\n";
    CHECK(verdicts(positive + root + "out a = x\n") == "fails at x = 0\nproven");
    const std::string other = verdicts(root + positive + "out a = x\n");
    CHECK(other.substr(0, 13) == "fails at x = ");
    CHECK(other.substr(other.find('\n') + 1) == "fails at x = 0");
    CHECK(verdicts(positive + positive + "out a = x\n") == "fails at x = 0\nproven");
    // where the first is never met, the second is not reached
    CHECK(verdicts("check x > 2e5, \"x\"\ncheck x < 0, \"never\"\ncheck y < 0, \"nor this\"\n"
                   "out a = x\n") == "fails everywhere at x = 0\nproven\nproven");
    // of an input of which nothing is known, the check before says something
    CHECK(verdicts("check abs(v) < 10, \"v\"\ncheck v * v < 101, \"square\"\nout a = x\n") ==
          "open: `v` may have any value (from script.sderiv:2:14)\nproven");
  }

  TEST_CASE("a check before that gives no range is looked at in every case and at every point") {
    // the points of group 3 fail one check, the first, and say nothing of the other
    const std::string density =
        "def rho = if group == 1 then 2600 else if group == 2 then 2700 else 0\n";
    const std::string known = "check group == 1 or group == 2, \"a group with a density\"\n";
    const std::string dense = "check rho > 0, \"dense\"\n";
    CHECK(verdicts(density + known + dense + "out a = rho\n") == "fails at group = 3\nproven");
    CHECK(verdicts(density + dense + known + "out a = rho\n") == "fails at group = 3\nproven");
    ProofOptions options;
    options.outputCases = 20;
    const Proofs proofs = prove(translated(density + known + "out a = rho\n"), mesh(), options);
    CHECK(proofs.outputs[0] == Interval::number(2600.0, 2700.0));

    // two ranges of a coordinate: the second check holds at both, or fails in one of them
    const std::string outside = "check x < 0 or x > 10, \"outside\"\n";
    const auto second = [&](const std::string& condition) {
      const std::string both =
          verdicts(outside + "check " + condition + ", \"second\"\nout a = x\n");
      return both.substr(both.find('\n') + 1);
    };
    CHECK(second("abs(x - 5) > 4") == "proven");
    CHECK(second("abs(3 / (x - 5)) < 1") == "proven");
    const std::string near = second("abs(x - 5) > 6");
    REQUIRE(near.substr(0, 13) == "fails at x = ");
    const double at = std::stod(near.substr(13));
    CHECK((at < 0.0 || at > 10.0));
    CHECK(std::abs(at - 5.0) <= 6.0);
    // also where the first points to be tried fail the one before
    CHECK(verdicts("check x < -2 or x > 2, \"outside\"\ncheck abs(x * x - x) > 0.5, \"second\"\n"
                   "out a = x\n") == "fails at x = 0\nproven");
    // one that is open, and one whose condition is a number
    CHECK(verdicts("check v < 2 or x < 0 or x > 10, \"outside\"\n"
                   "check v < 2 or abs(x - 5) > 4, \"second\"\nout a = x\n") ==
          "open: `v` may have any value (from script.sderiv:2:22)\nproven");
    CHECK(verdicts("check group * group - 4, \"no group 2\"\ncheck group != 2, \"second\"\n"
                   "out a = x\n") == "fails at group = 2\nproven");

    // whether a point gets to the second check may depend on what is not known
    CHECK(verdicts("check v < 5 or x > 0, \"either\"\ncheck x > 0, \"x\"\nout a = x\n") ==
          "open: `v` may have any value (from script.sderiv:2:13)\nfails at x = 0");
  }

  TEST_CASE("the states are those a run may have") {
    const std::string counter =
        "state count = 0\nnext count = if count < 9 then count + 1 else 0\nout a = count\n";
    CHECK(verdicts(counter + "check count <= 10, \"count\"\n") == "proven");
    const std::string window =
        "state w = [0 for k in range(20)]\n"
        "next w = [if k == 0 then x else w[k - 1] for k in range(20)]\nout a = w[19]\n";
    CHECK(verdicts(window + "check abs(w[19]) <= 1e5, \"window\"\n") == "proven");
    Domain foreign = mesh();
    foreign.statesFromElsewhere = true;
    CHECK(verdicts(window + "check abs(w[19]) <= 1e5, \"window\"\n", foreign) ==
          "open: `w[19]` may have any value (from script.sderiv:5:18)");
    // a sum that would grow without an end, but for the check at the calls before
    const std::string sum = "state total = 0\nnext total = total + dt\nout a = total\n";
    CHECK(verdicts(sum + "check total <= 5, \"total\"\n").substr(0, 5) == "open:");
    CHECK(
        verdicts(sum + "check total <= 5, \"total\"\ncheck total < 5.1, \"more\"\n").substr(0, 5) ==
        "open:");
    const Proofs proofs =
        prove(translated(sum + "check total <= 5, \"total\"\n"), mesh(), ProofOptions{});
    REQUIRE(proofs.states.size() == 1);
    CHECK(proofs.states[0].lo == 0.0);
    CHECK(proofs.states[0].hi == doctest::Approx(5.01));
  }

  TEST_CASE("a proof ends with its budget, and is open then") {
    ProofOptions options;
    options.checkBudget = 200;
    const std::string body = "check x * x - x + y * y - y + z * z - z >= -0.7501, \"it holds\"\n"
                             "out a = x\n";
    CHECK(verdicts(body, mesh(), options) == "open: it is not decided after 200 operations");
    const Proofs proofs = prove(translated(body), mesh(), options);
    CHECK(proofs.operations < 1000);
    options.checkBudget = 0;
    CHECK(verdicts(body, mesh(), options).substr(0, 5) == "open:");
    CHECK(verdicts("check x < 2e5, \"it holds\"\nout a = x\n", mesh(), options) == "proven");
  }

  TEST_CASE("the values of an output are those of its cases, if there are to be any") {
    const std::string body = "def rho = if z > -10000 then 2700 - 0.1 * z else 3000 - 0.07 * z\n"
                             "out rho = rho\nout square = x * x - x\nout two = group\n"
                             "out undefined = if x > 0 then sqrt(x) else sqrt(-x)\n"
                             "check x > -1000, \"x\"\n";
    const Program program = translated(body);
    ProofOptions options;
    const Proofs whole = prove(program, mesh(), options);
    REQUIRE(whole.outputs.size() == 4);
    CHECK(whole.outputs[1].lo < -50000.0);
    options.outputCases = 100;
    const Proofs cases = prove(program, mesh(), options);
    CHECK(cases.outputs[0].lo == doctest::Approx(2700.0));
    CHECK(cases.outputs[0].hi == doctest::Approx(4400.0));
    CHECK(cases.outputs[1].lo <= -0.25);
    CHECK(cases.outputs[1].lo > -100.0);
    CHECK(cases.outputs[1].hi == doctest::Approx(1e10).epsilon(1e-3));
    CHECK(cases.outputs[2] == Interval::number(1.0, 3.0));
    CHECK_FALSE(cases.outputs[3].nan);
    for (std::size_t o = 0; o < cases.outputs.size(); ++o) {
      CHECK(hull(whole.outputs[o], cases.outputs[o]) == whole.outputs[o]);
    }
  }

  TEST_CASE("the checks that are proven are left out of the program") {
    const Program program =
        translated("check x < 2e5, \"proven\"\ncheck v < 5, \"open\"\n"
                   "check z + dt < 0.001, \"fails\"\ncheck y < 2e5, \"proven, too\"\nout a = x\n");
    const Proofs proofs = prove(program, mesh());
    CHECK(proofs.count(Verdict::Proven) == 2);
    CHECK(proofs.count(Verdict::Open) == 1);
    CHECK(proofs.count(Verdict::Fails) == 1);
    const Program rest = withoutProven(program, proofs);
    REQUIRE(rest.checks().size() == 2);
    CHECK(rest.checks()[0].message == "open");
    CHECK(rest.checks()[1].message == "fails");
    CHECK(rest.checks()[1].root == program.checks()[2].root);
    CHECK(rest.roots() == program.roots());
    // the inputs stay, also one that only a proven check reads
    CHECK(rest.inputs().size() == program.inputs().size());
    CHECK(rest.sourcesOfNode(rest.checks()[1].root).size() ==
          program.sourcesOfNode(program.checks()[2].root).size());
    // none is left where all are proven
    const Program all = translated("check x < 2e5, \"proven\"\nout a = x\n");
    CHECK(withoutProven(all, prove(all, mesh())).checks().empty());
  }

  TEST_CASE("the point of a check that fails has the names a consumer gave the inputs") {
    Program program = translated("out a = x\n");
    Arena& arena = program.arena();
    program.addCheck(
        arena.pw(Fn::Lt, arena.field("z"), arena.konst(-1.0)), "deep", {{"z", "the depth"}});
    const Proofs proofs = prove(program, mesh());
    REQUIRE(proofs.checks.size() == 1);
    REQUIRE(proofs.checks[0].verdict == Verdict::Fails);
    CHECK(pointText(proofs.checks[0].point) == "the depth = 0");
  }

  TEST_CASE("the text of a point and of an expression") {
    CHECK(pointText({}).empty());
    CHECK(pointText({{"x", 15000.0}, {"y", -2.5}, {"group", 3.0}, {"z", 1e300}, {"t", 0.1}}) ==
          "x = 15000, y = -2.5, group = 3, z = 1e+300, t = 0.1");
    CHECK(pointText({{"a", Inf}, {"b", -Inf}, {"c", std::nan("")}}) ==
          "a = inf, b = -inf, c = NaN");

    // it is the language's own, so it reads back as the same expression
    const std::vector<std::string> expressions{
        "x + y - z",
        "x - (y - z)",
        "x - (y + z)",
        "x * (y + z)",
        "x / (y * z)",
        "x / y * z",
        "-x + y",
        "-(x + y)",
        "x * -y",
        "x**2 + y**-2",
        "(x + 1)**y**z",
        "(x**y)**z",
        "(-x)**2",
        "abs(x) + max(x, y) - atan2(y, x)",
        "if x > 0 then x else -x",
        "(if x > 0 then x else -x) + 1",
        "if x > 0 then if y > 0 then 1 else 2 else 3",
        "x < y and y <= z",
        "x < y and (y <= z or z == 1)",
        "x < y and y <= z or z == 1",
        "not x < y",
        "not (x < y and y < z)",
        "x != y",
        "(x < y) + 1",
        "f32(x) + 1",
        "if x < y or y < z then 1 else 0.25",
        "percentile(50, x, y, z)",
    };
    for (const std::string& expression : expressions) {
      CAPTURE(expression);
      const Program program = translated("out a = " + expression + "\n");
      const std::string text = expressionText(program, program.roots()[0], 1000);
      CAPTURE(text);
      const Program again = translated("out a = " + text + "\n");
      CHECK(expressionText(again, again.roots()[0], 1000) == text);
      CHECK(again.canonicalForm() == program.canonicalForm());
    }
    const Program program = translated("out a = sqrt((x + 1) * (x + 1) + (y + 2) * (y + 2)) / 3\n");
    CHECK(expressionText(program, program.roots()[0], 47) ==
          "sqrt((x + 1) * (x + 1) + (y + 2) * (y + 2)) / 3");
    CHECK(expressionText(program, program.roots()[0], 46) == "sqrt(... * ... + ... * ...) / 3");
    CHECK(expressionText(program, program.roots()[0], 1) == "... / 3");
    // a sample by the name of its dataset
    const Program sampled = translated(
        "dataset profile (kind = \"table\", path = \"layers.csv\", coordinates = (\"depth\"),\n"
        "                 components = (\"rho\", \"vs\"), interpolation = \"linear\")\n"
        "out a = profile.vs(-z) + 1\n");
    CHECK(expressionText(sampled, sampled.roots()[0]) == "profile.vs(-z) + 1");
  }

  TEST_CASE("how many checks have each verdict") {
    CHECK(verdictsText(0, 0, 0).empty());
    CHECK(verdictsText(1, 0, 0) == "1 holds");
    CHECK(verdictsText(2, 1, 1) == "2 hold, 1 is open, 1 fails");
    CHECK(verdictsText(0, 2, 3) == "2 are open, 3 fail");
  }

  TEST_CASE("the origins of a program with its types are the nodes it was made of") {
    const Program program = translated("def a = f64(x) + 1\ndef b = f32(a) * f32(y)\n"
                                       "out c = f64(b) + f64(z)\nout d = x * 2\n");
    std::vector<NodeId> origins;
    const Program own = typed(program, &origins);
    REQUIRE(origins.size() == own.arena().size());
    for (const NodeId id : nodesRead(own)) {
      const Node& node = own.arena()[id];
      const NodeId origin = origins[static_cast<std::size_t>(id)];
      CAPTURE(id);
      REQUIRE(origin != NoNode);
      const Node& from = program.arena()[origin];
      if (node.kind == Kind::Field) {
        // of the conversion of an input, or of the input itself
        const NodeId field = from.kind == Kind::Cast ? from.a : origin;
        CHECK(program.arena().channelName(program.arena()[field].ch) ==
              own.arena().channelName(node.ch));
      } else {
        CHECK(from.kind == node.kind);
        CHECK(from.fn == node.fn);
      }
    }
  }
}

/// A program on x, y, z and group, v and a state s, with some checks: conditions as a model has
/// them, of values around those that make them fail.
inline std::string randomSource(std::mt19937_64& random, bool states) {
  const std::vector<std::string> inputs{"x", "y", "z", "group", "x", "y", states ? "s" : "z"};
  const auto number = [&] {
    static const std::vector<std::string> Numbers{
        "0", "1", "2", "0.5", "3", "10", "0.1", "-1", "-3", "4"};
    return Numbers[random() % Numbers.size()];
  };
  const auto expression = [&](const auto& self, int depth) -> std::string {
    if (depth == 0) {
      return random() % 3 == 0    ? number()
             : random() % 24 == 0 ? "v"
                                  : inputs[random() % inputs.size()];
    }
    const std::string a = self(self, depth - 1);
    const std::string b = self(self, random() % static_cast<unsigned>(depth));
    switch (random() % 12) {
    case 0:
    case 1:
      return "(" + a + " + " + b + ")";
    case 2:
      return "(" + a + " - " + b + ")";
    case 3:
    case 4:
      return "(" + a + " * " + b + ")";
    case 5:
      return "(" + a + " / " + (random() % 2 == 0 ? number() : b) + ")";
    case 6:
      return "max(" + a + ", " + b + ")";
    case 7:
      return "abs(" + a + ")";
    case 8:
      return "sqrt(" + a + ")";
    case 9:
      return "(" + a + ")**2";
    default:
      return "(if " + self(self, 0) + (random() % 2 == 0 ? " < " : " <= ") + number() + " then " +
             a + " else " + b + ")";
    }
  };
  const auto condition = [&](const auto& self, int depth) -> std::string {
    if (depth > 0 && random() % 3 == 0) {
      const std::string a = self(self, depth - 1);
      const std::string b = self(self, depth - 1);
      return random() % 5 == 0   ? "not (" + a + ")"
             : random() % 2 == 0 ? "(" + a + " and " + b + ")"
                                 : "(" + a + " or " + b + ")";
    }
    static const std::vector<std::string> Signs{" < ", " <= ", " > ", " >= ", " != ", " == "};
    const std::string left = expression(expression, 1 + static_cast<int>(random() % 3));
    const std::string bound = random() % 4 == 0 ? expression(expression, 1) : number() + "0";
    return left + Signs[random() % (random() % 4 == 0 ? 6 : 4)] + bound;
  };
  std::string body = "def d = " + expression(expression, 3) + "\n";
  if (states) {
    body += "state s = " + number() + "\nnext s = " + expression(expression, 2) + "\n";
  }
  for (std::size_t c = 0; c < 1 + random() % 3; ++c) {
    body += "check " + condition(condition, 2) + (random() % 4 == 0 ? " or d > 0" : "") +
            ", \"check\"\n";
  }
  return body + "out a = d\n";
}

struct Verdicts {
  std::size_t proven{0};
  std::size_t open{0};
  std::size_t fails{0};
  std::size_t everywhere{0};
  std::size_t points{0};
  /// checks before one that fails at a point which decides them
  std::size_t decided{0};
};

/// The names of the inputs that `root` reads.
inline std::set<std::string> inputsOf(const Program& program, NodeId root) {
  const Arena& arena = program.arena();
  std::set<std::string> names;
  std::set<NodeId> seen;
  std::vector<NodeId> stack(1, root);
  std::vector<NodeId> kids;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (seen.insert(id).second) {
      if (arena[id].kind == Kind::Field) {
        names.insert(arena.channelName(arena[id].ch));
      }
      arena.children(id, kids);
      stack.insert(stack.end(), kids.begin(), kids.end());
    }
  }
  return names;
}

/// Which verdict for the seed `seed` is wrong, or nothing.
inline std::string wrongVerdict(std::uint64_t seed, ComputeType type, Verdicts& counts) {
  std::mt19937_64 random(seed);
  const bool states = random() % 3 == 0;
  const std::string source = randomSource(random, states);
  Domain domain;
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  for (const char* const name : {"x", "y", "z"}) {
    const double a = static_cast<double>(random() % 9) - 4.0;
    const double b =
        random() % 3 == 0 ? a + uniform(random) : a + static_cast<double>(random() % 6);
    domain.inputs[name] = {Interval::number(a, b)};
  }
  domain.inputs["group"] = {Interval::of(1.0), Interval::of(3.0)};
  domain.arithmetic.openCl = type == ComputeType::F32 && random() % 2 == 0;
  domain.arithmetic.quotientUlps = domain.arithmetic.openCl && random() % 2 == 0 ? 3 : 0;
  ProofOptions options;
  options.checkBudget = random() % 4 == 0 ? random() % 500 : 20000;
  options.outputCases = random() % 2 == 0 ? 20 : 0;

  const Program program = translated(source, type);
  const Proofs proofs = prove(program, domain, options);
  const Program own = typed(program);
  for (const Proof& proof : proofs.checks) {
    counts.proven += proof.verdict == Verdict::Proven ? 1 : 0;
    counts.open += proof.verdict == Verdict::Open ? 1 : 0;
    counts.fails += proof.verdict == Verdict::Fails ? 1 : 0;
    counts.everywhere += proof.everywhere ? 1 : 0;
    if ((proof.verdict == Verdict::Open) == proof.reason.empty()) {
      return source + "a reason is missing, or too much: " + proof.reason;
    }
  }

  const auto valueOf = [&](const std::string& name, std::size_t k) {
    static const std::vector<double> Ends{0.0, 1.0};
    if (name == "group") {
      return random() % 2 == 0 ? 1.0 : 3.0;
    }
    const Interval range = domain.inputs.at(name).front();
    const double whole = std::floor(range.lo + (range.hi - range.lo + 1) * uniform(random));
    return k % 4 == 0 && range.holds(whole)
               ? whole
               : range.lo +
                     (range.hi - range.lo) * (k % 4 == 1 ? Ends[random() % 2] : uniform(random));
  };
  Machine machine(own, domain.arithmetic, random());
  const double initial = states ? own.state()[0].initial : 0.0;
  double state = initial;
  for (std::size_t k = 0; k < 150; ++k) {
    std::map<std::string, double> given{{"v", 7 * uniform(random) - 3}, {"dt", 0.0}, {"s", state}};
    for (const char* const name : {"x", "y", "z", "group"}) {
      given[name] = valueOf(name, k);
    }
    const auto& values = machine.at(given);
    const auto of = [&](NodeId id) { return values[static_cast<std::size_t>(id)]; };
    bool passes = true;
    for (std::size_t c = 0; c < own.checks().size() && passes; ++c) {
      passes = of(own.checks()[c].root) != 0;
      if (!passes && proofs.checks[c].verdict == Verdict::Proven) {
        return source + "check " + std::to_string(c) +
               " is proven, and fails at x = " + std::to_string(given["x"]) +
               ", y = " + std::to_string(given["y"]) + ", z = " + std::to_string(given["z"]) +
               ", s = " + std::to_string(state);
      }
      if (passes && proofs.checks[c].everywhere) {
        return source + "check " + std::to_string(c) + " fails everywhere, and holds";
      }
    }
    if (passes) {
      ++counts.points;
      for (std::size_t o = 0; o < own.roots().size(); ++o) {
        if (!proofs.outputs[o].holds(of(own.roots()[o]))) {
          return source + "the output is " + std::to_string(of(own.roots()[o])) + ", not in " +
                 proofs.outputs[o].text();
        }
      }
      state = states ? of(own.state()[0].root) : 0.0;
    } else {
      state = initial;
    }
  }

  // the point of a check that fails: as the program is written, whatever the values of the inputs
  // of which nothing is known
  Arithmetic written;
  written.contracts = false;
  written.functionUlps = 0;
  Machine reference(own, written, 0);
  for (std::size_t c = 0; c < own.checks().size(); ++c) {
    const Proof& proof = proofs.checks[c];
    if (proof.verdict != Verdict::Fails) {
      continue;
    }
    std::map<std::string, double> given{
        {"v", 7 * uniform(random) - 3}, {"dt", 0.0}, {"s", initial}};
    for (const char* const name : {"x", "y", "z", "group"}) {
      given[name] = valueOf(name, 0);
    }
    for (const auto& [name, value] : proof.point) {
      const auto& pieces = domain.inputs.at(name);
      if (std::none_of(pieces.begin(), pieces.end(), [&, at = value](const Interval& piece) {
            return convert(piece, type).holds(at);
          })) {
        return source + "the point is not in the domain: " + pointText(proof.point);
      }
      given[name] = value;
    }
    // or one before it does, but none that the point decides
    const auto& values = reference.at(given);
    const auto failsAt = [&](std::size_t check) {
      return values[static_cast<std::size_t>(own.checks()[check].root)] == 0;
    };
    bool fails = failsAt(c);
    for (std::size_t before = 0; before < c; ++before) {
      const auto read = inputsOf(own, own.checks()[before].root);
      const bool decided =
          !read.empty() && std::all_of(read.begin(), read.end(), [&](const std::string& name) {
            return std::any_of(proof.point.begin(), proof.point.end(), [&](const auto& known) {
              return known.first == name;
            });
          });
      counts.decided += decided ? 1 : 0;
      if (decided && failsAt(before)) {
        return source + "check " + std::to_string(before) + " fails before check " +
               std::to_string(c) + " at " + pointText(proof.point);
      }
      fails = fails || failsAt(before);
    }
    if (!fails) {
      return source + "check " + std::to_string(c) + " holds at " + pointText(proof.point);
    }
  }
  return {};
}

TEST_CASE("The verdicts of random checks are those of the points of their domain") {
  for (const ComputeType type : {ComputeType::F64, ComputeType::F32}) {
    CAPTURE(type == ComputeType::F64);
    Verdicts counts;
    for (std::uint64_t seed = 1; seed <= 1000; ++seed) {
      CAPTURE(seed);
      REQUIRE(wrongVerdict(seed, type, counts) == "");
    }
    CHECK(counts.proven > 400);
    CHECK(counts.fails > 400);
    CHECK(counts.everywhere > 50);
    CHECK(counts.open < 400);
    CHECK(counts.points > 20000);
    CHECK(counts.decided > 30);
  }
}

} // namespace seissol::expr::test::proofs
