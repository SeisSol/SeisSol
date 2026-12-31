// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The values of a program on a domain (Expr/Bounds.h): whatever a backend computes for a point of
// the domain, or of a part of it, lies in the interval of its node, and so do the states at every
// call of a run; and the intervals are no wider than they have to be where a proof needs it.

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Bounds.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/SderivFrontend.h"
#include "Expr/SubnormalNumbers.h"
#include "Expr/Types.h"
#include "Machine.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr::test::bounds {

namespace df = reader::datafield;

constexpr double Inf = std::numeric_limits<double>::infinity();
constexpr double Nan = std::numeric_limits<double>::quiet_NaN();

/// The inputs of the random programs.
inline const std::vector<std::string>& inputNames() {
  static const std::vector<std::string> Names{"x", "y", "z", "group"};
  return Names;
}

/// A random program of `size` operations on the inputs and on the states `states`, each on values
/// made before, so that a value goes into several: arithmetic, comparisons and what combines them,
/// selects, functions, in the compute type and, converted, in the other one. The states get the
/// last of its values, and so do the outputs.
inline Program randomProgram(std::mt19937_64& random,
                             int size,
                             ComputeType type,
                             const std::vector<std::string>& states = {},
                             int checks = 0) {
  Program program;
  program.setComputeType(type);
  Arena& arena = program.arena();
  struct Pool {
    std::vector<NodeId> numbers;
    std::vector<NodeId> truths;
  };
  std::array<Pool, 2> pools;
  const std::array<ValueType, 2> types{ValueType::Real,
                                       type == ComputeType::F32 ? ValueType::F64 : ValueType::F32};
  for (std::size_t p = 0; p < pools.size(); ++p) {
    const auto input = [&](const std::string& name) {
      const NodeId field = arena.field(name);
      pools[p].numbers.push_back(p == 0 ? field : arena.cast(types[p], field));
    };
    for (const std::string& name : inputNames()) {
      input(name);
    }
    for (const std::string& name : states) {
      input(name);
      input(name);
    }
    for (const double value : {0.0, 1.0, -1.0, 2.0, 3.0, 0.5, 100.0}) {
      pools[p].numbers.push_back(arena.konst(value, types[p]));
    }
    pools[p].truths.push_back(arena.pw(Fn::Lt, pools[p].numbers[0], pools[p].numbers[1], types[p]));
  }
  static constexpr std::array<Fn, 22> Unary{
      Fn::Neg,  Fn::Neg, Fn::Abs,   Fn::Abs,  Fn::Sqrt,  Fn::Sqrt, Fn::Rcp,   Fn::Exp,
      Fn::Log,  Fn::Sin, Fn::Cos,   Fn::Tanh, Fn::Floor, Fn::Ceil, Fn::Round, Fn::Sign,
      Fn::Log2, Fn::Tan, Fn::Floor, Fn::Atan, Fn::Rcp,   Fn::Erf};
  static constexpr std::array<Fn, 14> Binary{Fn::Add,
                                             Fn::Add,
                                             Fn::Sub,
                                             Fn::Sub,
                                             Fn::Mul,
                                             Fn::Mul,
                                             Fn::Mul,
                                             Fn::Div,
                                             Fn::Min,
                                             Fn::Max,
                                             Fn::Pow,
                                             Fn::Mod,
                                             Fn::Add,
                                             Fn::Atan2};
  static constexpr std::array<Fn, 3> Comparisons{Fn::Lt, Fn::Le, Fn::Eq};
  for (int k = 0; k < size; ++k) {
    const std::size_t which = random() % 5 == 0 ? 1 : 0;
    Pool& pool = pools[which];
    const ValueType real = types[which];
    // one made lately, more often than not
    const auto pick = [&](const std::vector<NodeId>& from) {
      const std::size_t last = std::min<std::size_t>(from.size(), 6);
      return random() % 2 == 0 ? from[random() % from.size()]
                               : from[from.size() - 1 - random() % last];
    };
    const NodeId a = pick(pool.numbers);
    const NodeId b = pick(pool.numbers);
    const NodeId p = pick(pool.truths);
    const NodeId q = pick(pool.truths);
    switch (random() % 12) {
    case 0:
    case 1:
    case 2:
    case 3:
      pool.numbers.push_back(arena.pw(Binary[random() % Binary.size()], a, b, real));
      break;
    case 4:
    case 5:
      pool.numbers.push_back(arena.pw(Unary[random() % Unary.size()], a, real));
      break;
    case 6:
    case 7:
      pool.truths.push_back(arena.pw(Comparisons[random() % Comparisons.size()], a, b, real));
      break;
    case 8: {
      // the combinations of conditions, as the frontends write them, too
      const NodeId zero = arena.konst(0.0, real);
      const NodeId one = arena.konst(1.0, real);
      const std::array<NodeId, 5> combined{arena.pw(Fn::And, p, q, real),
                                           arena.pw(Fn::Or, p, q, real),
                                           arena.pw(Fn::Select, p, q, zero, real),
                                           arena.pw(Fn::Select, p, one, q, real),
                                           arena.pw(Fn::Eq, p, zero, real)};
      pool.truths.push_back(combined[random() % combined.size()]);
      break;
    }
    case 9:
      // a number as a condition
      pool.numbers.push_back(arena.pw(Fn::Select, random() % 4 == 0 ? a : p, a, b, real));
      break;
    case 10:
      pool.numbers.push_back(arena.pw(Fn::Select, p, a, b, real));
      break;
    default: {
      const std::size_t other = 1 - which;
      pools[other].numbers.push_back(arena.cast(types[other], a));
      break;
    }
    }
  }
  for (const std::string& name : inputNames()) {
    program.addInput(name, reader::scripting::DataType::F64);
  }
  const auto last = [&](const std::vector<NodeId>& from, std::size_t k) {
    return from[from.size() - 1 - k % from.size()];
  };
  for (std::size_t s = 0; s < states.size(); ++s) {
    program.addState(states[s],
                     static_cast<double>(static_cast<int>(random() % 5) - 2),
                     last(pools[0].numbers, s));
  }
  for (int c = 0; c < checks; ++c) {
    program.addCheck(last(pools[0].truths, static_cast<std::size_t>(c)), "a check");
  }
  for (std::size_t p = 0; p < pools.size(); ++p) {
    for (std::size_t k = 0; k < 3; ++k) {
      const std::string name = std::to_string(p) + std::to_string(k);
      program.addOutput(
          "number" + name, reader::scripting::DataType::F64, last(pools[p].numbers, k));
      program.addOutput("truth" + name, reader::scripting::DataType::F64, last(pools[p].truths, k));
    }
  }
  return program;
}

/// A domain of the inputs of the random programs, and points of it.
class RandomDomain {
  public:
  explicit RandomDomain(std::mt19937_64& random, ComputeType type) : random_(random) {
    for (const std::string& name : inputNames()) {
      std::vector<Interval> pieces;
      if (name == "group") {
        double value = -1.0;
        for (std::size_t k = 0; k <= random_() % 4; ++k) {
          value += static_cast<double>(1 + random_() % 2);
          pieces.push_back(Interval::of(value));
        }
      } else if (random_() % 8 != 0) {
        const double a = number();
        const double b = random_() % 6 == 0 ? a : number();
        pieces.push_back(
            Interval{.lo = std::min(a, b), .hi = std::max(a, b), .nan = random_() % 12 == 0});
      }
      if (!pieces.empty()) {
        domain.inputs[name] = pieces;
      }
    }
    domain.arithmetic.openCl = type == ComputeType::F32 && random_() % 2 == 0;
    domain.arithmetic.quotientUlps = domain.arithmetic.openCl && random_() % 2 == 0 ? 3 : 0;
    domain.arithmetic.contracts = random_() % 4 != 0;
  }

  /// A value of each input.
  std::map<std::string, double> point() {
    std::map<std::string, double> values;
    for (const std::string& name : inputNames()) {
      const auto found = domain.inputs.find(name);
      const Interval range = found == domain.inputs.end()
                                 ? Interval::any()
                                 : found->second[random_() % found->second.size()];
      values[name] = valueIn(range);
    }
    return values;
  }

  Domain domain;

  private:
  double number() {
    static constexpr std::array<double, 12> Special{
        0.0, 1.0, -1.0, 0.5, 2.0, 3.0, -2.0, 100.0, -100.0, 1e-3, 1e4, 0.1};
    std::uniform_real_distribution<double> uniform(-10.0, 10.0);
    return random_() % 3 != 0 ? Special[random_() % Special.size()] : uniform(random_);
  }

  double valueIn(const Interval& range) {
    if (range.nan && random_() % 6 == 0) {
      return Nan;
    }
    if (!range.isBounded()) {
      if (random_() % 12 == 0) {
        return random_() % 2 == 0 ? Inf : -Inf;
      }
      return 3 * number();
    }
    for (int k = 0; k < 3 && random_() % 2 == 0; ++k) {
      if (const double value = number(); range.holds(value)) {
        return value;
      }
    }
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    const std::size_t end = random_() % 6;
    const double between = range.lo + (range.hi - range.lo) * uniform(random_);
    if (end < 2) {
      return end == 0 ? range.lo : range.hi;
    }
    return std::clamp(between, range.lo, range.hi);
  }

  std::mt19937_64& random_;
};

/// What a trial counts, so that a test can say it looked at something.
struct Counts {
  std::size_t looked{0};
  std::size_t inParts{0};
  std::size_t nodes{0};
  std::size_t bounded{0};
};

/// Which value of a program for the seed `seed` lies outside its interval, or nothing.
inline std::string wrongValue(std::uint64_t seed, ComputeType type, Counts& counts) {
  std::mt19937_64 random(seed);
  const Program program = typed(randomProgram(random, 8 + static_cast<int>(random() % 40), type));
  RandomDomain points(random, type);
  const Domain& domain = points.domain;
  Bounds bounds(program, domain, 1000);
  if (random() % 4 == 0) {
    bounds.allow(random() % 40);
  }
  const std::vector<NodeId> nodes = nodesRead(program);

  Machine machine(program, domain.arithmetic, random());
  std::vector<std::vector<double>> samples;
  samples.reserve(60);
  for (int k = 0; k < 60; ++k) {
    samples.push_back(machine.at(points.point()));
  }

  // parts of the domain, one in the other, that the first sample lies in
  const auto valueOf = [](const std::vector<double>& sample, NodeId id) {
    return sample[static_cast<std::size_t>(id)];
  };
  std::vector<Bounds::Part*> parts{&bounds.everywhere()};
  std::vector<std::unique_ptr<Bounds::Part>> made;
  std::vector<std::vector<char>> inside{std::vector<char>(samples.size(), 1)};
  std::vector<std::string> names{"everywhere"};
  const auto add = [&](Bounds::Part& part, const std::string& name, const auto& holds) {
    parts.push_back(&part);
    names.push_back(names.back() + ", " + name);
    std::vector<char> now = inside.back();
    for (std::size_t s = 0; s < samples.size(); ++s) {
      now[s] = now[s] != 0 && holds(samples[s]) ? 1 : 0;
    }
    inside.push_back(std::move(now));
  };
  for (int k = 0; k < 4; ++k) {
    const NodeId node = nodes[random() % nodes.size()];
    const double value = valueOf(samples[0], node);
    if (bounds.isTruth(node) || random() % 3 == 0) {
      const bool holds = value != 0; // a NaN holds
      add(bounds.where(node, holds, *parts.back()),
          "node " + std::to_string(node) + (holds ? " holds" : " fails"),
          [&](const std::vector<double>& sample) { return (valueOf(sample, node) != 0) == holds; });
    } else {
      const double size = std::isfinite(value) ? std::abs(value) * std::pow(0.1, random() % 4) : 0;
      const Interval range = std::isnan(value)
                                 ? Interval{.lo = -1.0, .hi = 1.0, .nan = true}
                                 : Interval{.lo = random() % 3 == 0 ? value : value - size,
                                            .hi = random() % 3 == 0 ? value : value + size,
                                            .nan = random() % 4 == 0};
      made.push_back(bounds.within({{node, range}}, *parts.back()));
      add(*made.back(),
          "node " + std::to_string(node) + " in " + range.text(),
          [&](const std::vector<double>& sample) { return range.holds(valueOf(sample, node)); });
    }
  }

  // from a part to another and back, from a node to any other
  std::string wrong;
  for (std::size_t question = 0; question < 3 * nodes.size() && wrong.empty(); ++question) {
    const std::size_t p = random() % parts.size();
    const NodeId node = nodes[random() % nodes.size()];
    if (parts[p]->empty()) {
      wrong = "no point in " + names[p];
      break;
    }
    const Interval values = bounds.value(node, *parts[p]);
    ++counts.nodes;
    counts.bounded += values.isBounded() && values.hasNumber() ? 1 : 0;
    for (std::size_t s = 0; s < samples.size(); ++s) {
      if (inside[p][s] == 0) {
        continue;
      }
      ++counts.looked;
      counts.inParts += p == 0 ? 0 : 1;
      if (!values.holds(valueOf(samples[s], node))) {
        wrong = "node " + std::to_string(node) + " is " +
                std::to_string(valueOf(samples[s], node)) + ", not in " + values.text() + ": " +
                names[p];
        break;
      }
    }
  }
  while (!made.empty()) {
    made.pop_back();
  }
  return wrong;
}

TEST_CASE_FIXTURE(
    SubnormalNumbers,
    "The interval of a node holds what a backend may compute at the points of a part") {
  for (const ComputeType type : {ComputeType::F64, ComputeType::F32}) {
    CAPTURE(type == ComputeType::F64);
    Counts counts;
    for (std::uint64_t seed = 1; seed <= 1500; ++seed) {
      CAPTURE(seed);
      REQUIRE(wrongValue(seed, type, counts) == "");
    }
    CHECK(counts.inParts > 1000000);
    CHECK(counts.bounded > counts.nodes / 2);
  }
}

/// Which state of a program for the seed `seed` leaves its interval in a run, or nothing.
inline std::string wrongState(std::uint64_t seed, ComputeType type, Counts& counts) {
  std::mt19937_64 random(seed);
  const std::vector<std::string> names{"s0", "s1", "s2"};
  const int checks = static_cast<int>(random() % 3);
  const Program program =
      typed(randomProgram(random, 6 + static_cast<int>(random() % 20), type, names, checks));
  RandomDomain points(random, type);
  const Bounds bounds(program, points.domain, random() % 4 == 0 ? random() % 200 : 100000);
  for (std::size_t s = 0; s < names.size(); ++s) {
    ++counts.nodes;
    counts.bounded += bounds.stateValues(s).isBounded() ? 1 : 0;
  }
  Machine machine(program, points.domain.arithmetic, random());
  for (int run = 0; run < 4; ++run) {
    std::vector<double> states;
    for (const StateSpec& state : program.state()) {
      states.push_back(state.initial);
    }
    for (int call = 0; call < 30; ++call) {
      auto given = points.point();
      for (std::size_t s = 0; s < states.size(); ++s) {
        ++counts.looked;
        if (!bounds.stateValues(s).holds(states[s])) {
          return names[s] + " is " + std::to_string(states[s]) + " at call " +
                 std::to_string(call) + ", not in " + bounds.stateValues(s).text();
        }
        given[names[s]] = states[s];
      }
      const auto& values = machine.at(given);
      if (std::any_of(program.checks().begin(), program.checks().end(), [&](const auto& check) {
            return values[static_cast<std::size_t>(check.root)] == 0;
          })) {
        break; // the run ends
      }
      for (std::size_t s = 0; s < states.size(); ++s) {
        states[s] = values[static_cast<std::size_t>(program.state()[s].root)];
      }
    }
  }
  return {};
}

TEST_CASE_FIXTURE(SubnormalNumbers, "The interval of a state holds its values at every call") {
  for (const ComputeType type : {ComputeType::F64, ComputeType::F32}) {
    CAPTURE(type == ComputeType::F64);
    Counts counts;
    for (std::uint64_t seed = 1; seed <= 1500; ++seed) {
      CAPTURE(seed);
      REQUIRE(wrongState(seed, type, counts) == "");
    }
    CHECK(counts.looked > 200000);
    CHECK(counts.bounded > counts.nodes / 4);
  }
}

/// The intervals of a program in the full language on the inputs x, y, z and group, and v, of
/// which nothing is known.
class Ranges {
  public:
  Ranges(const std::string& body, const Domain& domain, ComputeType type = ComputeType::F64)
      : program_(translated(body, type)), bounds_(program_, domain, 100000) {}

  /// The values of the output `name` where the output `condition` holds, or does not.
  Interval where(const std::string& condition, const std::string& name, bool holds = true) {
    auto& part = bounds_.where(rootOf(condition), holds, bounds_.everywhere());
    return bounds_.value(rootOf(name), part);
  }
  Interval of(const std::string& name) { return bounds_.value(rootOf(name), bounds_.everywhere()); }
  Interval state(const std::string& name) {
    for (std::size_t s = 0; s < program_.state().size(); ++s) {
      if (program_.state()[s].name == name) {
        return bounds_.stateValues(s);
      }
    }
    FAIL("no such state: ", name);
    return {};
  }
  Bounds& bounds() { return bounds_; }
  NodeId rootOf(const std::string& name) {
    for (std::size_t o = 0; o < program_.outputs().size(); ++o) {
      if (program_.outputs()[o].name == name) {
        return program_.roots()[o];
      }
    }
    FAIL("no such output: ", name);
    return NoNode;
  }

  private:
  static Program translated(const std::string& body, ComputeType type) {
    Program program = compileSderivModule("in x, y, z, group, v, dt\n" + body, SderivOptions{});
    program.setComputeType(type);
    return typed(program);
  }

  Program program_;
  Bounds bounds_;
};

inline Domain box(const Interval& x,
                  const Interval& y = Interval::number(-100.0, 100.0),
                  const Interval& z = Interval::number(-100.0, 100.0)) {
  Domain domain;
  domain.inputs = {{"x", {x}}, {"y", {y}}, {"z", {z}}};
  return domain;
}

/// The values of `value` where `condition` holds, for x, y and z from -100 to 100.
inline Interval given(const std::string& condition,
                      const std::string& value,
                      const Interval& x = Interval::number(-100.0, 100.0),
                      bool holds = true,
                      ComputeType type = ComputeType::F64) {
  Ranges ranges("out c = " + condition + "\nout a = " + value + "\n", box(x), type);
  return ranges.where("c", "a", holds);
}

/// `values` from `lo` to `hi`, but for the rounding of a bound.
inline bool about(const Interval& values, double lo, double hi) {
  const auto near = [](double a, double b) {
    return a == b || std::abs(a - b) <= 1e-13 * std::max({std::abs(a), std::abs(b), 1.0});
  };
  return !values.nan && near(values.lo, lo) && near(values.hi, hi);
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "A condition bounds the values it compares, and those they are computed of") {
  const double below = std::nextafter(2.0, 0.0);
  const double beyond = std::nextafter(2.0, 3.0);
  // the ends that a comparison leaves out are not among the values
  CHECK(given("x < 2", "x") == Interval::number(-100.0, below));
  CHECK(given("x <= 2", "x") == Interval::number(-100.0, 2.0));
  CHECK(given("x > 2", "x") == Interval::number(beyond, 100.0));
  CHECK(given("x >= 2", "x") == Interval::number(2.0, 100.0));
  CHECK(given("x == 2", "x") == Interval::of(2.0));
  CHECK(given("x != 0", "x", Interval::number(0.0, 100.0)) ==
        Interval::number(std::nextafter(0.0, 1.0), 100.0));
  CHECK(given("x != 100", "x") == Interval::number(-100.0, std::nextafter(100.0, 0.0)));
  CHECK(given("x != 5", "x") == Interval::number(-100.0, 100.0));
  CHECK(given("x < 2", "x", Interval::number(-100.0, 100.0), false) ==
        Interval::number(2.0, 100.0));
  CHECK(given("x <= 2", "x", Interval::number(-100.0, 100.0), false) ==
        Interval::number(beyond, 100.0));
  CHECK(given("not x < 2", "x") == Interval::number(2.0, 100.0));
  CHECK(given("x < y", "y", Interval::number(3.0, 200.0)) ==
        Interval::number(std::nextafter(3.0, 4.0), 100.0));
  CHECK(given("x < y", "x", Interval::number(3.0, 200.0)) ==
        Interval::number(3.0, std::nextafter(100.0, 0.0)));
  // in the numbers of the type
  const auto tenth = static_cast<double>(std::nextafter(0.1F, 0.0F));
  CHECK(given("x < 0.1", "x", Interval::number(0.0, 5.0), true, ComputeType::F32) ==
        Interval::number(0.0, tenth));
  const double third =
      given("3 * x < 1", "x", Interval::number(0.0, 5.0), true, ComputeType::F32).hi;
  CHECK(third == doctest::Approx(1.0 / 3.0));
  CHECK(third == static_cast<double>(static_cast<float>(third)));
  // where a comparison fails, a value it compares may be a NaN, and it is none where it holds
  CHECK(given("x < 2", "x", Interval::any(), false) == Interval{2.0, Inf, true});
  CHECK(given("x < 2", "x", Interval::any()) == Interval::number(-Inf, below));
  CHECK(given("x == x", "x", Interval::any()) == Interval::number(-Inf, Inf));
  CHECK(given("x == x", "x", Interval::any(), false) == Interval::undefined());
  CHECK(given("x <= x", "x", Interval::any(), false) == Interval::undefined());
  CHECK(given("x < y", "y", Interval::any(), false) == Interval::number(-100.0, 100.0));

  // back through the operations
  CHECK(about(given("3 * x - 1 < 5", "x"), -100.0, 2.0));
  CHECK(about(given("5 - 2 * x <= 1", "x"), 2.0, 100.0));
  CHECK(about(given("x + y > 150", "x"), 50.0, 100.0));
  CHECK(given("-x < -2", "x") == Interval::number(beyond, 100.0));
  CHECK(given("abs(x) < 2", "x") == Interval::number(-below, below));
  CHECK(given("abs(x) >= 2", "x", Interval::number(-1.0, 100.0)) == Interval::number(2.0, 100.0));
  CHECK(given("abs(x) >= 2", "x", Interval::number(-100.0, 1.0)) == Interval::number(-100.0, -2.0));
  CHECK(given("min(x, y) > 2", "x") == Interval::number(beyond, 100.0));
  CHECK(given("min(x, y) > 2", "y") == Interval::number(beyond, 100.0));
  CHECK(given("max(x, y) < 2", "y") == Interval::number(-100.0, below));
  CHECK(given("min(x, y) <= -50", "x", Interval::number(-60.0, 0.0)) ==
        Interval::number(-60.0, 0.0));
  CHECK(given("min(x, 3) <= 2", "x") == Interval::number(-100.0, 2.0));
  CHECK(given("max(1, x) >= 2", "x") == Interval::number(2.0, 100.0));
  CHECK(about(given("x * x < 4", "x"), -2.0, 2.0));
  CHECK(about(given("x * x >= 4", "x", Interval::number(0.0, 100.0)), 2.0, 100.0));
  CHECK(about(given("x * x >= 4", "x", Interval::number(-100.0, 0.0)), -100.0, -2.0));
  CHECK(about(given("x * y > 200", "x", Interval::number(0.0, 100.0)), 2.0, 100.0));
  CHECK(about(given("x / 4 < 2", "x"), -100.0, 8.0));
  CHECK(about(given("8 / x > 2", "x", Interval::number(1.0, 100.0)), 1.0, 4.0));
  CHECK(about(given("1 / x >= 0.5", "x", Interval::number(0.5, 100.0)), 0.5, 2.0));
  CHECK(about(given("sqrt(x) <= 3", "x"), 0.0, 9.0));
  CHECK(about(given("sqrt(x) >= 3", "x"), 9.0, 100.0));
  CHECK(about(given("x**2 < 4", "x"), -2.0, 2.0));
  CHECK(about(given("x**2 >= 4", "x", Interval::number(0.0, 100.0)), 2.0, 100.0));
  CHECK(about(given("x**2 >= 4", "x", Interval::number(-100.0, 0.0)), -100.0, -2.0));
  CHECK(about(given("x**3 > 8", "x"), 2.0, 100.0));
  CHECK(about(given("x**3 < -8", "x"), -100.0, -2.0));
  CHECK(about(given("x**0.5 < 3", "x"), 0.0, 9.0));
  CHECK(about(given("x**-1 >= 0.5", "x", Interval::number(0.5, 100.0)), 0.5, 2.0));
  // of the negative numbers, only the infinity has a power that is not whole
  CHECK(given("x**1.5 > 8", "x", Interval::any()).holds(-Inf));
  CHECK(given("x**-1.5 < 8", "x", Interval::any()).holds(-Inf));
  CHECK(about(given("x**1.5 < 8", "x", Interval::any()), 0.0, 4.0));
  CHECK(about(given("floor(x) == 3", "x"), 3.0, 4.0));
  CHECK(about(given("ceil(x) == 3", "x"), 2.0, 3.0));
  CHECK(about(given("round(x) == 3", "x"), 2.5, 3.5));
  CHECK(given("log(x) < 50", "x").lo == 0.0);
  CHECK(given("log(x) > -inf", "x", Interval::any()).nan == false);
  CHECK(given("(if y > 0 then x else 5) < 2", "x") == Interval::number(-100.0, below));
  CHECK(given("(if y > 0 then x else 5) < 2", "y").lo == std::nextafter(0.0, 1.0));
  // and on to what is computed of them
  CHECK(about(given("3 * x - 1 < 5", "x * 2"), -200.0, 4.0));
  CHECK(given("x > 0", "log(x)").nan == false);
  CHECK(given("x > 0", "sqrt(x) + 1 / x") == Interval::number(1.0 / 100.0, Inf));

  // the value of the condition itself
  CHECK(given("x < 2", "x < 2") == Interval::of(1.0));
  CHECK(given("x < 2", "x < 2", Interval::number(-100.0, 100.0), false) == Interval::of(0.0));
  // and of a value it bounds where it says nothing of what that is computed of
  CHECK(given("x * y < 2", "x") == Interval::number(-100.0, 100.0));
  CHECK(given("x * y < 2", "x * y") == Interval::number(-10000.0, below));
  // a part without points
  CHECK(given("x > 200", "x").isNone());
  CHECK(given("x > 2 and x < 1", "x").isNone());
}

TEST_CASE_FIXTURE(SubnormalNumbers, "A combination of conditions bounds what its operands do") {
  CHECK(given("x > 1 and x < 2", "x") ==
        Interval::number(std::nextafter(1.0, 2.0), std::nextafter(2.0, 1.0)));
  CHECK(given("x < 1 or x > 2", "x", Interval::number(-100.0, 100.0), false) ==
        Interval::number(1.0, 2.0));
  CHECK(given("not (x < 1 or x > 2)", "x") == Interval::number(1.0, 2.0));
  // of two conditions of which one holds, the one that can
  CHECK(given("x < -200 or x > 2", "x") == Interval::number(std::nextafter(2.0, 3.0), 100.0));
  CHECK(given("x > 2 or x < -200", "x") == Interval::number(std::nextafter(2.0, 3.0), 100.0));
  CHECK(given("x > 1 and x < 200", "x", Interval::number(-100.0, 100.0), false) ==
        Interval::number(-100.0, 1.0));
  // what a later comparison says of a value goes into what an earlier one says of another
  CHECK(given("x > y and y > 50", "x").lo > 50.0);
  // and into what the operands of a value are, of which an earlier one says something
  CHECK(about(given("x + y < 10 and y > 5", "x"), -100.0, 5.0));
  CHECK(given("x + y < 10 and x > 5 and y > 5", "x").isNone());
  CHECK(given("x > 5 and y > 5 and x + y < 10", "x").isNone());

  // the operations And and Or, which a program of the core format may have
  Program program;
  Arena& arena = program.arena();
  const NodeId x = arena.field("x");
  const NodeId both =
      arena.pw(Fn::And, arena.pw(Fn::Lt, arena.konst(1), x), arena.pw(Fn::Le, x, arena.konst(2)));
  const NodeId either =
      arena.pw(Fn::Or, arena.pw(Fn::Lt, x, arena.konst(1)), arena.pw(Fn::Lt, arena.konst(2), x));
  // of a number whose root is only taken where it is positive
  const NodeId guarded = arena.pw(Fn::And,
                                  arena.pw(Fn::Le, arena.konst(0), x),
                                  arena.pw(Fn::Le, arena.konst(0), arena.pw(Fn::Sqrt, x)));
  for (const auto& [name, root] :
       {std::pair{"both", both}, std::pair{"either", either}, std::pair{"x", x}}) {
    program.addOutput(name, reader::scripting::DataType::F64, root);
  }
  program.addOutput("guarded", reader::scripting::DataType::F64, guarded);
  program.addInput("x", reader::scripting::DataType::F64);
  const Program own = typed(program);
  Bounds bounds(own, box(Interval::number(-100.0, 100.0)), 0);
  auto& all = bounds.everywhere();
  CHECK(bounds.value(own.roots()[2], bounds.where(own.roots()[0], true, all)) ==
        Interval::number(std::nextafter(1.0, 2.0), 2.0));
  CHECK(bounds.value(own.roots()[2], bounds.where(own.roots()[1], false, all)) ==
        Interval::number(1.0, 2.0));
  CHECK(bounds.value(own.roots()[3], bounds.where(own.roots()[0], true, all)) == Interval::of(1.0));
  // the second operand where the first one holds: there, the root is a number
  CHECK(bounds.value(own.roots()[3], all) == Interval::truthValue());
}

TEST_CASE_FIXTURE(
    SubnormalNumbers,
    "Of the operations And and Or, an operand that is known leaves it to the other one") {
  Program program;
  Arena& arena = program.arena();
  const NodeId x = arena.field("x");
  const NodeId group = arena.field("group");
  const NodeId always = arena.pw(Fn::Lt, x, arena.konst(200));
  const NodeId never = arena.pw(Fn::Lt, x, arena.konst(-200));
  const NodeId open = arena.pw(Fn::Lt, arena.konst(1), x);
  const NodeId second = arena.pw(Fn::Eq, group, arena.konst(2));
  const std::vector<NodeId> roots{arena.pw(Fn::And, always, open),
                                  arena.pw(Fn::And, open, always),
                                  arena.pw(Fn::Or, never, open),
                                  arena.pw(Fn::Or, open, never),
                                  arena.pw(Fn::And, second, open),
                                  arena.pw(Fn::Or, arena.pw(Fn::Eq, second, arena.konst(0)), open),
                                  x};
  for (std::size_t k = 0; k < roots.size(); ++k) {
    program.addOutput("o" + std::to_string(k), reader::scripting::DataType::F64, roots[k]);
  }
  program.addInput("x", reader::scripting::DataType::F64);
  program.addInput("group", reader::scripting::DataType::F64);
  const Program own = typed(program);
  Domain domain = box(Interval::number(-100.0, 100.0));
  domain.inputs["group"] = {Interval::of(1.0), Interval::of(3.0)};
  Bounds bounds(own, domain, 0);
  auto& all = bounds.everywhere();
  const auto xWhere = [&](std::size_t root, bool holds) {
    return bounds.value(own.roots()[6], bounds.where(own.roots()[root], holds, all));
  };
  const Interval lower = Interval::number(-100.0, 1.0);
  const Interval upper = Interval::number(std::nextafter(1.0, 2.0), 100.0);
  for (const std::size_t root : {0, 1, 2, 3}) {
    CAPTURE(root);
    CHECK(xWhere(root, false) == lower);
    CHECK(xWhere(root, true) == upper);
  }
  // no group is the second one, though it lies between two that are
  CHECK(bounds.value(own.roots()[4], all) == Interval::of(0.0));
  CHECK(bounds.value(own.roots()[5], all) == Interval::of(1.0));
}

TEST_CASE_FIXTURE(SubnormalNumbers, "A product may come into a sum before it is rounded") {
  // of a difference and of a sum, whatever is contracted: no more than what the terms can give
  Ranges ranges("out a = 3 * x - 10\nout b = 10 - 3 * x\nout c = 3 * x + 10\n"
                "out d = -(3 * x) - 10\nout less = x * y < 2\nout e = x * y + 1\n",
                box(Interval::number(-100.0, 100.0)));
  CHECK(about(ranges.of("a"), -310.0, 290.0));
  CHECK(about(ranges.of("b"), -290.0, 310.0));
  CHECK(about(ranges.of("c"), -290.0, 310.0));
  CHECK(about(ranges.of("d"), -310.0, 290.0));
  // what is known of the product holds for the sum, too, but for a rounding
  CHECK(about(ranges.where("less", "e"), -9999.0, 3.0));

  // x y = 1 + 2^-24 + 2^-35 is rounded to 1 + 2^-23, so that x y - 1 is between 1 and 1.5 times
  // 2^-24 only if it is not rounded before: there is no number of binary32 that x y may be then
  const std::string between = "out some = x * y - 1 > 5.960464477539063e-08 and "
                              "x * y - 1 < 8.940696716308594e-08\nout x = x\n";
  const auto x = static_cast<float>(1.0 - 0x1p-12 + 0x1p-23);
  const auto y = static_cast<float>(1.0 + 0x1p-12);
  REQUIRE(std::fma(x, y, -1.0F) > 0x1p-24F);
  REQUIRE(std::fma(x, y, -1.0F) < 0x1.8p-24F);
  Domain domain = box(Interval::number(0.5, 2.0), Interval::of(y));
  CHECK(Ranges(between, domain, ComputeType::F32).where("some", "x").holds(x));
  domain.arithmetic.contracts = false;
  CHECK(Ranges(between, domain, ComputeType::F32).where("some", "x").isNone());
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "An operand of a select has the values it has where it is taken") {
  Ranges ranges("out a = if x > 0 then log(x) else -1000\n"
                "out b = if x > 1 then 1 / x else 1\n"
                "out c = if abs(x) < 10 then x * x else 100\n"
                "out d = if x > 50 then (if x > 40 then 1 else 1e30) else 2\n"
                "out e = if y == 0 then 0 else 1 / y\n"
                "out f = if x < 5 and y < 5 then x + y else 0\n",
                box(Interval::number(-100.0, 100.0)));
  CHECK(ranges.of("a").nan == false);
  CHECK(ranges.of("a").hi == doctest::Approx(std::log(100.0)));
  CHECK(about(ranges.of("b"), 1.0 / 100.0, 1.0));
  CHECK(about(ranges.of("c"), 0.0, 100.0));
  CHECK(ranges.of("d") == Interval::number(1.0, 2.0));
  // of a value from -100 to 100 but zero, no more is known than that it is not only zero
  CHECK(ranges.of("e").hi == Inf);
  CHECK(about(ranges.of("f"), -200.0, 10.0));
}

TEST_CASE_FIXTURE(SubnormalNumbers, "An input of several values has these in a part") {
  Domain domain = box(Interval::number(0.0, 1.0));
  domain.inputs["group"] = {Interval::of(1.0), Interval::of(3.0), Interval::number(7.0, 8.0)};
  Ranges ranges(
      "out two = group == 2\nout three = group == 3\nout more = group > 3\n"
      "out some = group > 1.5\nout group = group\n"
      "out rho = if group == 1 then 2600 else if group == 3 then 2700 else group * 1000\n",
      domain);
  CHECK(ranges.where("two", "group").isNone());
  CHECK(ranges.where("three", "group") == Interval::of(3.0));
  CHECK(ranges.where("more", "group") == Interval::number(7.0, 8.0));
  CHECK(ranges.where("more", "group", false) == Interval::number(1.0, 3.0));
  CHECK(ranges.where("some", "group") == Interval::number(3.0, 8.0));
  CHECK(ranges.where("three", "rho") == Interval::of(2700.0));
  const auto& pieces = ranges.bounds().piecesOf(ranges.rootOf("group"));
  REQUIRE(pieces.size() == 3);
  CHECK(pieces[2] == Interval::number(7.0, 8.0));
  CHECK(ranges.bounds().piecesOf(ranges.rootOf("rho")).empty());
}

TEST_CASE_FIXTURE(SubnormalNumbers, "A condition on an input in one type bounds it in the other") {
  const double third = 1.0 / 3.0;
  const auto single = static_cast<double>(static_cast<float>(third));
  Ranges ranges("out wide = f64(x) < 1 / 3\nout narrow = x < 0.5\nout sum = f64(x + 1) < 1.5\n"
                "out x = x\nout xx = f64(x)\n",
                box(Interval::number(0.0, 1.0)),
                ComputeType::F32);
  // the last number of binary64 below a third is a third in binary32
  CHECK(ranges.where("wide", "x") == Interval::number(0.0, single));
  CHECK(ranges.where("narrow", "x") ==
        Interval::number(0.0, static_cast<double>(std::nextafter(0.5F, 0.0F))));
  // which numbers round to one below a half
  const Interval wide = ranges.where("narrow", "xx");
  CHECK(wide.holds(std::nextafter(0.5F, 0.0F) + 1e-8));
  CHECK(wide.hi <= 0.5);
  CHECK(ranges.where("sum", "x").hi == doctest::Approx(0.5));
}

TEST_CASE_FIXTURE(SubnormalNumbers, "The values are those of one pass where the budget is spent") {
  const std::string body = "out a = if x > 0 then sqrt(x) else 0\nout b = x + 1\n";
  Ranges ranges(body, box(Interval::number(-4.0, 4.0)));
  Bounds& bounds = ranges.bounds();
  CHECK_FALSE(bounds.exhausted());
  bounds.allow(0);
  CHECK(bounds.exhausted());
  // any operand of the select
  CHECK(ranges.of("a") == Interval{0.0, 2.0, true});
  bounds.allow(100);
  CHECK_FALSE(bounds.exhausted());
  CHECK(ranges.of("a") == Interval::number(0.0, 2.0));
  CHECK(ranges.of("b") == Interval::number(-3.0, 5.0));
  const std::size_t spent = bounds.spent();
  CHECK(spent > 0);
  // what was computed is kept
  CHECK(ranges.of("a") == Interval::number(0.0, 2.0));
  CHECK(bounds.spent() == spent);
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The values of a state are those of a run, found without running it") {
  Domain domain = box(Interval::number(-2.0, 3.0));
  domain.inputs["dt"] = {Interval::number(0.0, 0.25)};
  // the last values of x: each entry of a window that of the one before it
  Ranges window("state w = [0 for k in range(40)]\n"
                "next w = [if k == 0 then x else w[k - 1] for k in range(40)]\n"
                "out mean = sum([w[k] for k in range(40)]) / 40\n",
                domain);
  CHECK(window.state("w[0]") == Interval::number(-2.0, 3.0));
  CHECK(window.state("w[39]") == Interval::number(-2.0, 3.0));
  CHECK(about(window.of("mean"), -2.0, 3.0));

  Ranges several("state count = 0\nnext count = if count < 9 then count + 1 else 0\n"
                 "state peak = 0\nnext peak = max(peak, abs(x))\n"
                 "state low = 0\nnext low = 0.9 * low + 0.1 * x\n"
                 "state sum = 0\nnext sum = sum + dt * abs(x)\n"
                 "state seen = 0\nnext seen = if x > 10 then 1 else seen\n"
                 "state first = -5\nnext first = first * 0.5\n"
                 "state last = 5\nnext last = last * 0.5\n"
                 "state double = 1\nnext double = double * 2\n"
                 "state unknown = 0\nnext unknown = max(unknown, v)\n"
                 "out a = count\n",
                 domain);
  // it is not known to be a whole number
  CHECK(several.state("count").lo == 0.0);
  CHECK(several.state("count").hi == doctest::Approx(10.0));
  CHECK(several.state("peak") == Interval::number(0.0, 3.0));
  CHECK(several.state("low").lo == doctest::Approx(-2.0).epsilon(0.2));
  CHECK(several.state("low").hi == doctest::Approx(3.0).epsilon(0.2));
  // from some number on, what is added is lost in the rounding
  CHECK(several.state("sum").lo == 0.0);
  CHECK(several.state("sum").hi >= 0x1p53);
  CHECK(several.state("sum").isFinite());
  CHECK(several.state("seen") == Interval::of(0.0));
  CHECK(several.state("first") == Interval::number(-5.0, 0.0));
  CHECK(several.state("last") == Interval::number(0.0, 5.0));
  CHECK(several.state("double") == Interval::number(1.0, Inf));
  CHECK(several.state("unknown") == Interval::number(0.0, Inf));

  // an end that grows just beyond a power of two, the logarithm of which is rounded to that power:
  // it goes on to the next one, not to where the steps are large
  Domain beyond;
  beyond.inputs["x"] = {Interval::number(1000.0, 1024.0 + 0x1p-37)};
  Ranges slow("state s = 1000\nnext s = 0.96875 * s + 0.03125 * x\nout a = s\n", beyond);
  CHECK(slow.state("s").lo == doctest::Approx(1000.0));
  CHECK(slow.state("s").hi > 1024.0);
  CHECK(slow.state("s").hi < 2048.0);

  // a state of another run may have any value
  domain.statesFromElsewhere = true;
  Ranges foreign("state peak = 0\nnext peak = max(peak, abs(x))\nout a = max(peak, 0)\n", domain);
  CHECK(foreign.state("peak") == Interval::any());
  CHECK(foreign.of("a") == Interval::number(0.0, Inf));
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The states of a call are those that passed the checks of the one before") {
  const std::string sum = "state total = 0\nnext total = total + x\nout a = total\n";
  const Domain domain = box(Interval::number(0.0, 1.0));
  Ranges unchecked(sum, domain);
  // from some number on, one more is lost in the rounding
  CHECK(unchecked.state("total").lo == 0.0);
  CHECK(unchecked.state("total").hi >= 0x1p53);
  Ranges checked(sum + "check total <= 10, \"too much\"\n", domain);
  CHECK(checked.state("total") == Interval::number(0.0, 11.0));
}

/// A grid of an array of its own, its axes uniform or knots.
class ValuesGrid final : public df::Grid {
  public:
  ValuesGrid(std::mt19937_64& random, const df::GridDesc& desc, std::size_t dimensions, bool gaps) {
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    view_.type = random() % 2 == 0 ? df::ElementType::Float : df::ElementType::Double;
    view_.dimensions = static_cast<unsigned>(dimensions);
    view_.components = 2;
    std::size_t stride = 2;
    for (std::size_t d = 0; d < dimensions; ++d) {
      const std::size_t num = (desc.axisOf(d) == df::AxisKind::Knots ? 2 : 1) + random() % 7;
      const double first = 4 * uniform(random) - 2;
      const double delta = 0.1 + uniform(random);
      view_.min[d] = first;
      delta_[d] = delta;
      view_.deltaInv[d] = num == 1 ? 0.0 : 1.0 / delta;
      view_.num[d] = static_cast<unsigned>(num);
      view_.stride[d] = stride;
      stride *= num;
      if (desc.axisOf(d) == df::AxisKind::Knots) {
        double at = first;
        for (std::size_t k = 0; k < num; ++k) {
          knots_[d].push_back(at);
          at += 0.1 + uniform(random);
        }
        for (std::size_t k = 0; k + 1 < num; ++k) {
          inverse_[d].push_back(1.0 / (knots_[d][k + 1] - knots_[d][k]));
        }
        view_.knots[d] = knots_[d].data();
        view_.inverseSpacings[d] = inverse_[d].data();
      }
    }
    for (std::size_t k = 0; k < stride; ++k) {
      const double size = random() % 8 == 0 ? 1e6 : 1.0;
      doubles_.push_back(gaps && random() % 10 == 0 ? Nan : size * (2 * uniform(random) - 0.5));
      floats_.push_back(static_cast<float>(doubles_.back()));
    }
    view_.data = view_.type == df::ElementType::Float ? static_cast<const void*>(floats_.data())
                                                      : static_cast<const void*>(doubles_.data());
  }

  [[nodiscard]] std::size_t dimensions() const override { return view_.dimensions; }
  [[nodiscard]] std::size_t components() const override { return view_.components; }
  void geometry(df::GridGeometry& out) const override {
    out.dimensions = view_.dimensions;
    for (unsigned d = 0; d < view_.dimensions; ++d) {
      out.min[d] = view_.min[d];
      out.delta[d] = delta_[d];
      out.num[d] = view_.num[d];
    }
  }
  void sample(const double* /*x*/, double* /*out*/) const override { unused(); }
  void sampleBatch(const double* const* /*x*/,
                   std::size_t /*count*/,
                   double* const* /*out*/) const override {
    unused();
  }
  void sampleBatch(const double* const* /*x*/,
                   std::size_t /*count*/,
                   float* const* /*out*/) const override {
    unused();
  }
  [[nodiscard]] const df::ArrayView* arrayView() const override { return &view_; }

  /// Where a sample may change its nodes: the nodes of axis `d`.
  [[nodiscard]] double nodeAt(std::size_t d, std::size_t k) const {
    k %= view_.num[d];
    return knots_[d].empty() ? view_.min[d] + static_cast<double>(k) * delta_[d] : knots_[d][k];
  }
  /// And the middles between them, where the nearest one changes.
  [[nodiscard]] double middleAt(std::size_t d, std::size_t k) const {
    k %= std::max(view_.num[d], 2U) - 1;
    return 0.5 * (nodeAt(d, k) + nodeAt(d, k + 1));
  }

  private:
  static void unused() { FAIL("a lookup is written out"); }

  df::ArrayView view_;
  std::array<double, df::MaxGridDimensions> delta_{};
  std::array<std::vector<double>, df::MaxGridDimensions> knots_;
  std::array<std::vector<double>, df::MaxGridDimensions> inverse_;
  std::vector<double> doubles_;
  std::vector<float> floats_;
};

/// Which sample of a random grid lies outside the interval of its coordinates, or nothing.
inline std::string wrongSample(std::uint64_t seed, std::size_t& tight) {
  std::mt19937_64 random(seed);
  static constexpr std::array<df::Interpolation, 5> Schemes{df::Interpolation::Linear,
                                                            df::Interpolation::Nearest,
                                                            df::Interpolation::Previous,
                                                            df::Interpolation::Next,
                                                            df::Interpolation::Cubic};
  const std::size_t dimensions = 1 + random() % 3;
  df::GridDesc desc;
  desc.path = "a.nc";
  for (std::size_t d = 0; d < dimensions; ++d) {
    const bool knots = random() % 2 == 0;
    desc.axes.push_back(knots ? df::AxisKind::Knots : df::AxisKind::Uniform);
    desc.interpolations.push_back(Schemes[random() % Schemes.size()]);
  }
  desc.boundaries.assign(dimensions, df::BoundaryMode::Clamp);
  auto grid = std::make_unique<ValuesGrid>(random, desc, dimensions, seed % 16 == 0);
  const ValuesGrid& own = *grid;
  SampleBounds samples(desc, own.arrayView());
  REQUIRE(samples.known());

  Program program;
  const GridId id = program.internGrid(desc);
  std::vector<NodeId> at;
  for (std::size_t d = 0; d < dimensions; ++d) {
    program.addInput("x" + std::to_string(d), reader::scripting::DataType::F64);
    at.push_back(program.arena().field("x" + std::to_string(d)));
  }
  for (std::int32_t c = 0; c < 2; ++c) {
    program.addOutput("v" + std::to_string(c),
                      reader::scripting::DataType::F64,
                      program.arena().lookup(id, c, at));
  }
  df::GridStore store;
  store.injectForTesting(store.intern(desc), std::move(grid));

  constexpr std::size_t Points = 40;
  std::uniform_real_distribution<double> uniform(-0.2, 1.2);
  for (int round = 0; round < 12; ++round) {
    std::vector<Interval> ranges;
    std::vector<double> coordinates;
    for (std::size_t d = 0; d < dimensions; ++d) {
      const auto end = [&] {
        const double node = random() % 4 == 0 ? own.middleAt(d, random()) : own.nodeAt(d, random());
        switch (random() % 4) {
        case 0:
          return node;
        case 1:
          return random() % 2 == 0 ? std::nextafter(node, Inf) : std::nextafter(node, -Inf);
        default:
          return own.nodeAt(d, 0) + uniform(random) * (own.nodeAt(d, 6) - own.nodeAt(d, 0) + 0.1);
        }
      };
      const double a = end();
      const double b = random() % 4 == 0 ? a : end();
      const Interval range{.lo = std::min(a, b), .hi = std::max(a, b), .nan = random() % 8 == 0};
      ranges.push_back(random() % 32 == 0 ? Interval::any() : range);
      for (std::size_t p = 0; p < Points; ++p) {
        const double node = random() % 4 == 0 ? own.middleAt(d, random()) : own.nodeAt(d, random());
        const double between = range.lo + (range.hi - range.lo) * (uniform(random) + 0.2) / 1.4;
        double coordinate = std::clamp(between, range.lo, range.hi);
        if (range.nan && p % 8 == 0) {
          coordinate = Nan;
        } else if (p % 8 == 1 || p % 8 == 2) {
          coordinate = p % 8 == 1 ? range.lo : range.hi;
        } else if (p % 4 == 3 && range.holds(node)) {
          coordinate = node;
        }
        coordinates.push_back(coordinate);
      }
    }
    const auto values = interpretValues(program, store, coordinates, Points);
    for (std::int32_t c = 0; c < 2; ++c) {
      std::size_t cost = 0;
      const Interval interval = samples.sample(c, ranges, cost);
      Interval seen = Interval::none();
      for (std::size_t p = 0; p < Points; ++p) {
        const double value = values[static_cast<std::size_t>(c) * Points + p];
        seen = hull(seen, Interval::of(value));
        if (!interval.holds(value)) {
          return "a sample is " + std::to_string(value) + ", not in " + interval.text();
        }
      }
      tight += interval.isFinite() && interval.hi - interval.lo <= 2 * (seen.hi - seen.lo) + 1e-9
                   ? 1
                   : 0;
    }
  }
  return {};
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "The samples of a grid lie in the interval of its nodes around the coordinates") {
  std::size_t tight = 0;
  constexpr std::uint64_t Grids = 400;
  for (std::uint64_t seed = 1; seed <= Grids; ++seed) {
    CAPTURE(seed);
    REQUIRE(wrongSample(seed, tight) == "");
  }
  // and that is no wider than twice what the samples show, of more than half of them
  CHECK(tight > Grids * 12);
}

TEST_CASE_FIXTURE(SubnormalNumbers, "A sample between equal values may be a rounding off") {
  df::GridSpec spec;
  spec.kind = "inline";
  spec.components = {"rho"};
  spec.interpolation = {"linear"};
  spec.boundary = {"clamp"};
  spec.knots = {{0.0, 0.3, 1.0}, {0.0, 0.7, 1.0}};
  spec.values.assign(9, 0.1);
  const df::GridDesc desc = df::gridDescOf(spec);
  Program program;
  const GridId id = program.internGrid(desc);
  program.addInput("x", reader::scripting::DataType::F64);
  program.addInput("y", reader::scripting::DataType::F64);
  program.addOutput(
      "rho",
      reader::scripting::DataType::F64,
      program.arena().lookup(id, 0, {program.arena().field("x"), program.arena().field("y")}));
  df::GridStore store;
  static_cast<void>(store.intern(desc));
  constexpr std::size_t Points = 1000;
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937_64 random(1);
  std::uniform_real_distribution<double> uniform(0.0, 1.0);
  std::vector<double> coordinates;
  coordinates.reserve(2 * Points);
  for (std::size_t k = 0; k < 2 * Points; ++k) {
    coordinates.push_back(uniform(random));
  }
  const auto values = interpretValues(program, store, coordinates, Points);
  std::size_t cost = 0;
  const Interval sampled =
      SampleBounds(desc, nullptr)
          .sample(0, {Interval::number(0.0, 1.0), Interval::number(0.0, 1.0)}, cost);
  CHECK(about(sampled, 0.1, 0.1));
  std::size_t off = 0;
  for (const double value : values) {
    off += value == 0.1 ? 0 : 1;
    REQUIRE(sampled.holds(value));
  }
  CHECK(off > 0);
}

TEST_CASE_FIXTURE(SubnormalNumbers,
                  "A cubic sample between knots leaves the values of its nodes as far as it can") {
  // the values jump in a cell of 1, and the cells around it have the length `length`: with s the
  // place in the cell after the jump, a sample is length^2 / (1 + length) s (1 - s)^2 above it
  for (const double length : {1.0, 0.25, 10.0}) {
    CAPTURE(length);
    df::GridSpec spec;
    spec.kind = "inline";
    spec.components = {"v"};
    spec.interpolation = {"cubic"};
    spec.boundary = {"clamp"};
    spec.knots = {{-2 * length, -length, 0, 1, 1 + length, 1 + 2 * length}};
    spec.values = {0, 0, 0, 1, 1, 1};
    const df::GridDesc desc = df::gridDescOf(spec);
    SampleBounds samples(desc, nullptr);
    std::size_t cost = 0;
    const Interval cell = Interval::number(1, 1 + length);
    const Interval after = samples.sample(0, {cell}, cost);

    Program program;
    program.addInput("x", reader::scripting::DataType::F64);
    program.addOutput(
        "v",
        reader::scripting::DataType::F64,
        program.arena().lookup(program.internGrid(desc), 0, {program.arena().field("x")}));
    df::GridStore store;
    static_cast<void>(store.intern(desc));
    constexpr std::size_t Points = 301;
    std::vector<double> x;
    x.reserve(Points);
    for (std::size_t k = 0; k < Points; ++k) {
      x.push_back(1 + length * static_cast<double>(k) / static_cast<double>(Points - 1));
    }
    const auto values = interpretValues(program, store, x, Points);
    const double highest = *std::ranges::max_element(values);
    CHECK(highest == doctest::Approx(1 + length * length / (1 + length) * 4 / 27).epsilon(1e-4));
    for (const double value : values) {
      REQUIRE(after.holds(value));
    }
    // the bound is that of the weights, a quarter for 4/27, whichever end the jump is at: a half
    // for the end where the next cell is as long
    CHECK(after.hi == doctest::Approx(1 + std::max(length * length / (1 + length), 0.5) / 4));
    // beside the jump there is none of it: the cells at the ends are linear
    CHECK(samples.sample(0, {Interval::number(1 + length, 9 * length)}, cost).hi ==
          doctest::Approx(1));
  }
}

TEST_CASE_FIXTURE(SubnormalNumbers, "The samples of a table are those of its nodes, no more") {
  df::GridSpec spec;
  spec.kind = "inline";
  spec.components = {"rho", "mu"};
  spec.interpolation = {"linear"};
  spec.boundary = {"clamp"};
  spec.knots = {{-3000, -2000, -1000}};
  spec.values = {3000, 40, 2700, 20, 2600, 10};
  std::size_t cost = 0;
  SampleBounds linear(df::gridDescOf(spec), nullptr);
  REQUIRE(linear.known());
  // between two nodes, up to a node, and beyond them
  CHECK(about(linear.sample(0, {Interval::number(-1900, -1100)}, cost), 2600, 2700));
  CHECK(about(linear.sample(0, {Interval::number(-3000, -2000)}, cost), 2700, 3000));
  CHECK(about(linear.sample(1, {Interval::number(-5000, 0)}, cost), 10, 40));
  CHECK(about(linear.sample(1, {Interval::number(0, 10)}, cost), 10, 20));
  // a NaN is at the lower end
  CHECK(about(linear.sample(1, {Interval::undefined()}, cost), 20, 40));
  CHECK(linear.sample(1, {Interval::none()}, cost).isNone());
  CHECK(linear.sample(2, {Interval::number(0, 10)}, cost) == Interval::any());
  CHECK(linear.knotInside(0, Interval::number(-2500, 0)) == -1000.0);
  CHECK(linear.knotInside(0, Interval::number(-2000, -1000)) == -2000.0);
  CHECK(linear.knotInside(0, Interval::number(-1000, 0)) == -1000.0);
  CHECK_FALSE(linear.knotInside(0, Interval::number(-999, 0)).has_value());
  CHECK_FALSE(linear.knotInside(0, Interval::of(-1000)).has_value());

  spec.interpolation = {"previous"};
  SampleBounds previous(df::gridDescOf(spec), nullptr);
  CHECK(previous.sample(0, {Interval::number(-2000, -1500)}, cost) == Interval::number(2700, 3000));
  CHECK(previous.sample(0, {Interval::number(-1999, -1000)}, cost) == Interval::of(2700));
  spec.interpolation = {"next"};
  SampleBounds next(df::gridDescOf(spec), nullptr);
  CHECK(next.sample(0, {Interval::number(-2999, -2000)}, cost) == Interval::of(2700));

  // the nearest node changes in the middle, where the upper one begins; a part is cut before it
  spec.interpolation = {"nearest"};
  SampleBounds nearest(df::gridDescOf(spec), nullptr);
  const double before = std::nextafter(-1500.0, -Inf);
  CHECK(nearest.sample(0, {Interval::number(-2500, before)}, cost) == Interval::of(2700));
  CHECK(nearest.sample(0, {Interval::number(-1500, 0)}, cost) == Interval::of(2600));
  CHECK(nearest.sample(0, {Interval::undefined()}, cost) == Interval::of(3000));
  CHECK(nearest.knotInside(0, Interval::number(-2100, -1100)) == before);
  CHECK(nearest.knotInside(0, Interval::number(-9000, 0)) == before);
  CHECK(nearest.knotInside(0, Interval::number(-9000, -1600)) == std::nextafter(-2500.0, -Inf));
  CHECK_FALSE(nearest.knotInside(0, Interval::number(-2500, before)).has_value());

  // of a file that is not there, and of a window that does not hold all of it, nothing is known
  df::GridDesc file;
  file.path = "a.nc";
  SampleBounds missing(file, nullptr);
  CHECK_FALSE(missing.known());
  CHECK(missing.sample(0, {Interval::of(0)}, cost) == Interval::any());
  // NOLINTNEXTLINE(bugprone-random-generator-seed)
  std::mt19937_64 random(1);
  const ValuesGrid grid(random, file, 1, false);
  df::ArrayView window = *grid.arrayView();
  CHECK(SampleBounds(file, &window).known());
  window.after[0] = 1;
  CHECK_FALSE(SampleBounds(file, &window).known());
}

} // namespace seissol::expr::test::bounds
