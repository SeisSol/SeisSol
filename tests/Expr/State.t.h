// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Core.h"
#include "Expr/Program.h"
#include "Expr/Record.h"
#include "Expr/Rewrite.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "TestHelper.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

namespace seissol::expr::test {

namespace df = reader::datafield;
using reader::scripting::DataTable;
using reader::scripting::Direction;

inline bool hasInput(const Program& program, const std::string& name) {
  return std::any_of(program.inputs().begin(), program.inputs().end(), [&](const VarSpec& v) {
    return v.name == name;
  });
}

TEST_SUITE("ExprState") {

  TEST_CASE("a state is declared, given its next value and not an input") {
    const Program program = compileSderivModule(
        "in v1, v2\n"
        "state pgv = 0.0\n"
        "def now = max(pgv, sqrt(v1*v1 + v2*v2))\nnext pgv = now\nout pgv = now\n");
    REQUIRE(program.state().size() == 1);
    CHECK(program.state()[0].name == "pgv");
    CHECK(program.state()[0].initial == 0.0);
    REQUIRE(program.outputs().size() == 1);
    CHECK(program.outputs()[0].name == "pgv");
    // the same name is state and output: one root for both
    CHECK(program.roots()[0] == program.state()[0].root);
    CHECK_FALSE(hasInput(program, "pgv"));
    CHECK(hasInput(program, "v1"));
  }

  TEST_CASE("a state is no output by itself, and what its next value reads are inputs") {
    const Program program = compileSderivModule("in window, window2\n"
                                                "state last = -1.0\n"
                                                "out def fresh = lt(last, window)\n"
                                                "next last = window2\n");
    REQUIRE(program.state().size() == 1);
    CHECK(program.state()[0].initial == -1.0);
    REQUIRE(program.outputs().size() == 1);
    CHECK(program.outputs()[0].name == "fresh");
    CHECK(hasInput(program, "window"));
    // read by the update only
    CHECK(hasInput(program, "window2"));
  }

  TEST_CASE("state declarations are checked") {
    const auto rejects = [](const std::string& source, const std::string& fragment) {
      CAPTURE(source);
      bool thrown = false;
      try {
        static_cast<void>(compileSderivModule(source));
      } catch (const SderivError& error) {
        thrown = true;
        const std::string message = error.what();
        CAPTURE(message);
        CHECK(message.find(fragment) != std::string::npos);
      }
      CHECK(thrown);
    };
    rejects("state a = 0.0\nout def b = a\n", "never updated");
    rejects("state a = 0.0\nout def b = a\n", "its next value is `next a = ...`");
    rejects("state a = 0.0\nstate a = 1.0\nnext a = a\nout u = a\n", "duplicate state");
    rejects("state a = 0.0\nnext a = 1.0\nnext a = a\nout u = a\n",
            "the next value of the state `a` is given twice");
    rejects("next a = 1.0\nout u = 1.0\n", "`a` is none");
    // a definition is something else, with parameters or without, an output or not
    const std::string definition = "`a` is a state and a definition; the next value of a state is "
                                   "`next a = ...`, and an output "
                                   "of its name `out a = ...`";
    rejects("state a = 0.0\ndef a = 1.0\nout b = a\n", definition);
    rejects("state a = 0.0\nnext a = 1.0\nout def a = a\n", definition);
    rejects("state a = 0.0\nnext a = 1.0\ndef a(v) = v\nout b = a(1.0)\n", definition);
    // a state may have the name of a function, which a call of the name still is
    CHECK_NOTHROW(static_cast<void>(compileSderivModule(
        "state sqrt = 0.0\ndef now = sqrt(4.0)\nnext sqrt = now\nout sqrt = now\n")));
  }

  TEST_CASE("a maximum over time is a state per point") {
    const Program program = compileSderivModule("in v1, v2, v3\nstate pgv = 0.0\n"
                                                "def now = max(pgv, sqrt(v1*v1 + v2*v2 + v3*v3))\n"
                                                "next pgv = now\nout pgv = now\n");
    constexpr std::size_t NumPoints = 6;
    constexpr std::size_t Calls = 5;

    for (const auto backend : {BackendKind::Interpreter, BackendKind::RtcCpu}) {
      CAPTURE(name(backend));
      std::vector<double> v1(NumPoints);
      std::vector<double> v2(NumPoints);
      std::vector<double> v3(NumPoints);
      std::vector<double> pgv(NumPoints, -1.0);
      DataTable table(NumPoints);
      table.bindViewConst<double>("v1", Direction::In, v1.data());
      table.bindViewConst<double>("v2", Direction::In, v2.data());
      table.bindViewConst<double>("v3", Direction::In, v3.data());
      table.bindView<double>("pgv", Direction::Out, pgv.data());
      Binding binding = Binding::bind(program, table);
      df::GridStore store;
      BackendOptions options;
      options.preferred = backend;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);

      std::vector<double> reference(NumPoints, 0.0);
      for (std::size_t call = 0; call < Calls; ++call) {
        for (std::size_t p = 0; p < NumPoints; ++p) {
          const double phase = 0.9 * static_cast<double>(call) + 0.4 * static_cast<double>(p);
          v1[p] = std::sin(phase);
          v2[p] = 0.5 * std::cos(2.0 * phase);
          v3[p] = 0.1 * static_cast<double>(call) - 0.2;
          reference[p] =
              std::fmax(reference[p], std::sqrt(v1[p] * v1[p] + v2[p] * v2[p] + v3[p] * v3[p]));
        }
        kernel->run(table);
        for (std::size_t p = 0; p < NumPoints; ++p) {
          CAPTURE(call);
          CAPTURE(p);
          CHECK(pgv[p] == doctest::Approx(reference[p]).epsilon(1e-15));
        }
      }
    }
  }

  TEST_CASE("a window maximum restarts itself through a stride-0 counter") {
    // The counter is a variable of the consumer, bound once as a stride-0 view: the next call
    // sees its new value without a rebind. The restart rule lives in the model.
    const Program program = compileSderivModule(
        "in window, v\n"
        "state last = -1.0\n"
        "state peak = 0.0\n"
        "def fresh = lt(last, window)\n"
        "def now_peak = select(fresh, v, max(peak, v))\nnext peak = now_peak\nout peak = now_peak\n"
        "def now_last = window\nnext last = now_last\nout last = now_last\n");
    double window = 0.0;
    double v = 0.0;
    double peak = -1.0;
    double last = -1.0;
    DataTable table(1);
    table.bindViewConst<double>("window", Direction::In, &window, 0);
    table.bindViewConst<double>("v", Direction::In, &v, 0);
    table.bindView<double>("peak", Direction::Out, &peak);
    table.bindView<double>("last", Direction::Out, &last);
    Binding binding = Binding::bind(program, table);
    df::GridStore store;
    const auto kernel = makeKernel(program, binding, store, {});
    kernel->precompute(table);

    const auto step = [&](double value) {
      v = value;
      kernel->run(table);
      return peak;
    };
    CHECK(step(3.0) == 3.0);
    CHECK(step(7.0) == 7.0);
    CHECK(step(2.0) == 7.0);
    window = 1.0;
    CHECK(step(1.0) == 1.0); // restarted, not 7
    CHECK(step(4.0) == 4.0);
    CHECK(last == 1.0);
  }

  TEST_CASE("a state the table keeps lies where the table put it") {
    // Two states, one of them updated by a plain definition, kept per cell of a gathered subset
    // of two layers whose bases move per call -- [state][point][simulation] in a cell, as a
    // solver's storage holds them -- against the same program with the states in the Binding.
    const Program program =
        compileSderivModule("in v, w\n"
                            "state peak = -1.0\n"
                            "state total = 0.5\n"
                            "def now = max(peak, v)\nnext peak = now\nout peak = now\n"
                            "out def ratio = total / (1.0 + abs(peak))\n"
                            "next total = total + v * w\n");
    constexpr std::size_t Rows = 3;
    constexpr std::size_t States = 2;
    constexpr std::size_t Simulations = 2;
    constexpr std::size_t Simulation = 1;
    constexpr std::size_t CellValues = States * Rows * Simulations;
    constexpr std::size_t LayerCells = 5;
    // the point set: three cells of the first layer, then two of the second
    const std::vector<std::uint32_t> cellIndex = {4, 1, 3, 0, 2};
    constexpr std::size_t FirstLayerCells = 3;
    constexpr std::size_t NumPoints = 5 * Rows;
    constexpr double Unused = 1234.5;

    std::vector<double> v(NumPoints);
    std::vector<double> w(NumPoints);
    const auto setInputs = [&](std::size_t call) {
      for (std::size_t p = 0; p < NumPoints; ++p) {
        v[p] = std::sin(0.7 * static_cast<double>(call) + 0.3 * static_cast<double>(p));
        w[p] = 0.25 * static_cast<double>((p + call) % 4) - 0.4;
      }
    };

    for (const auto backend : {BackendKind::Interpreter, BackendKind::RtcCpu}) {
      CAPTURE(name(backend));
      // the reference: the states in the Binding
      std::vector<double> peakReference(NumPoints);
      std::vector<double> ratioReference(NumPoints);
      DataTable referenceTable(NumPoints);
      referenceTable.bindViewConst<double>("v", Direction::In, v.data());
      referenceTable.bindViewConst<double>("w", Direction::In, w.data());
      referenceTable.bindView<double>("peak", Direction::Out, peakReference.data());
      referenceTable.bindView<double>("ratio", Direction::Out, ratioReference.data());
      Binding referenceBinding = Binding::bind(program, referenceTable);
      CHECK_FALSE(referenceBinding.stateKept(0));
      df::GridStore store;
      BackendOptions interpreted;
      interpreted.preferred = BackendKind::Interpreter;
      const auto reference = makeKernel(program, referenceBinding, store, interpreted);
      reference->precompute(referenceTable);

      // two layers of cells; the states of the simulation not evaluated stay as they are
      std::vector<std::vector<double>> layers(2,
                                              std::vector<double>(LayerCells * CellValues, Unused));
      for (auto& layer : layers) {
        for (std::size_t cell = 0; cell < LayerCells; ++cell) {
          for (std::size_t s = 0; s < States; ++s) {
            for (std::size_t row = 0; row < Rows; ++row) {
              layer[cell * CellValues + (s * Rows + row) * Simulations + Simulation] =
                  program.state()[s].initial;
            }
          }
        }
      }
      const auto stateBase = [&](std::size_t layer, std::size_t s) {
        return layers[layer].data() + s * Rows * Simulations + Simulation;
      };

      std::vector<double> peak(NumPoints);
      std::vector<double> ratio(NumPoints);
      DataTable table(NumPoints);
      table.bindViewConst<double>("v", Direction::In, v.data());
      table.bindViewConst<double>("w", Direction::In, w.data());
      table.bindView<double>("peak", Direction::Out, peak.data());
      table.bindView<double>("ratio", Direction::Out, ratio.data());
      for (std::size_t s = 0; s < States; ++s) {
        table.bindState<double>(program.state()[s].name,
                                stateBase(0, s),
                                Rows,
                                CellValues,
                                Simulations,
                                cellIndex.data());
      }
      Binding binding = Binding::bind(program, table);
      CHECK(binding.stateKept(0));
      CHECK(binding.stateKept(1));
      BackendOptions options;
      options.preferred = backend;
      options.quiet = true;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);

      for (std::size_t call = 0; call < 4; ++call) {
        CAPTURE(call);
        setInputs(call);
        reference->run(referenceTable);
        // a call per layer, with the state bases of its layer
        for (std::size_t layer = 0; layer < 2; ++layer) {
          std::array<void*, States> bases{stateBase(layer, 0), stateBase(layer, 1)};
          KernelArgs args;
          args.states = bases.data();
          args.stateCount = bases.size();
          args.first = layer == 0 ? 0 : FirstLayerCells * Rows;
          args.count = (layer == 0 ? FirstLayerCells : 5 - FirstLayerCells) * Rows;
          kernel->run(args);
        }
        CHECK(unit_test::bitwiseEqual(peak.data(), peakReference.data(), NumPoints));
        CHECK(unit_test::bitwiseEqual(ratio.data(), ratioReference.data(), NumPoints));
      }

      // the states lie where the table put them, as the Binding keeps its own
      for (std::size_t point = 0; point < NumPoints; ++point) {
        const std::size_t element = point / Rows;
        const std::size_t layer = element < FirstLayerCells ? 0 : 1;
        const std::size_t cell = cellIndex[element];
        for (std::size_t s = 0; s < States; ++s) {
          const double kept = stateBase(layer, s)[cell * CellValues + (point % Rows) * Simulations];
          const double own = static_cast<const double*>(referenceBinding.stateBase(s))[point];
          CHECK(unit_test::bitwiseEqual(kept, own));
        }
      }
      // and nothing else was touched
      for (std::size_t layer = 0; layer < 2; ++layer) {
        for (std::size_t i = 0; i < layers[layer].size(); ++i) {
          if (i % Simulations != Simulation) {
            CHECK(layers[layer][i] == Unused);
          }
        }
        // the cells outside the point set keep their initial state
        const std::size_t untouched = layer == 0 ? 0 : 1;
        CHECK(layers[layer][untouched * CellValues + Simulation] == program.state()[0].initial);
      }
    }
  }

  TEST_CASE("a state kept by the table is checked") {
    const Program program = compileSderivModule(
        "in v\nstate peak = 0.0\ndef now = max(peak, v)\nnext peak = now\nout peak = now\n");
    std::vector<double> v(4);
    std::vector<double> peak(4);
    std::vector<double> storage(8);
    std::vector<float> narrow(8);
    const auto bind = [&](const std::function<void(DataTable&)>& keep) {
      DataTable table(4);
      table.bindViewConst<double>("v", Direction::In, v.data());
      table.bindView<double>("peak", Direction::Out, peak.data());
      keep(table);
      return Binding::bind(program, table);
    };
    CHECK_NOTHROW(
        bind([&](DataTable& table) { table.bindState<double>("peak", storage.data(), 2, 2, 1); }));
    // in another type than the program computes in
    CHECK_THROWS_AS(
        bind([&](DataTable& table) { table.bindState<float>("peak", narrow.data(), 2, 2, 1); }),
        std::invalid_argument);
    // per cell of points that do not divide the point set
    CHECK_THROWS_AS(
        bind([&](DataTable& table) { table.bindState<double>("peak", storage.data(), 3, 3, 1); }),
        std::invalid_argument);
    // twice
    CHECK_THROWS_AS(bind([&](DataTable& table) {
                      table.bindState<double>("peak", storage.data(), 2, 2, 1);
                      table.bindState<double>("peak", storage.data(), 2, 2, 1);
                    }),
                    std::invalid_argument);
    // a state the program does not declare is not an error, like an extra column
    CHECK_NOTHROW(
        bind([&](DataTable& table) { table.bindState<double>("other", storage.data(), 2, 2, 1); }));
  }

  TEST_CASE("the fingerprint of a state: its updates and what they read, by name, nothing else") {
    const auto of = [](const std::string& text) {
      return stateFingerprintText(compileSderivModule(text));
    };
    const std::string base = of(
        "in v1, dt, v2\n"
        "state u = 0.0\ndef now = u + v1 * dt\nnext u = now\nout u = now\nout def w = 2.0 * v2\n");
    CHECK(base.size() == 16);
    // another output, inputs in another order, comments: the same state
    CHECK(of("in v3, v2, v1, dt\nstate u = 0.0\n"
             "out def w = 3.0 * v3 + v2\ndef now = u + v1 * dt\n"
             "next u = now\nout u = now\n") == base);
    CHECK(of("in v1, dt\n# the displacement\n\nstate u = 0.0\n# summed\n"
             "def now = u + v1 * dt\nnext u = now\nout u = now\n") == base);
    // another quantity, initial value, update or name: another state
    CHECK(of("in v2, dt\nstate u = 0.0\ndef now = u + v2 * dt\nnext u = now\nout u = now\n") !=
          base);
    CHECK(of("in v1, dt\nstate u = 1.0\ndef now = u + v1 * dt\nnext u = now\nout u = now\n") !=
          base);
    CHECK(
        of("in v1, dt\nstate u = 0.0\ndef now = u + 2.0 * v1 * dt\nnext u = now\nout u = now\n") !=
        base);
    CHECK(of("in v1, dt\nstate s = 0.0\ndef now = s + v1 * dt\nnext s = now\nout s = now\n") !=
          base);
    // a state that another one reads belongs to it
    const std::string two = of("in v1\nstate a = 0.0\nstate b = 0.0\ndef now = a + b\n"
                               "next a = now\nout a = now\nnext b = v1\n");
    CHECK(two != of("in v2\nstate a = 0.0\nstate b = 0.0\ndef now = a + b\n"
                    "next a = now\nout a = now\nnext b = v2\n"));
    CHECK(of("in v2\nout def w = 2.0 * v2\n").empty());
  }

  TEST_CASE("what a state depends on, as a program and in the normal form") {
    const Program program =
        compileSderivModule("in v1, v2\nstate pgv = 0.0\ndef now = max(pgv, abs(v1))\n"
                            "next pgv = now\nout pgv = now\nout def w = 2.0 * v2\n");
    const Program part = stateOf(program);
    CHECK(part.outputs().empty());
    REQUIRE(part.state().size() == 1);
    CHECK(part.state()[0].name == "pgv");
    CHECK(hasInput(part, "v1"));
    CHECK_FALSE(hasInput(part, "v2"));
    const Program read = loadCore(stateDefinitionsOf(program), "");
    CHECK(read.outputs().empty());
    REQUIRE(read.state().size() == 1);
    CHECK(stateFingerprintText(read) == stateFingerprintText(program));
  }

  TEST_CASE("in two kernels: the states after every step, the outputs when written") {
    // peaks along angles, their median and maximum, and a sum over time: the outputs read the
    // states only through their next values
    const Program program =
        compileSderivModule("in v1, v2, dt\n"
                            "import motion\n"
                            "def angles = motion.angles(8)\n"
                            "state peak = [0 for k in angles]\n"
                            "def now = max(peak, motion.rotated(v1, v2, angles))\n"
                            "next peak = now\n"
                            "state f = 0.0\n"
                            "def g = f + v1 * dt\n"
                            "next f = g\n"
                            "out def rotd50 = motion.rotd50(now)\n"
                            "out def rotd100 = max(now)\n"
                            "out def sum = 2.0 * g + v2\n");
    const Program steps = stateOf(program);
    const auto writes = outputsOfStates(program);
    REQUIRE(writes.has_value());
    CHECK(steps.outputs().empty());
    CHECK(writes.value().state().size() == program.state().size());
    CHECK(writes.value().outputs().size() == program.outputs().size());
    // the outputs do not read dt, and their kernel writes no state back
    CHECK(std::none_of(writes.value().inputs().begin(),
                       writes.value().inputs().end(),
                       [](const VarSpec& input) { return input.name == "dt"; }));
    CHECK(lower(writes.value()).run().persistent.empty());

    constexpr std::size_t NumPoints = 5;
    constexpr std::size_t Calls = 7;
    for (const auto backend : {BackendKind::Interpreter, BackendKind::RtcCpu}) {
      CAPTURE(name(backend));
      std::vector<double> v1(NumPoints);
      std::vector<double> v2(NumPoints);
      double dt = 0.0;
      std::vector<double> once(3 * NumPoints);
      std::vector<double> twice(3 * NumPoints);
      // the states of the two kernels, in the table, which both read
      std::vector<double> states;
      for (const auto& state : program.state()) {
        states.insert(states.end(), NumPoints, state.initial);
      }
      const auto bind = [&](DataTable& table, std::vector<double>& out, bool withStates) {
        table.bindViewConst<double>("v1", Direction::In, v1.data());
        table.bindViewConst<double>("v2", Direction::In, v2.data());
        table.bindViewConst<double>("dt", Direction::In, &dt, 0);
        table.bindView<double>("rotd50", Direction::Out, out.data());
        table.bindView<double>("rotd100", Direction::Out, out.data() + NumPoints);
        table.bindView<double>("sum", Direction::Out, out.data() + 2 * NumPoints);
        if (withStates) {
          for (std::size_t s = 0; s < program.state().size(); ++s) {
            table.bindState<double>(
                program.state()[s].name, states.data() + s * NumPoints, 1, 1, 1, nullptr);
          }
        }
      };
      DataTable plainTable(NumPoints);
      bind(plainTable, once, false);
      DataTable splitTable(NumPoints);
      bind(splitTable, twice, true);
      Binding plainBinding = Binding::bind(program, plainTable);
      Binding stepBinding = Binding::bind(steps, splitTable);
      Binding writeBinding = Binding::bind(writes.value(), splitTable);
      df::GridStore store;
      BackendOptions options;
      options.preferred = backend;
      const auto plain = makeKernel(program, plainBinding, store, options);
      const auto step = makeKernel(steps, stepBinding, store, options);
      const auto write = makeKernel(writes.value(), writeBinding, store, options);
      plain->precompute(plainTable);
      step->precompute(splitTable);
      write->precompute(splitTable);

      for (std::size_t call = 0; call < Calls; ++call) {
        CAPTURE(call);
        dt = 0.01 * static_cast<double>(call + 1);
        for (std::size_t p = 0; p < NumPoints; ++p) {
          const double phase = 0.7 * static_cast<double>(call) + 0.3 * static_cast<double>(p);
          v1[p] = std::sin(phase) * static_cast<double>(p + 1);
          v2[p] = std::cos(1.3 * phase) - 0.25;
        }
        plain->run(plainTable);
        // a step computes no output
        const std::vector<double> before(twice.begin(), twice.end());
        step->run(splitTable);
        CHECK(unit_test::bitwiseEqual(before.data(), twice.data(), twice.size()));
        if (call % 3 == 2 || call + 1 == Calls) {
          // written now and then: the outputs of the last step, to the bit, and twice the same
          for (int again = 0; again < 2; ++again) {
            write->run(splitTable);
            CHECK(unit_test::bitwiseEqual(once.data(), twice.data(), once.size()));
          }
        }
      }
    }

    // an output that reads the previous value of a state cannot wait for the write
    CHECK_FALSE(outputsOfStates(compileSderivModule(
                                    "in v1\n"
                                    "state s = 0.0\ndef now = s + v1\nnext s = now\nout s = now\n"
                                    "out def before = 2.0 * s\n"))
                    .has_value());
    // without state, there is nothing to stage
    CHECK_FALSE(outputsOfStates(compileSderivModule("in v1\nout def u = 2.0 * v1\n")).has_value());
  }

  TEST_CASE("in two kernels, the steps test the checks") {
    const std::string script = "in v1, v2, w\nstate pgv = 0.0\ndef now = max(pgv, abs(v1))\n"
                               "next pgv = now\nout pgv = now\nout def u = 2.0 * now * v2\n";
    const Program program =
        compileSderivModule(script + "check now + w < 10, \"a plausible peak\"\n");
    REQUIRE(program.checks().size() == 1);
    // the update, and the check with what it reads and where it stands
    const Program steps = stepsOf(program);
    CHECK(steps.outputs().empty());
    CHECK(steps.state().size() == 1);
    REQUIRE(steps.checks().size() == 1);
    CHECK(steps.checks()[0].message == "a plausible peak");
    CHECK(firstCheckText(steps) == firstCheckText(program));
    CHECK(firstCheckText(steps).find("(from 7:") != std::string::npos);
    CHECK(hasInput(steps, "w"));
    CHECK_FALSE(hasInput(steps, "v2"));
    // the outputs, when they are written, come after a step that has tested it
    const auto writes = outputsOfStates(program);
    REQUIRE(writes.has_value());
    CHECK(writes.value().checks().empty());
    CHECK(hasInput(writes.value(), "v2"));
    CHECK_FALSE(hasInput(writes.value(), "w"));
    // and it is no part of what the states mean, which a checkpoint keeps with them
    CHECK(stateOf(program).checks().empty());
    CHECK(stateFingerprintText(program) == stateFingerprintText(compileSderivModule(script)));
  }

  TEST_CASE("a program keeps the interval of its calls, which its parts do not have") {
    const std::string script = "in v1, x\nstate s = 0\ndef now = max(s, abs(v1))\nnext s = now\n"
                               "out s = now\nout w = v1 * x\n";
    Program program = compileSderivModule("every 0.1\n" + script);
    REQUIRE(program.callInterval() == 0.1);
    CHECK(typed(program).callInterval() == 0.1);
    CHECK(stateOf(program).callInterval() == 0.1);
    substituteChannels(program, {{"x", [](Arena& arena) { return arena.konst(2.0); }}});
    CHECK_FALSE(hasInput(program, "x"));
    CHECK(program.callInterval() == 0.1);
    // who runs these says when
    CHECK_FALSE(stepsOf(program).callInterval().has_value());
    // and a consumer that runs all of it whenever it likes does not get a kernel of it
    std::vector<double> values(3, 0.0);
    DataTable table(1);
    table.bindViewConst<double>("v1", Direction::In, values.data());
    table.bindView<double>("s", Direction::Out, values.data() + 1);
    table.bindView<double>("w", Direction::Out, values.data() + 2);
    Binding binding = Binding::bind(program, table);
    df::GridStore store;
    CHECK_THROWS_AS(static_cast<void>(makeKernel(program, binding, store, {})),
                    std::invalid_argument);
    CHECK_FALSE(outputsOfStates(holdingOutputs(program, [](const std::string&) { return false; }))
                    .value()
                    .callInterval()
                    .has_value());

    // a program of two intervals is none
    const auto called = [](const std::string& interval, const std::string& output) {
      return compileSderivModule("in v1\n" + interval + "out " + output + " = v1\n");
    };
    CHECK(mergePrograms(called("every 2\n", "a"), called("every 2\n", "b")).callInterval() == 2);
    CHECK_THROWS_AS(
        static_cast<void>(mergePrograms(called("every 2\n", "a"), called("every 3\n", "b"))),
        std::invalid_argument);
    CHECK_THROWS_AS(static_cast<void>(mergePrograms(called("every 2\n", "a"), called("", "b"))),
                    std::invalid_argument);

    // what a checkpoint compares is the state, whose cadence it has on its own; what it says of
    // the state has the interval
    CHECK(stateFingerprintText(compileSderivModule("every 0.1\n" + script)) ==
          stateFingerprintText(compileSderivModule(script)));
    CHECK(stateDefinitionsOf(compileSderivModule("every 0.1\n" + script)).find("\nevery 0.1\n") !=
          std::string::npos);
  }

  TEST_CASE("outputs that keep the values of the last call, as states") {
    const auto lasting = [](const std::string& name) { return name == "x" || name == "t"; };
    const auto namesOf = [](const Program& program) {
      std::vector<std::string> names;
      for (const auto& state : program.state()) {
        names.push_back(state.name);
      }
      return names;
    };
    // of the next values of states, and otherwise of what lasts: as they are
    const Program peaks = compileSderivModule(
        "in v1, v2, x, t\nstate p = 0\nstate q = 0\nnext p = max(p, v1)\nnext q = max(q, v2)\n"
        "out p = max(p, v1)\nout both = max(p, v1) + max(q, v2) * x\nout at = max(p, v1) * t\n");
    CHECK(holdingOutputs(peaks, lasting).fingerprint() == peaks.fingerprint());

    // everything else has a state that keeps it: an input of the call, a state before it, and what
    // reads no state; of outputs of one value, the first one
    const Program program = compileSderivModule(
        "in v1, x\nevery 0.1\nstate s = 0\ndef now = s + v1\nnext s = now\n"
        "out sum = now\nout before = s\nout v = 2 * v1\nout again = 2 * v1\nout mixed = now + v1\n"
        "out place = x\n");
    const Program held = holdingOutputs(program, lasting);
    CHECK(namesOf(held) ==
          std::vector<std::string>{"s", "out.before", "out.v", "out.mixed", "out.place"});
    CHECK(held.callInterval() == 0.1);
    CHECK(held.outputs().size() == program.outputs().size());
    CHECK(std::all_of(held.state().begin(), held.state().end(), [](const StateSpec& state) {
      return state.initial == 0;
    }));
    const auto writes = outputsOfStates(held);
    REQUIRE(writes.has_value());
    CHECK(writes.value().inputs().empty());
    // a name that is taken, and types of their own
    const Program taken = holdingOutputs(
        compileSderivModule("in v1\nstate `out.u` = 0\nnext `out.u` = -v1\nout u = 2 * v1\n"
                            "out narrow = f32(v1)\nout wide = f64(v1)\n"),
        lasting);
    CHECK(namesOf(taken) == std::vector<std::string>{"out.u", "out.u_", "out.narrow", "out.wide"});

    // the calls, and the writes after each of them with other values of the inputs: the outputs
    // are those of the call
    constexpr std::size_t NumPoints = 3;
    for (const auto backend : {BackendKind::Interpreter, BackendKind::RtcCpu}) {
      CAPTURE(name(backend));
      std::vector<double> v1(NumPoints);
      const std::vector<double> x = {4.0, 5.0, 6.0};
      const std::size_t outputs = program.outputs().size();
      std::vector<double> once(outputs * NumPoints);
      std::vector<double> kept(outputs * NumPoints);
      std::vector<double> states(held.state().size() * NumPoints, 0.0);
      const auto bind = [&](DataTable& table, std::vector<double>& out, bool withStates) {
        table.bindViewConst<double>("v1", Direction::In, v1.data());
        table.bindViewConst<double>("x", Direction::In, x.data());
        for (std::size_t o = 0; o < outputs; ++o) {
          table.bindView<double>(
              program.outputs()[o].name, Direction::Out, out.data() + o * NumPoints);
        }
        for (std::size_t s = 0; withStates && s < held.state().size(); ++s) {
          table.bindState<double>(
              held.state()[s].name, states.data() + s * NumPoints, 1, 1, 1, nullptr);
        }
      };
      DataTable plainTable(NumPoints);
      bind(plainTable, once, false);
      DataTable heldTable(NumPoints);
      bind(heldTable, kept, true);
      // as a consumer has it that keeps to the interval, none of the kernels knows it
      Program plainProgram = program;
      plainProgram.setCallInterval(std::nullopt);
      const Program steps = stepsOf(held);
      Binding plainBinding = Binding::bind(plainProgram, plainTable);
      Binding stepBinding = Binding::bind(steps, heldTable);
      Binding writeBinding = Binding::bind(writes.value(), heldTable);
      df::GridStore store;
      BackendOptions options;
      options.preferred = backend;
      const auto plain = makeKernel(plainProgram, plainBinding, store, options);
      const auto step = makeKernel(steps, stepBinding, store, options);
      const auto write = makeKernel(writes.value(), writeBinding, store, options);
      plain->precompute(plainTable);
      step->precompute(heldTable);
      write->precompute(heldTable);
      for (int call = 0; call < 4; ++call) {
        for (std::size_t p = 0; p < NumPoints; ++p) {
          v1[p] = std::sin(1.7 * call + static_cast<double>(p));
        }
        plain->run(plainTable);
        step->run(heldTable);
        std::ranges::fill(v1, 1e10);
        write->run(heldTable);
        CHECK(unit_test::bitwiseEqual(once.data(), kept.data(), once.size()));
      }
    }
  }

  TEST_CASE("a restricted program keeps the states that hold its outputs") {
    // `last` is not read by its next value, which the output is
    const Program program = compileSderivModule(
        "in v1, v2\nevery 0.1\nstate last = 0\nnext last = 2 * v1\nstate other = 0\n"
        "next other = v2\nout u = 2 * v1\nout w = v2\n");
    const auto statesOf = [&](const Program& of, const std::string& wanted) {
      const Program part = restrictProgram(
          of,
          [](const std::string&) { return true; },
          [&](const std::string& name) { return name == wanted; });
      std::vector<std::string> names;
      for (const auto& state : part.state()) {
        names.push_back(state.name);
      }
      CHECK(part.callInterval() == of.callInterval());
      return names;
    };
    CHECK(statesOf(program, "u") == std::vector<std::string>{"last"});
    CHECK(statesOf(program, "w") == std::vector<std::string>{"other"});
    // without an interval, the output is computed when it is written, from the input
    Program free = program;
    free.setCallInterval(std::nullopt);
    CHECK(statesOf(free, "u").empty());
    // an output is left out with the inputs of the state that holds it
    const Program part = restrictProgram(
        program,
        [](const std::string& name) { return name != "v2"; },
        [](const std::string&) { return true; });
    REQUIRE(part.outputs().size() == 1);
    CHECK(part.outputs()[0].name == "u");
    CHECK(part.state().size() == 1);
  }

} // TEST_SUITE

} // namespace seissol::expr::test
