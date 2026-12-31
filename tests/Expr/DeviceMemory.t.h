// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// What a kernel keeps on a device: the values hoisted out of its calls, the states that the table
// does not keep, and its arguments where they are too many to go by value. The driver writes it on
// the default stream of the device, which the streams of the calls do not wait for, and the
// arguments when a call first comes with them, which a graph may record.

#include <doctest.h>

#include "DeviceSetup.h"
#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "TestHelper.h"

#ifdef ACL_DEVICE
#include "Parallel/Runtime/Stream.h"

#include <Device/device.h>
#include <cmath>
#include <cstddef>
#include <functional>
#include <string>
#include <vector>

namespace seissol::expr::test::devicememory {

namespace df = reader::datafield;
using reader::scripting::DataTable;
using reader::scripting::Direction;

constexpr int Steps = 100;

/// The input x, and a value of it that takes a device some time at many points.
inline std::string slowSource() {
  std::string source = "in x\ndef g0 = x\n";
  for (int k = 1; k <= Steps; ++k) {
    source += "def g" + std::to_string(k) + " = sin(g" + std::to_string(k - 1) + ") + 1.5\n";
  }
  return source + "def slow = g" + std::to_string(Steps) + "\n";
}

inline double slow(double x) {
  for (int k = 0; k < Steps; ++k) {
    x = std::sin(x) + 1.5;
  }
  return x;
}

/// Checks that the first calls of a new kernel of `program` on a stream of their own give the
/// `expected` value of the x of a point and the number of the call. The default stream has other
/// work while the kernel is made, so that whatever is written there for it comes late.
inline void checkFirstCalls(const Program& program,
                            const BackendOptions& options,
                            const std::function<double(double, int)>& expected) {
  constexpr std::size_t Points = std::size_t{1} << 20;
  constexpr std::size_t Called = 1024;
  std::vector<double> x(Points);
  for (std::size_t p = 0; p < Points; ++p) {
    x[p] = 1.0 + 1e-3 * static_cast<double>(p % Called);
  }
  std::vector<double> u(Points, checks::Evaluation::Untouched);
  checks::Columns columns(true);
  DataTable table(Points);
  table.bindViewConst<double>("x", Direction::In, columns.add(x));
  table.bindView<double>("u", Direction::Out, columns.add(u));
  // the comparison with the interpreter waits for the device
  const unit_test::ScopedEnvironment unchecked("SEISSOL_EXPR_CHECK", "off");
  df::GridStore store;
  const Program other = checks::typed(slowSource() + "out def u = slow\n", ComputeType::F64);
  Binding otherBinding = Binding::bind(other, table);
  const auto otherKernel =
      makeKernel(other, otherBinding, store, optionsFor(deviceBackendOfBuild()));
  if (otherKernel->kind() != deviceBackendOfBuild()) {
    WARN_MESSAGE(false, "this machine has no such backend");
    return;
  }
  Binding binding = Binding::bind(program, table);
  // compiled once before, which takes longer than the other work
  static_cast<void>(makeKernel(program, binding, store, options));
  parallel::runtime::StreamRuntime runtime;
  KernelArgs args;
  args.count = Points;
  otherKernel->run(args);
  const auto kernel = makeKernel(program, binding, store, options);
  kernel->precompute(table);
  // the last points, which the device zeroes and computes last
  args.first = Points - Called;
  args.count = Called;
  args.stream = runtime.stream();
  for (int call = 0; call < 2; ++call) {
    CAPTURE(call);
    kernel->run(args);
    columns.toHost();
    std::size_t wrong = 0;
    for (std::size_t p = Points - Called; p < Points; ++p) {
      const double value = expected(x[p], call);
      wrong += std::abs(u[p] - value) <= 1e-12 * std::abs(value) ? 0 : 1;
    }
    CHECK(wrong == 0);
  }
  runtime.dispose();
}

TEST_SUITE("expr device memory") {
  TEST_CASE("the first calls on a stream find the states that their kernel keeps zeroed") {
    const Program program =
        checks::typed("in x\nstate total = 0.0\nnext total = total + x\nout def u = total + 0.5\n",
                      ComputeType::F64);
    checkFirstCalls(program, optionsFor(deviceBackendOfBuild()), [](double x, int call) {
      return call * x + 0.5;
    });
  }

  TEST_CASE("the first calls on a stream find the values hoisted out of them") {
    const Program program =
        checks::typed(slowSource() + "out def u = slow + x\n", ComputeType::F64);
    auto options = optionsFor(deviceBackendOfBuild());
    options.lowering.invariantInputs = {"x"};
    REQUIRE(lower(program, options.lowering).hasPrecompute());
    checkFirstCalls(program, options, [](double x, int /*call*/) { return slow(x) + x; });
  }

  TEST_CASE("a graph records the first call of a kernel whose arguments lie on the device") {
    using parallel::runtime::GraphMode;
    constexpr std::size_t Points = 100;
    const checks::Target target{.kind = deviceBackendOfBuild()};
    df::GridStore store;
    for (const auto mode : {GraphMode::Capture, GraphMode::Nodes}) {
      const double factor = mode == GraphMode::Capture ? 7.0 : 8.0;
      CAPTURE(factor);
      const Program program = checks::typed(
          "in x\nout def u = " + std::to_string(factor) + " * x + 1.0\n", ComputeType::F64);
      // those of every kernel
      const unit_test::ScopedEnvironment limit("SEISSOL_EXPR_GPU_ARGUMENT_LIMIT", "0");
      checks::Evaluation evaluation(program, {std::vector<double>(Points, 2.0)}, target, store);
      if (!evaluation.available()) {
        WARN_MESSAGE(false, "this machine has no such backend");
        return;
      }
      parallel::runtime::StreamRuntime runtime;
      ::device::DeviceGraphHandle graph;
      std::size_t calls = 0;
      const auto step = [&] {
        evaluation.toBackend();
        runtime.runGraphGeneric(
            graph,
            [&](parallel::runtime::StreamRuntime& recording) {
              ++calls;
              evaluation.enqueue(Points, recording.stream());
            },
            mode);
        runtime.wait();
        evaluation.toHost();
      };
      step();
      CHECK(evaluation.output(0) == std::vector<double>(Points, 2.0 * factor + 1.0));
      // and a replay, which calls no kernel
      evaluation.input(0)[42] = 3.0;
      step();
      CHECK(evaluation.output(0)[41] == 2.0 * factor + 1.0);
      CHECK(evaluation.output(0)[42] == 3.0 * factor + 1.0);
      if (graph.isInitialized()) {
        CHECK(calls == 1);
      } else {
        WARN_MESSAGE(false, "the device records no graphs; no recording was tested");
      }
      runtime.dispose();
    }
  }
}

} // namespace seissol::expr::test::devicememory
#endif
