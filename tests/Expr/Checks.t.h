// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The checks of a program (`check`) on every backend: a point that does not meet one is named with
// its inputs. On the host, neither its values nor its states are written; on a device, the host
// asks for it once the work there is done.

#include <doctest.h>

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Ir.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Expr/RtcCpu.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"

#ifdef ACL_DEVICE
#include "Memory/MemoryAllocator.h"
#include "Parallel/Runtime/Stream.h"

#include <Device/device.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <memory>
#include <random>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr::test::checks {

namespace df = reader::datafield;
namespace sc = reader::scripting;

/// A backend, and the shape of its kernel.
struct Target {
  BackendKind kind{BackendKind::Interpreter};
  KernelShape shape{KernelShape::Auto};
};

/// The backends of the host.
inline std::vector<Target> hosts() {
  return {{BackendKind::Interpreter, KernelShape::Auto},
          {BackendKind::RtcCpu, KernelShape::Point},
          {BackendKind::RtcCpu, KernelShape::Tile}};
}

/// And that of the device of this build.
inline std::vector<Target> targets() {
  auto all = hosts();
  if (deviceBackendOfBuild() != BackendKind::RtcCpu) {
    all.push_back({deviceBackendOfBuild(), KernelShape::Auto});
  }
  return all;
}

/// Columns of a table where a backend reads them: on the device for one there.
class Columns {
  public:
  explicit Columns(bool onDevice) : onDevice_(onDevice) {
#ifdef ACL_DEVICE
    if (onDevice_) {
      static const bool initialized = [] {
        const auto& device = ::device::DeviceInstance::instance();
        device.api().setDevice(0);
        device.api().initialize();
        return true;
      }();
      static_cast<void>(initialized);
    }
#endif
  }
  Columns(const Columns&) = delete;
  Columns& operator=(const Columns&) = delete;
  Columns(Columns&&) = delete;
  Columns& operator=(Columns&&) = delete;
  ~Columns() {
#ifdef ACL_DEVICE
    for (const auto& column : columns_) {
      memory::free(column.device, memory::Memkind::DeviceGlobalMemory);
    }
#endif
  }

  /// Where the backend finds `values`, which stay where they are.
  template <typename T>
  T* add(std::vector<T>& values) {
#ifdef ACL_DEVICE
    if (onDevice_) {
      const std::size_t bytes = values.size() * sizeof(T);
      columns_.push_back(
          {values.data(), memory::allocate(bytes, 64, memory::Memkind::DeviceGlobalMemory), bytes});
      copy(columns_.back(), true);
      return static_cast<T*>(columns_.back().device);
    }
#endif
    return values.data();
  }

  void toBackend() { copyAll(true); }
  /// What the backend wrote, once it is done.
  void toHost() {
#ifdef ACL_DEVICE
    if (onDevice_) {
      ::device::DeviceInstance::instance().api().syncDevice();
    }
#endif
    copyAll(false);
  }

  private:
  struct Column {
    void* host;
    void* device;
    std::size_t bytes;
  };

  static void copy([[maybe_unused]] const Column& column, [[maybe_unused]] bool toDevice) {
#ifdef ACL_DEVICE
    constexpr auto Host = memory::Memkind::Standard;
    constexpr auto Device = memory::Memkind::DeviceGlobalMemory;
    if (toDevice) {
      memory::memcopy(column.device, column.host, column.bytes, Device, Host);
    } else {
      memory::memcopy(column.host, column.device, column.bytes, Host, Device);
    }
#endif
  }

  void copyAll(bool toDevice) {
    for (const auto& column : columns_) {
      copy(column, toDevice);
    }
  }

  [[maybe_unused]] bool onDevice_;
  std::vector<Column> columns_;
};

/// A program on one backend, with columns of doubles and states of its own, whose calls throw what
/// a check finds (BackendOptions::raise).
class Evaluation {
  public:
  Evaluation(const Program& program,
             std::vector<std::vector<double>> inputs,
             const Target& target,
             df::GridStore& store,
             std::size_t tileSize = 16,
             PointValues pointValues = {})
      : count_(inputs.front().size()), inputs_(std::move(inputs)),
        outputs_(program.outputs().size(), std::vector<double>(count_, Untouched)),
        narrow_(program.computeType() == ComputeType::F32),
        columns_(target.kind != BackendKind::Interpreter && target.kind != BackendKind::RtcCpu),
        table_(count_) {
    REQUIRE(inputs_.size() == program.inputs().size());
    for (std::size_t i = 0; i < inputs_.size(); ++i) {
      table_.bindViewConst<double>(
          program.inputs()[i].name, sc::Direction::In, columns_.add(inputs_[i]));
    }
    for (std::size_t o = 0; o < outputs_.size(); ++o) {
      table_.bindView<double>(
          program.outputs()[o].name, sc::Direction::Out, columns_.add(outputs_[o]));
    }
    for (const auto& state : program.state()) {
      wide_.emplace_back(count_, state.initial);
      single_.emplace_back(count_, static_cast<float>(state.initial));
      if (narrow_) {
        table_.bindState<float>(state.name, columns_.add(single_.back()), 1, 1, 1);
      } else {
        table_.bindState<double>(state.name, columns_.add(wide_.back()), 1, 1, 1);
      }
    }
    binding_ = Binding::bind(program, table_);
    BackendOptions options;
    options.quiet = true;
    options.preferred = target.kind;
    options.shape = target.shape;
    options.tileSize = tileSize;
    options.raise = true;
    options.pointValues = std::move(pointValues);
    kernel_ = makeKernel(program, binding_, store, options);
    available_ = kernel_->kind() == target.kind;
    kernel_->precompute(table_);
  }

  Evaluation(const Evaluation&) = delete;
  Evaluation& operator=(const Evaluation&) = delete;
  Evaluation(Evaluation&&) = delete;
  Evaluation& operator=(Evaluation&&) = delete;
  ~Evaluation() = default;

  /// Whether the backend is the one asked for: this machine may have no compiler.
  [[nodiscard]] bool available() const { return available_; }

  /// What a call of the whole table throws; empty where every point meets the checks.
  std::string run() {
    return called([this] { kernel_->run(table_); });
  }

  /// The same of a call of `count` points from `first`, over the threads if `threads`, on the
  /// stream `stream` of the device.
  std::string
      run(std::size_t first, std::size_t count, bool threads = false, void* stream = nullptr) {
    KernelArgs args;
    args.first = first;
    args.count = count;
    args.allowThreads = threads;
    args.stream = stream;
    return called([&] { kernel_->run(args); });
  }

  /// The same as such a call on the device that a graph may record: without the copies of the
  /// columns, which toBackend() and toHost() make.
  void enqueue(std::size_t count, void* stream) {
    KernelArgs args;
    args.count = count;
    args.stream = stream;
    kernel_->run(args);
  }
  void toBackend() { columns_.toBackend(); }
  void toHost() { columns_.toHost(); }

  /// What the backend says when it is asked for what its calls found (Kernel::reportFailures()).
  std::string report() {
    return thrownBy([this] { kernel_->reportFailures(); });
  }

  std::vector<double>& input(std::size_t i) { return inputs_[i]; }
  [[nodiscard]] const std::vector<double>& output(std::size_t o) const { return outputs_[o]; }
  [[nodiscard]] double state(std::size_t s, std::size_t point) const {
    return narrow_ ? static_cast<double>(single_[s][point]) : wide_[s][point];
  }

  /// What a column of the outputs holds before a kernel writes it.
  static constexpr double Untouched = -77.0;

  /// What `call` throws.
  template <typename Call>
  static std::string thrownBy(const Call& call) {
    try {
      call();
    } catch (const EvaluationError& error) {
      return error.what();
    }
    return {};
  }

  private:
  /// What `call` throws, with the columns where the backend reads them, and back.
  template <typename Call>
  std::string called(const Call& call) {
    columns_.toBackend();
    std::string thrown = thrownBy(call);
    columns_.toHost();
    return thrown;
  }

  std::size_t count_;
  std::vector<std::vector<double>> inputs_;
  std::vector<std::vector<double>> outputs_;
  std::vector<std::vector<double>> wide_;
  std::vector<std::vector<float>> single_;
  bool narrow_;
  Columns columns_;
  sc::DataTable table_;
  Binding binding_;
  std::unique_ptr<Kernel> kernel_;
  bool available_{false};
};

inline bool onDevice(const Target& target) {
  return target.kind != BackendKind::Interpreter && target.kind != BackendKind::RtcCpu;
}

inline Program typed(const std::string& source, ComputeType type) {
  SderivOptions options;
  options.file = "script.sderiv";
  Program program = compileSderivModule(source, options);
  program.setComputeType(type);
  return program;
}

TEST_SUITE("expr checks") {
  TEST_CASE("every backend names the point that does not meet a check, and its inputs") {
    const std::string source = "in x, y, w, t\n"
                               "check y < 900, \"y below 900\"\n"
                               "check x >= 0, \"x not negative\"\n"
                               "out def u = exp(x) * y + w\n";
    // point 137 fails the second check, and point 400 both; the message names the first, with the
    // input the check reads and the time
    const std::string expected =
        "expr: x not negative -- point 137 of the call does not meet the check of the program "
        "(from script.sderiv:3:9) (x = -0.25, y = 0.5, t = 2.5)";
    constexpr std::size_t Points = 500;
    std::vector<std::vector<double>> inputs = {std::vector<double>(Points, 1.0),
                                               std::vector<double>(Points, 0.5),
                                               std::vector<double>(Points, 3.0),
                                               std::vector<double>(Points, 2.5)};
    inputs[0][137] = -0.25;
    inputs[0][400] = -1.0;
    inputs[1][400] = 1e3;
    for (const auto type : {ComputeType::F64, ComputeType::F32}) {
      const Program program = typed(source, type);
      for (const auto& target : targets()) {
        CAPTURE(name(target.kind));
        CAPTURE(static_cast<int>(target.shape));
        CAPTURE(static_cast<int>(type));
        df::GridStore store;
        Evaluation evaluation(program, inputs, target, store);
        if (!evaluation.available()) {
          WARN_MESSAGE(false, "this machine has no such backend");
          continue;
        }
        const std::string thrown = evaluation.run();
        if (onDevice(target)) {
          // whichever of the two comes first
          const bool other =
              thrown.find("y below 900 -- point 400 of the call") != std::string::npos;
          CHECK((thrown == expected || other));
          // and nothing more to report
          CHECK(evaluation.report().empty());
        } else {
          CHECK(thrown == expected);
          // the tile of the point is as it was before the call, the one before it is written
          for (std::size_t point = 128; point < 144; ++point) {
            CHECK(evaluation.output(0)[point] == Evaluation::Untouched);
          }
        }
        CHECK(evaluation.output(0)[127] == doctest::Approx(std::exp(1.0) * 0.5 + 3.0));
        // points that meet the checks, and a call that begins at another point
        CHECK(evaluation.run(0, 137).empty());
        CHECK(evaluation.run(138, 262).empty());
        CHECK(evaluation.run(130, 10) == expected);
        CHECK(evaluation.run(400, 1).find("y below 900 -- point 400 of the call") !=
              std::string::npos);
        // and the whole table once they all do
        evaluation.input(0)[137] = 1.0;
        evaluation.input(0)[400] = 1.0;
        evaluation.input(1)[400] = 0.5;
        CHECK(evaluation.run().empty());
        CHECK(evaluation.output(0)[137] == doctest::Approx(std::exp(1.0) * 0.5 + 3.0));
      }
    }
  }

  TEST_CASE("the message has what a consumer calls the inputs, and what it knows of a point") {
    // a script at the second of two time points: its `t` and `v` under names of the consumer
    Program program;
    auto& arena = program.arena();
    for (const char* name : {"$t0", "$t1", "$v1", "w"}) {
      program.addInput(name, sc::DataType::F64);
    }
    const NodeId v = arena.field("$v1");
    program.addOutput("u", sc::DataType::F64, v);
    program.addCheck(arena.pw(Fn::Lt, v, arena.konst(5.0)), "slow", {{"$t1", "t"}, {"$v1", "v"}});
    CHECK(failedCheckMessage(program, 0, 3, {0.5, 1.5, 7.0, 9.0}) ==
          "expr: slow -- point 3 of the call does not meet the check of the program "
          "(v = 7, t = 1.5)");

    // the coordinates and the cell of a point, a whole number in full; what the check reads comes
    // first, and wins over a value of the same name
    const PointValues values = [](std::size_t point) {
      return std::vector<std::pair<std::string, double>>{
          {"x", 0.1 * static_cast<double>(point)}, {"v", 0.0}, {"cell", 12345678901.0}};
    };
    const std::string expected =
        "expr: slow -- point 42 of the call does not meet the check of the program "
        "(v = 7, t = 1.5, x = 4.2, cell = 12345678901)";
    CHECK(failedCheckMessage(program, 0, 42, {0.5, 1.5, 7.0, 9.0}, values) == expected);
    for (const auto& target : targets()) {
      CAPTURE(name(target.kind));
      std::vector<std::vector<double>> inputs = {std::vector<double>(100, 0.5),
                                                 std::vector<double>(100, 1.5),
                                                 std::vector<double>(100, 2.0),
                                                 std::vector<double>(100, 9.0)};
      inputs[2][42] = 7.0;
      df::GridStore store;
      Evaluation evaluation(program, inputs, target, store, 16, values);
      if (evaluation.available()) {
        CHECK(evaluation.run() == expected);
      }
    }
  }

  TEST_CASE("the message names the row of the table, also where the points are reordered") {
    const Program program =
        typed("in x, group\ncheck x < 5, \"small\"\nout def u = x + group\n", ComputeType::F64);
    // the points of a call go by their groups: row 3 comes second
    std::vector<double> x = {1.0, 1.0, 1.0, 7.0, 1.0, 1.0};
    std::vector<std::int32_t> group = {2, 1, 2, 1, 2, 1};
    std::vector<double> u(x.size());
    for (const auto& target : hosts()) {
      CAPTURE(name(target.kind));
      sc::DataTable table(x.size());
      table.bindViewConst<double>("x", sc::Direction::In, x.data());
      table.bindViewConst<std::int32_t>("group", sc::Direction::In, group.data());
      table.bindView<double>("u", sc::Direction::Out, u.data());
      Binding binding = Binding::bind(program, table);
      REQUIRE(!binding.permutation().empty());
      BackendOptions options;
      options.quiet = true;
      options.preferred = target.kind;
      options.shape = target.shape;
      options.raise = true;
      options.pointValues = [](std::size_t row) {
        return std::vector<std::pair<std::string, double>>{{"row", static_cast<double>(row)}};
      };
      df::GridStore store;
      const auto kernel = makeKernel(program, binding, store, options);
      kernel->precompute(table);
      CHECK(Evaluation::thrownBy([&] { kernel->run(table); }) ==
            "expr: small -- point 3 of the call does not meet the check of the program (from "
            "script.sderiv:2:9) (x = 7, row = 3)");
    }
  }

  TEST_CASE("a call that spreads over the threads names the first point of all of them") {
    const Program program =
        typed("in x\ncheck x < 5000, \"small\"\nout def u = 2.0 * x\n", ComputeType::F64);
    constexpr std::size_t Points = 40000;
    std::vector<double> x(Points);
    for (std::size_t point = 0; point < Points; ++point) {
      x[point] = static_cast<double>(point);
    }
    for (const auto& target : hosts()) {
      CAPTURE(name(target.kind));
      df::GridStore store;
      Evaluation evaluation(program, {x}, target, store, 8);
      if (!evaluation.available()) {
        continue;
      }
      const std::string expected = "expr: small -- point 5000 of the call does not meet the check "
                                   "of the program (from script.sderiv:2:9) (x = 5000)";
      CHECK(evaluation.run() == expected);
      CHECK(evaluation.run(0, Points, true) == expected);
    }
  }

  TEST_CASE("a state of a point that does not meet a check keeps its value") {
    // the sum of x, at most 3: the fourth call of a point with x = 1 fails
    const std::string source = "in x\n"
                               "state sum = 0.0\n"
                               "def now = sum + x\n"
                               "next sum = now\n"
                               "check now <= 3, \"a sum of at most 3\"\n"
                               "out def u = now\n";
    for (const auto type : {ComputeType::F64, ComputeType::F32}) {
      const Program program = typed(source, type);
      for (const auto& target : targets()) {
        CAPTURE(name(target.kind));
        CAPTURE(static_cast<int>(target.shape));
        CAPTURE(static_cast<int>(type));
        std::vector<double> x(40, 0.5);
        x[21] = 1.0;
        df::GridStore store;
        Evaluation evaluation(program, {x}, target, store);
        if (!evaluation.available()) {
          continue;
        }
        for (int call = 1; call <= 3; ++call) {
          CHECK(evaluation.run().empty());
          CHECK(evaluation.state(0, 21) == static_cast<double>(call));
        }
        CHECK(evaluation.run() ==
              "expr: a sum of at most 3 -- point 21 of the call does not meet the check of the "
              "program (from script.sderiv:5:11) (x = 1)");
        if (onDevice(target)) {
          continue;
        }
        // its tile, of the points 16 to 31, is as before; the first tile went on
        CHECK(evaluation.state(0, 21) == 3.0);
        CHECK(evaluation.state(0, 16) == 1.5);
        CHECK(evaluation.output(0)[21] == 3.0);
        CHECK(evaluation.state(0, 0) == 2.0);
      }
    }
  }

  TEST_CASE("a grid that only a check samples, and one that fails beyond its volume") {
    const std::string dataset =
        "dataset m (kind = \"asagi\", path = \"ramp.nc\", components = (\"a\", \"b\"), "
        "interpolation = \"linear\", boundary = \"";
    const auto evaluate = [](const Program& program, double x, const Target& target) {
      df::GridStore store;
      store.injectForTesting(store.intern(program.grids()[0]), std::make_unique<LinearRampGrid>());
      Evaluation evaluation(program, {{1.0, x, 2.0}}, target, store);
      return evaluation.available() ? evaluation.run() : std::string("none");
    };
    // the ramp is x + 10 y + 100 z
    const Program sampled = typed("in x\n" + dataset + "clamp\")\n" +
                                      "check m.a(x, 1.0, 0.0) < 15, \"below 15\"\nout def u = x\n",
                                  ComputeType::F64);
    const Program fails =
        typed("in x\n" + dataset + "fail\")\nout def u = m.a(x, 1.0, 0.0)\n", ComputeType::F64);
    for (const auto& target : targets()) {
      CAPTURE(name(target.kind));
      const std::string met = evaluate(sampled, 4.0, target);
      if (met == "none") {
        continue;
      }
      CHECK(met.empty());
      CHECK(evaluate(sampled, 5.5, target) ==
            "expr: below 15 -- point 1 of the call does not meet the check of the program (from "
            "script.sderiv:3:24) (x = 5.5)");
      CHECK(evaluate(fails, 4.0, target).empty());
      // what a grid refuses on a device always ends the run
      if (!onDevice(target)) {
        CHECK(evaluate(fails, 7.5, target) ==
              "expr: a point sampled the grid ramp.nc beyond its volume, where its boundary mode "
              "is to fail.");
      }
    }
  }

#ifdef ACL_DEVICE
  TEST_CASE("the host asks a device for what the calls on a stream found") {
    const Program program =
        typed("in x, t\ncheck x < 5, \"small\"\nout def u = 2.0 * x + t\n", ComputeType::F64);
    const Target target{deviceBackendOfBuild(), KernelShape::Auto};
    df::GridStore store;
    constexpr std::size_t Points = 100;
    std::vector<double> x(Points, 1.0);
    x[42] = 7.0;
    Evaluation evaluation(program, {x, std::vector<double>(Points, 0.5)}, target, store);
    Evaluation other(program,
                     {std::vector<double>(Points, 2.0), std::vector<double>(Points, 0.5)},
                     target,
                     store);
    if (!evaluation.available()) {
      return;
    }
    auto& api = ::device::DeviceInstance::instance().api();
    void* stream = api.getDefaultStream();
    const auto all = [&] {
      api.syncDevice();
      return Evaluation::thrownBy([] { reportDeviceFailures(); });
    };
    // the first call of a kernel is compared with the interpreter, and says what it found
    CHECK(evaluation.run(0, 40, false, stream).empty());
    CHECK(other.run(0, Points, false, stream).empty());
    CHECK(all().empty());
    // a later one goes on; the point is named with its inputs when the host asks, once
    const std::string expected = "expr: small -- point 42 of the call does not meet the check of "
                                 "the program (from script.sderiv:2:9) (x = 7, t = 0.5)";
    CHECK(evaluation.run(0, Points, false, stream).empty());
    CHECK(evaluation.output(0)[42] == 14.5);
    // the inputs of the time of the call, not of the time of the report
    evaluation.input(0)[42] = 1.0;
    CHECK(evaluation.run(0, Points, false, stream).empty());
    CHECK(all() == expected);
    CHECK(all().empty());
    CHECK(evaluation.report().empty());
  }

  TEST_CASE(
      "a graph records a call before the kernel is compared, and its replays test the checks") {
    using parallel::runtime::GraphMode;
    const Target target{deviceBackendOfBuild(), KernelShape::Auto};
    df::GridStore store;
    constexpr std::size_t Points = 100;
    for (const auto mode : {GraphMode::Capture, GraphMode::Nodes}) {
      const std::string factor = mode == GraphMode::Capture ? "2.0" : "3.0";
      CAPTURE(factor);
      const Program program =
          typed("in x, t\ncheck x < 5, \"small\"\nout def u = " + factor + " * x + t\n",
                ComputeType::F64);
      Evaluation evaluation(program,
                            {std::vector<double>(Points, 1.0), std::vector<double>(Points, 0.5)},
                            target,
                            store);
      if (!evaluation.available()) {
        return;
      }
      // the comparison writes the record of the program
      const std::filesystem::path directory =
          std::filesystem::temp_directory_path() /
          ("seissol-test-graph-" + std::to_string(std::random_device{}()));
      setRecordDirectory(directory.string(), {"build = the test"});
      const auto compared = [&] {
        return std::filesystem::directory_iterator(directory) !=
               std::filesystem::directory_iterator();
      };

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
        return Evaluation::thrownBy([] { reportDeviceFailures(); });
      };
      CHECK(step().empty());
      CHECK(evaluation.output(0)[42] == (mode == GraphMode::Capture ? 2.5 : 3.5));
      if (graph.isInitialized()) {
        CHECK_FALSE(compared());
        // a replay, which calls no kernel
        evaluation.input(0)[42] = 7.0;
        CHECK(step() == "expr: small -- point 42 of the call does not meet the check of the "
                        "program (from script.sderiv:2:9) (x = 7, t = 0.5)");
        CHECK(calls == 1);
        evaluation.input(0)[42] = 1.0;
      } else {
        WARN_MESSAGE(false, "the device records no graphs; no replay was tested");
      }
      // outside of a graph, the kernel is compared
      CHECK(evaluation.run(0, Points, false, runtime.stream()).empty());
      CHECK(compared());
      setRecordDirectory("");
      std::filesystem::remove_all(directory);
      runtime.dispose();
    }
  }
#endif

  TEST_CASE("a check keeps the loop over the points one that a compiler vectorizes") {
    const Program program = typed(
        "in x\ncheck x < 1, \"a\"\ncheck x > 0, \"b\"\nout def u = 2.0 * x\n", ComputeType::F64);
    const auto lowered = lower(program);
    const auto occurrences = [](const std::string& text, const std::string& part) {
      std::size_t count = 0;
      for (std::size_t at = text.find(part); at != std::string::npos;
           at = text.find(part, at + 1)) {
        ++count;
      }
      return count;
    };
    // a reduction of a local variable, not a store under a condition
    const std::string point = emitCpuSource(program, lowered, KernelShape::Point);
    CHECK(occurrences(point, "failed |= ") == 2);
    CHECK(occurrences(point, "*pointFailed = failed") == 1);
    const std::string tile = emitCpuSource(program, lowered, KernelShape::Tile);
    CHECK(occurrences(tile, "#pragma omp simd reduction(|:failed)") == 2);
    // nothing of it in a program without checks
    const Program without = typed("in x\nout def u = 2.0 * x\n", ComputeType::F64);
    CHECK(occurrences(emitCpuSource(without, lower(without)), "failed |= ") == 0);
  }

  TEST_CASE("the perturbed evaluations of the check of a GPU do not test the checks") {
    // y is the sine of x: a sine that is an ulp larger does not meet the check
    const Program program =
        typed("in x, y\ncheck sin(x) <= y, \"at most y\"\nout def u = sin(x)\n", ComputeType::F64);
    CallPool pool;
    pool.points = {0};
    pool.identities = {0};
    df::GridStore store;
    const double sine = std::sin(1.0);
    const auto found =
        compareValues(program, store, pool, {1.0, sine}, {sine}, BackendKind::RtcCuda, false);
    REQUIRE(found.has_value());
    CHECK(found->deviating == 0);
    CHECK(found->tolerance[0] > 0.0);
  }
}

} // namespace seissol::expr::test::checks
