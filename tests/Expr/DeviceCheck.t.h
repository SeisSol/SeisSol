// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The check of a kernel on a device (Backend.h, compareValues()) for a program that reads more than
// its columns: states, and the coefficients of contractions. On the host with a stand-in for the
// device, which mutants of it have to differ from; and in a build for a device on that, with the
// calls after the first one and the record of both.

#include <doctest.h>

#include "DeviceSetup.h"
#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Interp.h"
#include "Expr/Ir.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Expr/Record.h"
#include "Expr/Rewrite.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"

#ifdef ACL_DEVICE
#include "Parallel/Runtime/Stream.h"

#include <Device/device.h>
#endif

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <random>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace seissol::expr::test::devicecheck {

namespace df = reader::datafield;
using reader::scripting::DataTable;
using reader::scripting::DataType;
using reader::scripting::Direction;

// Points and coefficients per cell, and the padded leading dimension of the matrix.
constexpr std::size_t Rows = 3;
constexpr std::size_t Cols = 4;
constexpr std::size_t Ld = 5;
// The cells of the point set, which lie among more in memory.
constexpr std::size_t Cells = 40;
constexpr std::size_t MemoryCells = 90;
constexpr std::size_t Points = Cells * Rows;
// Per cell in memory: two quantities of padded coefficients, two states of padded points.
constexpr std::size_t PaddedCols = 6;
constexpr std::size_t PaddedRows = 4;

/// A program that reads three columns, two states and the coefficients of two quantities. Another
/// `offset` makes it another program, with a record of its own.
inline Program model(ComputeType type, double offset = 0.5) {
  Program program = compileSderivModule("in x, j, t, v, w\n"
                                        "state total = 0.5\n"
                                        "state peak = 0.0\n"
                                        "def most = max(peak, abs(v))\n"
                                        "next total = total + v * x\n"
                                        "next peak = most\n"
                                        "out def u = total * w + x * t\n"
                                        "out def r = most - w * j + " +
                                        std::to_string(offset) + "\n");
  const auto matrix =
      program.internMatrix("proj", MatrixShape{.rows = Rows, .cols = Cols, .leadingDimension = Ld});
  const auto v = program.internBlock("v", Cols);
  const auto w = program.internBlock("w", Cols);
  substituteByContraction(program, matrix, {{"v", v}, {"w", w}});
  program.setComputeType(type);
  return program;
}

/// What it reads and writes, on the host; its states are of the type `T` it computes in.
template <typename T>
struct Data {
  std::vector<double> x = std::vector<double>(Points);
  std::vector<float> j = std::vector<float>(MemoryCells);
  double t{0.75};
  std::vector<double> matrix = std::vector<double>(Ld * Cols);
  std::vector<float> dofs = std::vector<float>(MemoryCells * 2 * PaddedCols);
  std::vector<T> states = std::vector<T>(MemoryCells * 2 * PaddedRows);
  /// which cells in memory those of the point set are
  std::vector<std::uint32_t> cells = std::vector<std::uint32_t>(Cells);
  std::vector<float> u = std::vector<float>(Points, -1.0F);
  std::vector<double> r = std::vector<double>(Points, -1.0);

  explicit Data(std::uint64_t seed) {
    std::mt19937_64 generator(seed);
    // the same draws with every standard library
    const auto draw = [&](auto& values, double scale) {
      for (auto& value : values) {
        const double unit = std::ldexp(static_cast<double>(generator() >> 11), -53);
        value = static_cast<std::decay_t<decltype(value)>>((unit - 0.5) * scale);
      }
    };
    draw(x, 4.0);
    draw(j, 3.0);
    draw(matrix, 2.0);
    draw(dofs, 20.0);
    draw(states, 5.0);
    for (std::size_t cell = 0; cell < Cells; ++cell) {
      // each once, and not in their order
      cells[cell] = static_cast<std::uint32_t>((cell * 37 + 11) % MemoryCells);
    }
  }

  /// The place of the state `s` of `point`.
  [[nodiscard]] std::size_t stateAt(std::size_t s, std::size_t point) const {
    return (cells[point / Rows] * 2 + s) * PaddedRows + point % Rows;
  }

  /// What a contraction reads on the host.
  [[nodiscard]] ContractOperands operands(std::size_t quantity) const {
    ContractOperands operands;
    operands.matrix = matrix.data();
    operands.matrixType = DataType::F64;
    operands.rows = Rows;
    operands.cols = Cols;
    operands.leadingDimension = Ld;
    operands.block = dofs.data() + quantity * PaddedCols;
    operands.blockType = DataType::F32;
    operands.cellStride = 2 * PaddedCols * sizeof(float);
    operands.modeStride = sizeof(float);
    operands.cellIndex = cells.data();
    return operands;
  }
};

/// The columns, states and operands of `data`, where `columns` puts them, in the orders of the
/// program: the bases of a table, or of a call.
template <typename T>
struct Bases {
  Bases(Data<T>& data, checks::Columns& columns)
      : x(columns.add(data.x)), j(columns.add(data.j)), t(&data.t),
        matrix(columns.add(data.matrix)), dofs(columns.add(data.dofs)),
        states(columns.add(data.states)), cells(columns.add(data.cells)), u(columns.add(data.u)),
        r(columns.add(data.r)), inputs{x, j, t}, outputs{u, r}, matrices{matrix},
        blocks{dofs, dofs + PaddedCols}, kept{states, states + PaddedRows} {}

  [[nodiscard]] DataTable table() const {
    DataTable table(Points);
    table.bindViewConst<double>("x", Direction::In, x);
    table.bindCellView<float>("j", j, Rows, 1, 0, cells);
    table.bindConstant<double>("t", *t);
    table.bindBlock<float>("v", dofs, Cols, 2 * PaddedCols, 1, cells);
    table.bindBlock<float>("w", dofs + PaddedCols, Cols, 2 * PaddedCols, 1, cells);
    table.bindMatrix<double>("proj", matrix, Rows, Cols, Ld);
    table.bindState<T>("total", states, Rows, 2 * PaddedRows, 1, cells);
    table.bindState<T>("peak", states + PaddedRows, Rows, 2 * PaddedRows, 1, cells);
    table.bindView<float>("u", Direction::Out, u);
    table.bindView<double>("r", Direction::Out, r);
    return table;
  }

  /// A call that reads and writes here, wherever its table lies.
  [[nodiscard]] KernelArgs call() const {
    KernelArgs args;
    args.inputs = inputs.data();
    args.inputCount = inputs.size();
    args.outputs = outputs.data();
    args.outputCount = outputs.size();
    args.matrices = matrices.data();
    args.matrixCount = matrices.size();
    args.blocks = blocks.data();
    args.blockCount = blocks.size();
    args.states = kept.data();
    args.stateCount = kept.size();
    args.count = Points;
    return args;
  }

  double* x;
  float* j;
  const double* t;
  double* matrix;
  float* dofs;
  T* states;
  std::uint32_t* cells;
  float* u;
  double* r;
  std::vector<const void*> inputs;
  std::vector<void*> outputs;
  std::vector<const void*> matrices;
  std::vector<const void*> blocks;
  std::vector<void*> kept;
};

/// The states of `data` at the points, [state][point].
template <typename T>
std::vector<double> statesOf(const Data<T>& data) {
  std::vector<double> states;
  for (std::size_t s = 0; s < 2; ++s) {
    for (std::size_t p = 0; p < Points; ++p) {
      states.push_back(data.states[data.stateAt(s, p)]);
    }
  }
  return states;
}

/// What the program writes from `data` with its products contracted into the sums, as a device
/// does: the outputs, then the next states.
template <typename T>
std::vector<double> contractedOn(const Program& program, Data<T> data) {
  checks::Columns columns(false);
  const Bases<T> bases(data, columns);
  const DataTable table = bases.table();
  Binding binding = Binding::bind(program, table);
  df::GridStore store;
  BackendOptions options;
  options.quiet = true;
  options.lowering.contract = true;
  const auto kernel = makeKernel(program, binding, store, options);
  kernel->precompute(table);
  kernel->run(table);
  std::vector<double> written(data.u.begin(), data.u.end());
  written.insert(written.end(), data.r.begin(), data.r.end());
  const auto next = statesOf(data);
  written.insert(written.end(), next.begin(), next.end());
  return written;
}

/// The evaluation records in `directory`, which goes with them.
inline std::vector<Record> takeRecords(const std::filesystem::path& directory) {
  std::vector<Record> records;
  for (const auto& entry : std::filesystem::directory_iterator(directory)) {
    std::ifstream file(entry.path());
    records.push_back(parseRecord(
        std::string(std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()),
        entry.path().string()));
  }
  std::filesystem::remove_all(directory);
  return records;
}

inline std::map<std::string, std::string> headOf(const Record& record) {
  return {record.head.begin(), record.head.end()};
}

template <typename T>
void checkStandIn(ComputeType type) {
  const Program program = model(type);
  const Data<T> data(5);
  CallPool pool;
  std::vector<double> inputs = data.x;
  for (std::size_t p = 0; p < Points; ++p) {
    pool.points.push_back(p);
    pool.identities.push_back(1000 + p);
    inputs.push_back(data.j[data.cells[p / Rows]]);
  }
  inputs.insert(inputs.end(), Points, data.t);
  PoolOperands operands;
  operands.states = statesOf(data);
  operands.contraction = [&](MatrixId /*matrix*/, BlockId block) {
    return data.operands(static_cast<std::size_t>(block));
  };
  const std::vector<DataType> stored = {DataType::F32, DataType::F64};
  df::GridStore store;
  const auto judge = [&](const std::vector<double>& written) {
    const auto found = compareValues(
        program, store, pool, inputs, written, BackendKind::RtcCuda, false, stored, operands);
    REQUIRE(found.has_value());
    return *found;
  };

  const auto given = contractedOn(program, data);
  const auto accepted = judge(given);
  CAPTURE(accepted.worst);
  CHECK(accepted.deviating == 0);
  // twice the distance of the contracted value is allowed (that of the column of `u` in binary32
  // aside), and somewhere it is one
  CHECK(accepted.worstRatio > 0.0);
  CHECK(accepted.worstRatio <= 1.0);

  // a device that reads something else
  const auto mutant = [&](const std::function<void(Data<T>&)>& change) {
    Data<T> other = data;
    change(other);
    return judge(contractedOn(program, other)).deviating;
  };
  CHECK(mutant([](Data<T>& /*same*/) {}) == 0);
  // the states of the next point, the coefficients of the next cell in memory, one coefficient
  // less, the matrix transposed (its square part)
  CHECK(mutant([](Data<T>& other) {
          std::rotate(other.states.begin(), other.states.begin() + 1, other.states.end());
        }) > Points);
  CHECK(mutant([](Data<T>& other) {
          std::rotate(other.dofs.begin(), other.dofs.begin() + 2 * PaddedCols, other.dofs.end());
        }) > Points);
  CHECK(mutant([](Data<T>& other) {
          for (std::size_t c = 0; c < 2 * MemoryCells; ++c) {
            other.dofs[c * PaddedCols + Cols - 1] = 0.0F;
          }
        }) > Points);
  CHECK(mutant([](Data<T>& other) {
          for (std::size_t a = 0; a < Rows; ++a) {
            for (std::size_t b = 0; b < a; ++b) {
              std::swap(other.matrix[a + b * Ld], other.matrix[b + a * Ld]);
            }
          }
        }) > Points);
  // one that keeps a state, and one whose next state is off by a little at one point
  auto kept = given;
  std::copy(operands.states.begin(),
            operands.states.begin() + Points,
            kept.begin() + static_cast<std::ptrdiff_t>(2 * Points));
  const auto keeps = judge(kept);
  CHECK(keeps.deviating == Points);
  CHECK(keeps.worst.find("`next(total)` at point ") == 0);
  auto off = given;
  off[3 * Points + 17] *= 1.0 + 64.0 * static_cast<double>(std::numeric_limits<T>::epsilon());
  const auto little = judge(off);
  CHECK(little.deviating == 1);
  CHECK(little.worst.find("`next(peak)` at point 17 ") == 0);

  // without what it needs, nothing
  const auto compared = [&](const PoolOperands& some) {
    return compareValues(
               program, store, pool, inputs, given, BackendKind::RtcCuda, false, stored, some)
        .has_value();
  };
  CHECK(compared(operands));
  PoolOperands some = operands;
  some.states.resize(Points);
  CHECK_FALSE(compared(some));
  some = operands;
  some.contraction = nullptr;
  CHECK_FALSE(compared(some));

  // the sample: chosen from the pool, or all of it where that is the sample of an earlier call
  CHECK(accepted.points.size() < Points);
  pool.followed = true;
  const auto followed = judge(given);
  CHECK(followed.points == pool.points);
  CHECK(followed.identities == pool.identities);

  // a record of it has what the contractions give as written, and the states before, and gives
  // the values of the interpreter again
  const Record record = recordOf(program, "rtc-cuda", followed, {}, 0);
  CHECK(record.inputs == std::vector<std::string>{"x", "j", "t", "proj.v", "proj.w"});
  CHECK(record.states == std::vector<std::string>{"total", "peak"});
  CHECK(record.tolerances);
  const std::string text = printRecord(record);
  const Record read = parseRecord(text, "");
  CHECK(printRecord(read) == text);
  REQUIRE(read.sample.size() == Points);
  std::vector<T> v(Points);
  contractLanes<T>(data.operands(0), nullptr, 0, Points, v.data());
  for (std::size_t p = 0; p < Points; ++p) {
    const auto& point = read.sample[p];
    CHECK(point.inputs[3] == static_cast<double>(v[p]));
    CHECK(point.inputs[5] == operands.states[p]);
    CHECK(point.inputs[6] == operands.states[Points + p]);
    CHECK(point.backend[3] == given[3 * Points + p]);
  }
  const Replay replay = replayRecord(read, store);
  CHECK(replay.points == Points);
  CHECK(replay.differing == 0);
}

#ifdef ACL_DEVICE
/// Whether the table of a kernel is bound to other values, and its calls name where theirs lie --
/// and either their points or that these stay.
enum class Moved : std::uint8_t { No, Named, Fixed };

/// Another program each, as the check looks at the first call of one only.
inline double weightOf(Moved how) {
  if (how == Moved::Named) {
    return 0.25;
  }
  return how == Moved::Fixed ? 0.5 : 0.75;
}

/// The program on the device of this build.
template <typename T>
void checkOnDevice(ComputeType type, Moved how) {
  const bool moved = how != Moved::No;
  const bool named = how == Moved::Named;
  const auto backend = deviceBackendOfBuild();
  const Program program = model(type, weightOf(how));
  const std::filesystem::path directory =
      std::filesystem::temp_directory_path() /
      ("seissol-test-device-check-" + std::to_string(std::random_device{}()));
  Data<T> data(5);
  Data<T> others(6);
  checks::Columns columns(true);
  const Bases<T> bases(data, columns);
  const Bases<T> elsewhere(others, columns);
  const DataTable table = (moved ? elsewhere : bases).table();
  Binding binding = Binding::bind(program, table);
  df::GridStore store;
  // a deviation is for the test to say
  setenv("SEISSOL_EXPR_CHECK", "warn", 1);
  const auto kernel = makeKernel(program, binding, store, optionsFor(backend));
  if (kernel->kind() != backend) {
    unsetenv("SEISSOL_EXPR_CHECK");
    WARN_MESSAGE(false, "this machine has no such backend");
    return;
  }
  kernel->precompute(table);
  setRecordDirectory(directory.string(), {"build = the test"});

  const std::uint64_t names = 1000;
  const std::uint64_t otherNames = 5000;
  const auto call = [&](std::size_t first, std::size_t count, const std::uint64_t* from) {
    KernelArgs args = bases.call();
    std::vector<const void*> timeAlone = {nullptr, nullptr, bases.t};
    if (!moved) {
      args = KernelArgs{};
      args.inputs = timeAlone.data();
      args.inputCount = timeAlone.size();
    }
    args.first = first;
    args.count = count;
    args.fixedPoints = how == Moved::Fixed;
    if (named) {
      args.identity = [](const void* context, std::size_t point) {
        return *static_cast<const std::uint64_t*>(context) + point;
      };
      args.identityContext = from;
    }
    columns.toBackend();
    kernel->run(args);
    columns.toHost();
  };
  Data<T> before = data;
  const auto step = [&](std::size_t number) {
    for (std::size_t p = 0; p < Points; ++p) {
      data.x[p] = std::sin(0.3 * static_cast<double>(number * Points + p));
    }
    data.t = static_cast<double>(number);
    before = data;
    call(0, Points, &names);
  };
  step(0);
  CHECK(data.states != before.states);
  step(1);
  step(2);
  // calls of other points in between, which are none of the ones that are counted
  for (int k = 0; k < 3; ++k) {
    call(Rows, Points - Rows, &names);
    if (named) {
      call(0, Points, &otherNames);
    }
  }
  step(3);
  step(4);
  const Data<T> compared = before;
  const Data<T> after = data;
  step(5);
  finishRecords();
  setRecordDirectory("");
  unsetenv("SEISSOL_EXPR_CHECK");

  const auto records = takeRecords(directory);
  REQUIRE(records.size() == 1);
  const Record& record = records[0];
  CHECK(record.backend == name(backend));
  CHECK(record.tolerances);
  CHECK(record.compared == Points);
  CHECK(record.scope.globalIdentities == named);
  auto head = headOf(record);
  CAPTURE(head["check"]);
  CAPTURE(head["last call"]);
  CHECK(head["check"].find("deviates") == std::string::npos);
  // where it is not the type the program computes in
  CHECK(head["stored u"] == (type == ComputeType::F64 ? "f32" : ""));
  // the fourth call after the first one; the eighth, which never came, would have been the next
  CHECK(head["last call"].find(std::to_string(record.sample.size()) + " points, after 4 calls: ") ==
        0);
  CHECK(head["last call"].find("deviates") == std::string::npos);
  CHECK(record.sample.size() >= 64);
  REQUIRE(record.lastCall.size() == record.sample.size());
  // what it read and wrote, bit for bit
  const auto statesBefore = statesOf(compared);
  const auto statesAfter = statesOf(after);
  std::vector<T> w(Points);
  contractLanes<T>(compared.operands(1), nullptr, 0, Points, w.data());
  for (const auto& point : record.lastCall) {
    const std::size_t p = point.point;
    CAPTURE(p);
    CHECK(point.identity == (named ? names + p : p));
    REQUIRE(point.inputs.size() == 7);
    CHECK(point.inputs[0] == compared.x[p]);
    CHECK(point.inputs[1] == static_cast<double>(compared.j[compared.cells[p / Rows]]));
    CHECK(point.inputs[2] == 4.0);
    CHECK(point.inputs[4] == static_cast<double>(w[p]));
    REQUIRE(point.backend.size() == 4);
    for (std::size_t s = 0; s < 2; ++s) {
      CHECK(point.inputs[5 + s] == statesBefore[s * Points + p]);
      CHECK(point.backend[2 + s] == statesAfter[s * Points + p]);
    }
    CHECK(point.backend[0] == static_cast<double>(after.u[p]));
    CHECK(point.backend[1] == after.r[p]);
  }
  const Replay replay = replayRecord(record, store);
  CHECK(replay.points == 2 * record.sample.size());
  CHECK(replay.differing == 0);
}
#endif

TEST_SUITE("expr device check") {
  TEST_CASE("the check of a GPU backend takes states and coefficients, and rejects mutants") {
    checkStandIn<double>(ComputeType::F64);
    checkStandIn<float>(ComputeType::F32);
  }

#ifdef ACL_DEVICE
  TEST_CASE("a device kernel with states and coefficients is compared at its first calls") {
    for (const auto moved : {Moved::No, Moved::Named, Moved::Fixed}) {
      CAPTURE(static_cast<int>(moved));
      checkOnDevice<double>(ComputeType::F64, moved);
      checkOnDevice<float>(ComputeType::F32, moved);
    }
  }

  TEST_CASE("a call that a graph records is not compared, neither the first nor a later one") {
    using parallel::runtime::GraphMode;
    const checks::Target target{.kind = deviceBackendOfBuild(), .shape = KernelShape::Auto};
    df::GridStore store;
    for (const auto mode : {GraphMode::Capture, GraphMode::Nodes}) {
      // a program of its own per mode, for a record of its own
      const std::string factor = mode == GraphMode::Capture ? "5.0" : "6.0";
      CAPTURE(factor);
      const Program program = checks::typed("in x\nstate total = 0.25\nstate calls = 0.0\n"
                                            "next total = total + x\nnext calls = calls + 1.0\n"
                                            "out def u = " +
                                                factor + " * total\n",
                                            ComputeType::F64);
      std::vector<double> x(Points);
      for (std::size_t p = 0; p < Points; ++p) {
        x[p] = static_cast<double>(p) - 7.0;
      }
      checks::Evaluation evaluation(program, {x}, target, store);
      if (!evaluation.available()) {
        return;
      }
      const std::filesystem::path directory =
          std::filesystem::temp_directory_path() /
          ("seissol-test-device-graph-" + std::to_string(std::random_device{}()));
      setRecordDirectory(directory.string(), {"build = the test"});

      parallel::runtime::StreamRuntime runtime;
      const auto recorded = [&](::device::DeviceGraphHandle& graph) {
        evaluation.toBackend();
        runtime.runGraphGeneric(
            graph,
            [&](parallel::runtime::StreamRuntime& recording) {
              evaluation.enqueue(Points, recording.stream());
            },
            mode);
        runtime.wait();
        evaluation.toHost();
      };
      const auto called = [&] {
        CHECK(evaluation.run(0, Points, false, runtime.stream()).empty());
      };
      ::device::DeviceGraphHandle before;
      ::device::DeviceGraphHandle between;
      // the call that is recorded, and a replay of it
      recorded(before);
      const bool records = before.isInitialized();
      recorded(before);
      CHECK(std::filesystem::is_empty(directory) == records);
      called();
      CHECK_FALSE(std::filesystem::is_empty(directory));
      recorded(between);
      recorded(between);
      called();
      called();
      finishRecords();
      setRecordDirectory("");
      const auto written = takeRecords(directory);
      if (records) {
        REQUIRE(written.size() == 1);
        // two of the calls after the compared one reached its points outside of a graph; before
        // the last one, there were six of all kinds
        const Record& record = written[0];
        CHECK(headOf(record)["last call"].find(std::to_string(record.sample.size()) +
                                               " points, after 2 calls: ") == 0);
        CHECK(headOf(record)["last call"].find("deviates") == std::string::npos);
        REQUIRE(record.lastCall.size() == record.sample.size());
        for (const auto& point : record.lastCall) {
          CHECK(point.inputs[1] == 0.25 + 6.0 * point.inputs[0]);
          CHECK(point.inputs[2] == 6.0);
          CHECK(point.backend[2] == 7.0);
        }
      } else {
        WARN_MESSAGE(false, "the device records no graphs; no replay was tested");
      }
      runtime.dispose();
    }
  }
#endif
}

} // namespace seissol::expr::test::devicecheck
