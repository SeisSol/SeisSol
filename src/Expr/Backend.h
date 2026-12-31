// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_BACKEND_H_
#define SEISSOL_SRC_EXPR_BACKEND_H_

// Backends turn a (Program, Binding) pair into something callable. Everything
// above this line is backend-agnostic; everything below it is free to be as
// specialised as it likes, because the tile layout is fixed by Binding.

#include "Expr/Binding.h"
#include "Expr/Interp.h"
#include "Expr/Lower.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Grid.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

enum class BackendKind : std::uint8_t {
  Interpreter, // tiled batch/SoA walk; always available, the correctness oracle
  RtcCpu,      // host compiler -> shared object
  RtcCuda,     // NVRTC
  RtcHip,      // hiprtc
  /// OpenCL C source, enqueued through SYCL's kernel_compiler extension.
  ///
  /// The source language is OpenCL C rather than SYCL because that half is
  /// stable; the enqueue goes through SYCL so it works on a Level Zero backend,
  /// where raw OpenCL would not. Support is queried at run time -- whether a
  /// backend accepts OpenCL C source is a property of the backend, not of the
  /// build.
  RtcOpenCl,
  Texture,    // NOT IMPLEMENTED — hardware-sampled grids, see stub below
  Distributed // NOT IMPLEMENTED — sharded grids, see stub below
};

const char* name(BackendKind kind);

/// The backend of the device this build runs on: RtcCpu in a build without one.
[[nodiscard]] constexpr BackendKind deviceBackendOfBuild() {
#if defined(SEISSOL_KERNELS_CUDA)
  return BackendKind::RtcCuda;
#elif defined(SEISSOL_KERNELS_HIP)
  return BackendKind::RtcHip;
#elif defined(SEISSOL_KERNELS_SYCL)
  return BackendKind::RtcOpenCl;
#else
  return BackendKind::RtcCpu;
#endif
}

/// One call's worth of raw arguments, in Binding slot order.
struct KernelArgs {
  /// inputs[i] is the base for Program::inputs()[i], outputs[j] for outputs()[j].
  /// A null entry means "use the base the Binding was bound with", so a caller
  /// that only moves some of the columns need not restate the others.
  const void* const* inputs{nullptr};
  void* const* outputs{nullptr};
  std::size_t inputCount{0};
  std::size_t outputCount{0};

  /// The same for the matrices and blocks of the contractions, in Program::matrices() and
  /// Program::blocks() order. Moving the matrix base is how the subcells of a refined output share
  /// one program: only the pointer changes between the calls.
  const void* const* matrices{nullptr};
  const void* const* blocks{nullptr};
  std::size_t matrixCount{0};
  std::size_t blockCount{0};

  /// The same for the states a table keeps (DataTable::bindState), in Program::state() order. A
  /// state the Binding keeps itself ignores its entry.
  void* const* states{nullptr};
  std::size_t stateCount{0};

  /// Point range, in the Binding's (possibly permuted) index space.
  /// count == 1 is the element-wise form; nothing about the kernel changes.
  std::size_t first{0};
  std::size_t count{0};

  /// Opaque queue/stream, matching SeisSol's existing void* convention
  /// (Layer::synchronizeTo and friends). Null means synchronous on the host.
  /// Ignored by the interpreter and by RtcCpu.
  void* stream{nullptr};

  /// The identity of a point of the call across the partition, where the consumer knows it and
  /// the binding's table cannot (it moves the bases per call, a face after the other):
  /// identity(identityContext, point) for the points of [first, first + count). Null keeps the
  /// identity of the table (DataTable::setIdentity()). Read once, for the sample of the first call.
  std::uint64_t (*identity)(const void* context, std::size_t point){nullptr};
  const void* identityContext{nullptr};

  /// Whether point p of the call is point p of the binding, although the call moves bases of values
  /// per point: to another time, say, or to another simulation. A call that moves such a base and
  /// neither says this nor gives an identity is taken to be one of other points than the calls
  /// before it, and is not compared with the interpreter after the first one (samePoints()).
  bool fixedPoints{false};

  /// Whether the backend may open a parallel region.
  ///
  /// Default OFF, and that is a correctness default rather than a conservative
  /// one: the element-wise call site is a loop over faces that is itself
  /// already inside an OpenMP region, and nesting one there would be wrong
  /// regardless of how it performs. The dense run(table) path sets it.
  bool allowThreads{false};
};

/// What a consumer knows of a point of its table beside the inputs of the program, by name: where
/// the point lies, or in which cell (BackendOptions::pointValues).
using PointValues = std::function<std::vector<std::pair<std::string, double>>(std::size_t point)>;

// A prepared, ready-to-run instance of one Program against one Binding.
class Kernel {
  public:
  Kernel() = default;
  virtual ~Kernel() = default;
  Kernel(const Kernel&) = delete;
  Kernel& operator=(const Kernel&) = delete;
  Kernel(Kernel&&) = delete;
  Kernel& operator=(Kernel&&) = delete;

  // Fill the hoisted persistent slots. Must run once before the first run(),
  // and again after anything invalidating the invariants LowerOptions declared.
  //
  // Lower.h splits the program into a Precompute and a Run stage, and the split
  // is worthless if nothing triggers the first. It is a Kernel entry point
  // rather than something makeKernel does, for the simple reason that it needs
  // the DataTable and makeKernel does not get one.
  // Explicit rather than lazy on first run(): the cost is a full pass over the
  // point set including every hoisted grid lookup, and it belongs in a profile
  // where it is spent -- see the note on precompute() in Interp.h.
  virtual void precompute(const reader::scripting::DataTable& table) = 0;

  // Evaluate every point of the table.
  //
  // Not parallelised internally: the tile scratch of the interpreter is
  // per-instance state, so two threads in one run() would share one buffer.
  // Calling run() on one Kernel from several threads is therefore undefined, and
  // a caller wanting parallelism builds one Kernel per thread. An RTC backend may
  // parallelise internally later; that would be a strengthening of this
  // contract, not a change to it.
  //
  // Guarded: running a program with a Precompute stage before precompute() has
  // filled it reads uninitialised persistent slots, which is a silently wrong
  // result rather than a crash, so it is an error rather than a warning.
  virtual void run(const reader::scripting::DataTable& table) = 0;

  // Evaluate a range, with the column BASES supplied per call.
  //
  // run(table) evaluates a whole table, which is the wrong shape for a consumer
  // that asks for a few points many times, such as a boundary condition per face
  // and time step. Building a DataTable per face costs about 0.4 us, binding it
  // another 0.4 us, against 0.3 us to evaluate it -- the setup would cost more
  // than the arithmetic, and with a compiled kernel it would be 87% of the
  // total.
  //
  // So: bind ONCE against a representative table, then call this per face with
  // only the bases moved. Strides, offsets and types stay in the Binding, where
  // they belong -- they are identical for every face.
  //
  // This is what yateto and TensorForge spell PTR_BASED, and it is the right
  // shape here for the same reason: the indirection sits at FACE granularity,
  // so one pointer load amortises over the face's nodal points. An index list
  // would save four bytes per array per face, which at that amortisation is not
  // measurable.
  virtual void run(const KernelArgs& args) = 0;

  /// Reports a point that does not meet a check of the program (reportFailure()), which a call on
  /// a device could not: one of the calls since the last time that are done, so the caller waits
  /// for them first. Nothing on the host, where the call itself reports it.
  virtual void reportFailures() {}

  [[nodiscard]] virtual BackendKind kind() const = 0;
};

/// What the pool of a call covers, from which the sample of its record is chosen; what a tool needs
/// to know to choose the sample of all points from the records of the ranks (the specification's
/// "Evaluation record").
struct PoolScope {
  /// the points of the call
  std::size_t callPoints{0};
  /// whether the consumer gave the identities of the points (the global ids of their cells or
  /// faces, DataTable::setIdentity(), KernelArgs::identity); else they are the indices of the
  /// points in the call, which a partition changes
  bool globalIdentities{false};
  /// The closed part of the pool: every point of the call, or every point of a hash of its identity
  /// up to `bound` -- the points of the smallest hashes. The rules of the smallest hash, and those
  /// of the selects, choose from it.
  bool closedAll{true};
  std::uint64_t bound{0};
  /// the points of the closed part
  std::size_t closed{0};
  /// whether the groups and the extreme values were chosen from all points of the call (by what
  /// the backend wrote), or from the pool
  bool scanned{false};
};

/// How many points of the closed pool of a call a grid samples beyond its volume (the
/// specification's "Evaluation record"), per axis: below its first node, above its last, and at a
/// coordinate that is NaN -- many of them show a grid in another coordinate system, or with depth
/// for height. On the time axis of a grid with a window, the volume is that of the file.
struct ClampCount {
  /// the grid, by its name in the program, else its path
  std::string grid;
  std::vector<std::array<std::size_t, 3>> axes;
  /// the points counted
  std::size_t of{0};
};

/// A grid of a program as the evaluation record describes it: its file, the SHA-256 of the file
/// (as GridStore::load() read it), its variable and the names of its components; per axis what the
/// file says about it, and the geometry as derived -- the first node, the spacing and the nodes, on
/// the time axis of a grid with a window those of the window, with the slices of the file.
struct GridRecord {
  /// the grid, by its name in the program, else its path
  std::string grid;
  /// the file, or none for a grid whose knots and values its program gives (`inlined`)
  std::string path;
  bool inlined{false};
  std::string sha256;
  std::string variable;
  std::vector<std::string> components;
  struct Axis {
    reader::datafield::GridAxisInfo file;
    double min{0.0};
    /// the spacing of a uniform axis
    double spacing{0.0};
    /// whether the axis is knots, and its last knot then (the knots themselves are in the file,
    /// or in the program)
    bool knots{false};
    double max{0.0};
    std::size_t nodes{0};
    /// the slices of the file, on the time axis of a grid that changes in time; else 0
    std::size_t slices{0};
    [[nodiscard]] bool operator==(const Axis& other) const;
  };
  std::vector<Axis> axes;
  [[nodiscard]] bool operator==(const GridRecord& other) const;
};

/// The GridRecord of every grid of `program`, from `grids`, where they are loaded.
[[nodiscard]] std::vector<GridRecord> gridRecordsOf(const Program& program,
                                                    reader::datafield::GridStore& grids);

/// Where the lookups of a grid lie beyond its volume, at some points: per axis, per point an `or`
/// of the sides (Below, Above, Undefined), over all lookups of the grid.
struct GridClamps {
  static constexpr std::uint8_t Below = 1;
  static constexpr std::uint8_t Above = 2;
  static constexpr std::uint8_t Undefined = 4;
  std::vector<std::vector<std::uint8_t>> axes;
};

/// GridClamps of every grid of `program` (by GridId), at `points` points of the inputs `inputs`
/// ([input][point], in the order of Program::inputs(), and for a program with state its states
/// before after them), with the grids of `grids`: the interpreter evaluates the coordinates of
/// every lookup there. Nothing for a program without lookups, or one whose coordinates read a
/// contraction.
[[nodiscard]] std::vector<GridClamps> clampsAt(const Program& program,
                                               reader::datafield::GridStore& grids,
                                               const std::vector<double>& inputs,
                                               std::size_t points);

/// The pool of a call: the points the check of a backend judges and the sample of the record is
/// chosen from, in the order of the call, with their identities: its closed part, and the points
/// the rules over all points choose beyond it (PoolScope).
struct CallPool {
  std::vector<std::size_t> points;
  std::vector<std::uint64_t> identities;
  PoolScope scope;
  /// Whether the pool is the sample of an earlier call, whose points a later one is compared at:
  /// all of them are the sample of this one.
  bool followed{false};
};

/// What the check of a compiled backend found at the first call of its kernel (the specification's
/// check of a backend): the points of the call it compared, their inputs ([input][point], in the
/// order of the binding's inputs), the outputs the interpreter gives and those the backend wrote
/// ([output][point]), how many outputs deviate in their bits, and the largest deviation.
struct BackendComparison {
  /// the points of the sample of the record (see compareWithInterpreter()), and their identities
  std::vector<std::size_t> points;
  std::vector<std::uint64_t> identities;
  /// at how many points the backend was judged: the pool of the call
  std::size_t compared{0};
  PoolScope scope;
  /// the first point of the call: of the first calls of the kernels of one binding (the threads of
  /// a consumer), the record keeps the one that starts first, whichever finishes first
  std::size_t callFirst{0};
  std::vector<double> inputs;
  std::vector<double> interpreter;
  std::vector<double> backend;
  /// the types that the outputs of the backend are stored in (storedTypes()): what these make of
  /// the interpreter's values is what the backend's are compared with
  std::vector<reader::scripting::DataType> stored;
  std::size_t deviating{0};
  std::string worst;
  /// Compared against the perturbed reference (a backend on a GPU): the tolerance of each value,
  /// [output][point], c = 2 times the largest deviation of the perturbed evaluations from the
  /// reference, which are R = 8, and up to 512 while the backend lies beyond the tolerance of
  /// these; the points where one of them decides a select otherwise than the reference (unstable);
  /// and the largest ratio of a deviation of the backend to its tolerance.
  bool perturbed{false};
  std::vector<double> tolerance;
  std::vector<std::size_t> unstable;
  std::vector<std::uint64_t> unstableIdentities;
  double worstRatio{0.0};
  /// per grid, the points of the closed pool it samples beyond its volume
  std::vector<ClampCount> clamps;
  /// the grids of the program
  std::vector<GridRecord> grids;
};

/// Compares what a kernel wrote for `program` in the call of `table` (or of `args`, with `table`
/// null) with what the interpreter gives -- the program as written, nothing hoisted -- at a sample
/// of the points of the call. For a program with state, `states` are the states of the points of
/// the call before it ([state][point - first]), which the interpreter starts from, and the next
/// states are compared as well, following the outputs; nothing without them. Nothing for outputs
/// that cannot be read back. makeKernel() checks every compiled kernel so at its first call;
/// SEISSOL_EXPR_CHECK=error (the default) stops a run where it deviates, `warn` warns, `off` checks
/// nothing.
///
/// `perturbed` compares as for a backend on a GPU (the specification's "Checking a GPU backend"),
/// which contracts products into sums (LowerOptions::contract): against the tolerance of each
/// value from perturbed evaluations, which do so as well, rather than bit for bit.
[[nodiscard]] std::optional<BackendComparison>
    compareWithInterpreter(const Program& program,
                           const Binding& binding,
                           reader::datafield::GridStore& grids,
                           const reader::scripting::DataTable* table,
                           const KernelArgs* args,
                           bool perturbed = false,
                           const std::vector<double>* states = nullptr);

/// What a program reads at the points of a pool beside its inputs, read back from a device.
struct PoolOperands {
  /// for a program with state, the states of the points before the call, [state][point] in the
  /// order of Program::state()
  std::vector<double> states;
  /// for a program with contractions, the operands of one, on the host: those of the cells of the
  /// points, which ContractOperands::cellIndex finds by the number of a point in the call
  std::function<ContractOperands(MatrixId, BlockId)> contraction;
};

/// The same as for a backend on a GPU, from the inputs and outputs of the points of a pool read
/// back by whoever can (the backend): inputs[input * points + k] in the order of Program::inputs(),
/// backend[output * points + k], with the next states after the outputs. The backend is one of
/// `kind`; unless it computes as written (`strict`, BackendOptions::strict), it contracts products
/// into sums, and does not round division and square root in binary32 correctly through OpenCL.
/// `stored`: the types of the columns the outputs were read back from (storedTypes()), of the
/// compute type where it is empty. Nothing for a program with state or contractions whose operands
/// `operands` does not have.
[[nodiscard]] std::optional<BackendComparison>
    compareValues(const Program& program,
                  reader::datafield::GridStore& grids,
                  const CallPool& pool,
                  const std::vector<double>& inputs,
                  const std::vector<double>& backend,
                  BackendKind kind,
                  bool strict,
                  const std::vector<reader::scripting::DataType>& stored = {},
                  const PoolOperands& operands = {});

/// Whether the points of a call of a kernel of `binding` (with `args` null, of its table) are those
/// of an earlier one, in which `point` had the identity `identity`: where the call names its
/// points, by that name; else, where it says so (KernelArgs::fixedPoints) or moves no base of
/// values per point (a per-call base of the coordinates of a face, say, makes the same index
/// another point).
[[nodiscard]] bool samePoints(const Binding& binding,
                              const KernelArgs* args,
                              std::uint64_t identity,
                              std::size_t point);

/// The types of the columns that `binding` stores the outputs of its program in, in their order. A
/// program may compute in another one: the slip of a script (`FL = 36`) in binary64, for slip rates
/// in binary32. What its kernel wrote is compared with what these columns make of the interpreter's
/// values, which a record keeps as they are.
[[nodiscard]] std::vector<reader::scripting::DataType> storedTypes(const Binding& binding);

/// Adds to `pool` the points that the rules over all points of a call of `count` points from
/// `first` choose, from what a backend wrote there (`outputs`, [output][point - first]) and the
/// group of each point (`groups`, [point - first], empty for a program without the input `group`):
/// per group the two points of the smallest hash of their identity, per output those of its
/// smallest and its largest value -- for a backend whose values are read back in one piece.
void scanValues(const Program& program,
                std::size_t first,
                std::size_t count,
                const std::function<std::uint64_t(std::size_t)>& identity,
                const std::vector<std::vector<double>>& outputs,
                const std::vector<double>& groups,
                CallPool& pool);

/// What the interpreter gives for `program` -- as written, in its compute type -- at `points`
/// points of the inputs `inputs` ([input][point], in the order of Program::inputs()), with the
/// grids of `grids`: [output][point]. Where `branches` is not null, per select (by its instruction)
/// the branch each point takes, 1 for the first. For a program with state, from the states
/// `states` ([state][point]), with the next states after the outputs. For a program without
/// contractions, of which the inputs and the states of a point are all it reads: what a record
/// holds of a point.
///
/// A point that does not meet a check of the program, or a sample a check of a grid refuses, is
/// reported by reportFailure(), with `raise`.
[[nodiscard]] std::vector<double>
    interpretValues(const Program& program,
                    reader::datafield::GridStore& grids,
                    const std::vector<double>& inputs,
                    std::size_t points,
                    std::map<std::size_t, std::vector<std::uint8_t>>* branches = nullptr,
                    const std::vector<double>* states = nullptr,
                    bool raise = false);

/// A point that does not meet a check of a program, or a sample that a check of a grid refuses (a
/// sample beyond a grid that fails there, at a time its window does not hold): what
/// reportFailure() throws where it is asked to, rather than end the run.
class EvaluationError : public std::runtime_error {
  public:
  using std::runtime_error::runtime_error;
};

/// Ends the run with `message`, which says what a check found (logError()) -- once, where several
/// threads find something at a time; with `raise`, throws EvaluationError, for a caller that goes
/// on, such as the Python module or a test.
void reportFailure(const std::string& message, bool raise);

/// What the point `point` of a call is reported with that does not meet the check `check` of
/// `program`: the message of the check and where it stands, and of the inputs of the point
/// (`inputs`, in the order of Program::inputs()) those the check reads, the coordinates and the
/// time, by the names the check gives them (CheckSpec::names); and what `values` adds to them.
[[nodiscard]] std::string failedCheckMessage(const Program& program,
                                             std::int32_t check,
                                             std::size_t point,
                                             const std::vector<double>& inputs,
                                             const PointValues& values = {});

/// Reports what the kernels on the device found since the last time, and the copies of the grids
/// they sample: a point that does not meet a check of a program (Kernel::reportFailures()), or a
/// sample that a check of a grid refuses. The simulation asks once the work of an epoch on the
/// device is done, before anything of it is written: neither an output nor a checkpoint then holds
/// values of a run that has failed. Nothing in a build without a device.
void reportDeviceFailures();

/// Reports which of the `count` points from `first` of a call (of `table`, or of `args`, with
/// `table` null) does not meet a check of `program`, where a compiled kernel found that one does
/// and wrote none of them: the interpreter evaluates them again, and names the point
/// (failedCheckMessage()).
void reportFailedPoints(const Program& program,
                        const Binding& binding,
                        reader::datafield::GridStore& grids,
                        const reader::scripting::DataTable* table,
                        const KernelArgs* args,
                        std::size_t first,
                        std::size_t count,
                        bool raise,
                        const PointValues& values);

/// The size of the pool of a call on a device, whose values are copied from there.
inline constexpr std::size_t DevicePoolSize = 1024;

/// The pool of a call on a device: its `size` points of the smallest hash of their identity, and
/// their identities; the groups and the extreme values are chosen from it.
[[nodiscard]] CallPool devicePool(std::size_t first,
                                  std::size_t count,
                                  const std::function<std::uint64_t(std::size_t)>& identity,
                                  bool globalIdentities,
                                  std::size_t size = DevicePoolSize);

/// Where the evaluation records of the programs go (the specification's "Evaluation record"): one
/// file per program and backend, written at the first call of its kernel, with the program in the
/// normal form and its fingerprint, the build (`build`, lines as they are), the backend and the
/// compute type, what the check of the backend found, and the sample of points with their inputs
/// and the outputs of the interpreter and of the backend, in hexadecimal. Empty writes none.
///
/// Every rank writes the records of what it evaluates, named with `rank`. The sample of each is
/// chosen by the hashes of the identities of the points and over all points of the call, so that
/// the union over the ranks holds the sample of the whole point set, which a tool chooses from them
/// (mergeRecords(), Record.h): exactly for the rules of the smallest hash, the groups and the
/// extreme values; for the selects where the closed pools of the ranks reach far enough.
void setRecordDirectory(const std::string& directory,
                        const std::vector<std::string>& build = {},
                        int rank = 0);

/// Whether a call of `tiles` tiles of a kernel spreads over the threads: where OpenMP runs, the
/// call is not made inside a parallel region (a consumer that gives every thread a kernel of its
/// own), and it has a few tiles per thread. What a call of a table does, and one of KernelArgs that
/// allows it (KernelArgs::allowThreads).
[[nodiscard]] bool spreadOverThreads(std::size_t tiles);

/// Whether the compiled kernels are checked at their first call (SEISSOL_EXPR_CHECK is not off).
[[nodiscard]] bool backendChecks();

/// Logs what the check of the first call of the `kind` kernel of `program` found, and stops the
/// run where it deviates, unless SEISSOL_EXPR_CHECK=warn. With `binding`, of which the points of
/// the sample are, the record follows the later calls of the kernels of that binding.
void reportComparison(const Program& program,
                      BackendKind kind,
                      const BackendComparison& found,
                      const Binding* binding = nullptr,
                      reader::datafield::GridStore* grids = nullptr);

/// The same for a later call of a kernel on a device, the `calls`-th that reached the points of the
/// sample of the first one, compared at these (CallPool::followed): warns where it deviates, and
/// becomes the last call of the record of the first one, which is of the same `binding`, on disk at
/// the end of the run (finishRecords()) or where it deviates. The host compares the last call of a
/// run instead, whose values it can read at every call.
void reportLaterComparison(const Program& program,
                           BackendKind kind,
                           const BackendComparison& found,
                           const Binding* binding,
                           std::size_t calls);

/// What a consumer evaluates `program` for, which the records of `program` name in their head as
/// `source`: the program as it was written, before the consumer rewrote it for its data (its
/// contractions, its compute type), by the fingerprint that the output files name, say. Given
/// before the first call of a kernel of `program`.
void recordSource(const Program& program, const std::string& source);

/// The identities of the points of the samples of the records of `program` on this rank, where it
/// is recorded; empty otherwise. Where a consumer gives what it made of the values of the program
/// (recordConsumer()).
[[nodiscard]] std::vector<std::uint64_t> recordedIdentities(const Program& program);

/// Adds to the records of `program` what its consumer made of the values of the program at the
/// points of their samples (the specification's third layer): under `title`, per identity of a
/// point the values named `names` -- the material of a cell after averaging, say. Rewrites the
/// records. A layer of the same title and names gains the rows, a later one of a point replacing
/// the earlier; one of other names replaces it.
void recordConsumer(const Program& program,
                    const std::string& title,
                    const std::vector<std::string>& names,
                    const std::map<std::uint64_t, std::vector<double>>& rows);

/// Completes the evaluation records at the end of a run: per record, the last call that reached
/// the points of its sample (the specification's last call of a consumer that calls a program
/// repeatedly), with what they read before it -- their states included -- and what the kernel
/// gave, evaluated again by the interpreter where all a point reads is in the record. Of a kernel
/// on a device, it is the last call that was compared (reportLaterComparison()).
void finishRecords();

/// The points of a call of `count` points from `first` the check compares: all of them up to 64,
/// else 64 spread evenly over the call, its first and its last among them.
[[nodiscard]] std::vector<std::size_t> samplePoints(std::size_t first, std::size_t count);

/// How a compiled CPU kernel takes the points of a tile: one point through the whole program after
/// the other, or one instruction over a block of points after the other (see RtcCpu.h). Auto
/// chooses by the depth of the program.
enum class KernelShape : std::uint8_t { Auto, Point, Tile };

struct BackendOptions {
  BackendKind preferred{BackendKind::Interpreter};
  bool allowFallback{true}; // fall back to Interpreter if `preferred` is unusable
  std::size_t tileSize{0};  // 0 = pick from the program's live-value count
  /// The device queue, for backends that need one to compile as well as to
  /// launch: a `sycl::queue*` for BackendKind::RtcOpenCl. Ignored by every
  /// other backend, which take their stream per call through KernelArgs.
  ///
  /// It is here rather than in KernelArgs because the OpenCL path builds its
  /// kernel bundle from the queue's CONTEXT, which happens once at prepare()
  /// and not per launch.
  void* deviceQueue{nullptr};

  /// Target architecture for `preferred`, and for that backend ONLY: "native"
  /// or "skylake" for RtcCpu, "80" for NVRTC, "gfx90a" for HIPRTC.
  ///
  /// It is per-backend by nature, so makeKernel CLEARS it when it falls back to
  /// a different one -- otherwise a GPU run that falls back to the compiled CPU
  /// kernel hands "-march=80" to the host compiler, which fails the compile and
  /// silently drops another level to the interpreter. Empty means each backend
  /// picks its own default.
  std::string arch;

  // makeKernel owns the lowering -- a backend consumes a LoweredProgram, not a
  // Program -- so the only way a caller can declare what is invariant is through
  // here. Lower.h makes hoisting opt-in precisely because the failure mode of
  // getting it wrong is a stale value rather than a crash; the analytic boundary
  // condition, with its points fixed and its time moving, is the case the
  // hoisting exists for.
  LowerOptions lowering;

  /// Skip the summary line a kernel logs when it is made: for the second and later kernels of
  /// one program, e.g. one per thread.
  bool quiet{false};

  /// The shape of a compiled CPU kernel; for the RtcCpu backend only.
  KernelShape shape{KernelShape::Auto};

  /// Whether a device kernel computes as written: without contracting products into sums
  /// (LowerOptions::contract), and with correctly rounded division and square root through OpenCL.
  /// A device kernel does so as well where the run asks for it (ScriptSettings::strict); the
  /// interpreter and the compiled CPU kernels always do.
  bool strict{false};

  /// What a call does where a point does not meet a check of the program, or a check of a grid
  /// refuses a sample: it ends the run, or throws EvaluationError (reportFailure()). A device
  /// kernel does so when it is asked (Kernel::reportFailures(), reportDeviceFailures()), or in a
  /// call without a stream; what a grid refuses there always ends the run.
  bool raise{false};

  /// What the message of a point that does not meet a check says of it beside the inputs of the
  /// program: its coordinates, where the program does not read them, or its cell.
  PointValues pointValues;
};

// Chooses a backend, compiles if needed, and returns the prepared kernel.
// Never returns null: on a compilation failure with allowFallback it logs a
// warning and returns the interpreter. Writes to `binding` and `grids`, see
// below.
//
// The persistent buffer is sized here because its slot count is a property of
// the LOWERING (declared state plus hoisted values) and Binding::bind() sees
// only the Program. Binding owns the storage -- Program.h puts it next to the
// point set and the permutation it is indexed by -- so sizing it means writing
// to the Binding. Re-sizing is a no-op when the shape already matches, which is
// what lets two kernels over one Binding share the state rather than the second
// one resetting it.
//
// The program's grids are interned into `grids` and the store is loaded here,
// so that a Lookup's dimension and component can be checked against the real
// file once, loudly, instead of being discovered per tile. A caller that makes
// its kernels on some ranks only interns the grids of its program on all ranks
// before (internGrids()): loading is collective where it opens or sizes a grid
// (GridStore::load()).
std::unique_ptr<Kernel> makeKernel(const Program& program,
                                   Binding& binding,
                                   reader::datafield::GridStore& grids,
                                   const BackendOptions& options);

/// The index in the store of a dataset that is no grid: data on the mesh, which the consumer binds
/// per cell through input channels (reader::datafield::sampledAtCoordinates()).
inline constexpr std::size_t NoStoreGrid = static_cast<std::size_t>(-1);

/// Interns the grids of `program` into `grids` and loads them; their indices in the store, by
/// GridId, NoStoreGrid for data on the mesh. Collective where it opens or sizes a grid
/// (GridStore::load()): a script whose kernels are made on some ranks only -- where a cluster has a
/// face of its boundary, say -- calls this on all ranks when it is loaded, so that the store opens
/// the same grids in the same order on all of them, and making a kernel later finds them open.
std::vector<std::size_t> internGrids(const Program& program, reader::datafield::GridStore& grids);

/// The arrays of the grids of a program for the proofs of its checks (Domain::grid), where what
/// they hold does not change.
struct KnownGrids {
  /// by GridId; null for a grid that is not known
  std::vector<const reader::datafield::ArrayView*> arrays;
  /// by GridId why a grid is not known, as "it is time-dependent"; empty for one that is
  std::vector<std::string> unknown;

  /// Whether all are known.
  [[nodiscard]] bool complete() const;
  /// The arrays, as a domain takes them: the store they are in has to outlive it.
  [[nodiscard]] std::function<const reader::datafield::ArrayView*(GridId)> view() const;
};

/// Interns the grids of `program` into `grids` and loads them, as internGrids() does, but for those
/// that hold more or other values than the store could show: data on the mesh, a time-dependent
/// grid, one whose file is missing, and one of more than `mostValues` values.
[[nodiscard]] KnownGrids loadKnownGrids(const Program& program,
                                        reader::datafield::GridStore& grids,
                                        std::size_t mostValues);

// --- deferred backends -------------------------------------------------------
// Present as declarations so the decision is recorded in the interface rather
// than in a commit message. Both currently logError on construction.
//
// Texture: hardware trilinear sampling of a device-resident grid. Deferred
// because it is fp32-only and the interpolation weights are quantised to 8–9
// bits of subpixel precision, which breaks CPU/GPU reproducibility — acceptable
// for a material lookup, not acceptable as a default.
//
// Distributed: grids sharded across ranks rather than replicated. Deferred
// because full replication in host memory covers the current models, and
// sharding needs the sub-box/halo analysis on Lookup coordinate arguments
// before it can be correct.
std::unique_ptr<Kernel> makeTextureKernel(const Program& program,
                                          Binding& binding,
                                          reader::datafield::GridStore& grids);
std::unique_ptr<Kernel> makeDistributedKernel(const Program& program,
                                              Binding& binding,
                                              reader::datafield::GridStore& grids);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_BACKEND_H_
