// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_PROGRAM_H_
#define SEISSOL_SRC_EXPR_PROGRAM_H_

// A `Program` is what a frontend produces and a backend consumes: an arena, one
// DAG root per named output, the inferred input/output signature, and the list
// of external data grids the DAG references.
//
// SIGNATURE IS INFERRED, NOT DECLARED. A reader that takes
// `M.input_parameters` / `M.output_parameters` on trust matches them against
// DataTable column names inside every call(), and a mismatch silently resolves
// a name to the wrong column. Here the frontend reports what the DAG actually
// reads and writes, and Binding checks it against the table once.
//
// TYPING: a Program computes in ONE type, chosen per Program (its compute type), except where the
// script converts a value to another floating-point type (Kind::Cast, a typed state; see
// ValueType): then that value and what is computed from it have that type, until the script
// converts it back. There is no implicit conversion, so a script is valid in every compute type or
// in none; typed() resolves the type of every value and rejects mixed operands. Conversion from and
// to the columns happens at the DataTable boundary, in the type the backends move the data in
// (dataType(): the compute type, or binary64 where a value is in binary64). The integer
// `group`/`sim` columns are read in a floating-point type as well: with binary32, integer channels
// above 2^24 lose exactness. Group and fault tag ids are far below that; if that ever stops being
// true, this is the assumption that breaks, not something subtler.

#include "Expr/Ir.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"

#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

// The type every intermediate value is computed in. F32 exists for the
// per-timestep GPU path, where fp64 throughput is 1/32–1/64 on most parts.
//
// I64 and Bool are the types of instructions and transients the lowering
// introduces (ValueType::I64, ValueType::Bool), never the compute type of a
// program, nor the type its data moves in.
enum class ComputeType : std::uint8_t { F32, F64, I64, Bool };

/// The settings of the scripts of a run, from the section `&scripts` of its parameter file, and the
/// values it gives every script: SeisSol sets them once, when it starts (setScriptSettings()), and
/// a process that does not set them has the defaults. They are settings of the run rather than of
/// the environment, because they change the values a run computes.
struct ScriptSettings {
  /// The compute type of the scripts evaluated per time step or per output (stepComputeType());
  /// none for that of each configuration.
  std::optional<ComputeType> precision;
  /// Whether a device computes those as written: without contracting a product and a sum into a
  /// fused multiply-add, and with correctly rounded division and square root through OpenCL. The
  /// interpreter and the compiled CPU kernels compute so anyway.
  bool strict{false};
  /// The inputs whose values the run gives every script, by name (supplyRunInputs()): `g`, the
  /// gravitational acceleration of the parameter file.
  std::map<std::string, double> runInputs;
};

/// Sets the settings of the scripts of the run, before a script is compiled.
void setScriptSettings(ScriptSettings settings);

/// The settings of the scripts of the run (setScriptSettings()).
[[nodiscard]] const ScriptSettings& scriptSettings();

// The compute type of a program that a consumer evaluates per time step (or per output) on data of
// the type `real`, i.e. in the precision of a configuration: binary32 on binary32 data, binary64
// otherwise. `precision` in `&scripts` (ScriptSettings::precision) sets it for all of them instead,
// e.g. for a script whose time has to be resolved finer than binary32 resolves it late in a run
// (1.9e-6 s at 20 s). The consumers that evaluate once, at setup, compute in binary64.
[[nodiscard]] ComputeType stepComputeType(reader::scripting::DataType real);

template <typename RealT>
[[nodiscard]] ComputeType stepComputeType() {
  return stepComputeType(reader::scripting::DataTypeTraits<RealT>::Type);
}

struct VarSpec {
  std::string name;
  reader::scripting::DataType type{reader::scripting::DataType::F64};
};

// A state slot is a program-owned, point-indexed value that survives across
// run() calls. It exists because a script can *invent* an
// accumulator that no consumer knows about: `acc = acc + f(x,t)*dt` has no
// DataTable column to bind to, and Binding::bind would reject it as "required
// input with no matching column". That would break exactly the property this
// header is built around — the signature being inferred rather than declared.
//
// The IR stays pure: the state is read
// as an ordinary Field channel and written by an ordinary DAG root. What is
// stateful is the storage, which lives in Binding, next to the point set whose
// identity it depends on, and next to the permutation that reorders it.
//
// SEMANTICS ARE PARALLEL ASSIGNMENT, NOT SEQUENTIAL. Every state root is
// evaluated against the values from the *previous* call, then all state slots
// are written. Two states referring to each other are therefore well defined and
// order-independent. This falls out of the lowering (all stores happen at the
// end of a tile), but it is a promise, not an accident.
struct StateSpec {
  std::string name;    // the Field channel name the DAG reads it back through
  double initial{0.0}; // value on the first call, and after every rebind
  NodeId root{NoNode}; // DAG root producing the value for the next call
  // the type of the value (see ValueType); its root has the same type
  ValueType type{ValueType::Real};
};

// The form of a matrix a Kind::Contract node contracts against: `rows` points per cell (the row is
// the point within its cell), `cols` coefficients per cell, entry (p, m) at p + m *
// leadingDimension -- the point-fastest layout of numerical::projection::Table.
//
// Only the form is part of the program, because loop bounds and addressing depend on it; the
// matrix itself is bound like a column base, so the subcells of a refined output share one program
// and change one pointer between calls.
struct MatrixShape {
  std::size_t rows{0};
  std::size_t cols{0};
  std::size_t leadingDimension{0};

  bool operator==(const MatrixShape& other) const {
    return rows == other.rows && cols == other.cols && leadingDimension == other.leadingDimension;
  }
  bool operator!=(const MatrixShape& other) const { return !(*this == other); }
};

struct MatrixSpec {
  std::string name; // what the binding resolves it by
  MatrixShape shape;
};

// A vector of `length` coefficients per cell for ONE named quantity. One block per quantity rather
// than one block with a component index: the contraction stays binary, and quantities may live in
// different arrays.
struct BlockSpec {
  std::string name; // what the binding resolves it by
  std::size_t length{0};
};

/// A condition every point of a call has to meet (`check c, "message"` in the core format): true
/// where `root` is not zero, a NaN included. Where it is not, the call fails, and the consumer
/// reports the message with the point and its inputs. It carries easi's "could not find a model
/// for the point" into the program, where a chain of selects would give its last branch instead.
struct CheckSpec {
  NodeId root{NoNode};
  std::string message;
  /// What the report calls an input that a consumer named itself: the `t` of a script at the time
  /// point of this check, say, by the name of that input.
  std::map<std::string, std::string> names;
};

/// The names a frontend gave a grid and its components, which the core format prints: a
/// Kind::Lookup holds the component as its index in the file, and a GridDesc no names.
struct GridNames {
  std::string name;
  std::vector<std::string> components;
};

/// A line of provenance (`meta` in the core format): a key and its values, strings or whole
/// numbers (`quoted` false). It does not change what the program computes, so neither the
/// canonical form nor the fingerprint has it.
struct MetaValue {
  std::string text;
  bool quoted{true};
};
struct MetaEntry {
  std::string key;
  std::vector<MetaValue> values;
};

/// Where in the source a frontend translated: the file, and the line and the column there, counted
/// from 1 (`meta line` of the core format).
struct SourcePosition {
  std::string file;
  int line{0};
  int column{0};
  [[nodiscard]] bool operator==(const SourcePosition& other) const = default;
  /// `file:line:column`, or `line:column` without a file
  [[nodiscard]] std::string text() const;
};

/// ` (from a:1:2, b:3:4)` for `positions`, nothing for none: what a message appends to a construct.
[[nodiscard]] std::string fromText(const std::vector<SourcePosition>& positions);

/// What a construct of a program was translated from: a definition by its node, a state or an
/// output by its name, at `position`. Like the names, it does not change what the program computes,
/// so neither the canonical form nor the fingerprint has it.
struct SourceOf {
  enum class What : std::uint8_t { Node, State, Output };
  What what{What::Node};
  NodeId node{NoNode};
  std::string name;
  SourcePosition position;
  [[nodiscard]] bool operator==(const SourceOf& other) const = default;
};

class Program {
  public:
  [[nodiscard]] const Arena& arena() const { return arena_; }
  [[nodiscard]] Arena& arena() { return arena_; }

  [[nodiscard]] const std::vector<VarSpec>& inputs() const { return inputs_; }
  [[nodiscard]] const std::vector<VarSpec>& outputs() const { return outputs_; }
  [[nodiscard]] const std::vector<StateSpec>& state() const { return state_; }

  // roots()[i] is the DAG root producing outputs()[i].
  [[nodiscard]] const std::vector<NodeId>& roots() const { return roots_; }

  // The conditions every point has to meet, in the order they are checked.
  [[nodiscard]] const std::vector<CheckSpec>& checks() const { return checks_; }

  // Every external grid the DAG references, in GridId order.
  [[nodiscard]] const std::vector<reader::datafield::GridDesc>& grids() const { return grids_; }

  // The names of the grids and their components, by GridId, where a frontend gave them (empty
  // otherwise). They travel with the grids (GridDesc::name), through every rebuild of a program.
  [[nodiscard]] std::vector<GridNames> gridNames() const;
  void nameGrid(GridId grid, GridNames names);

  // The provenance of the program, in the order it was given.
  [[nodiscard]] const std::vector<MetaEntry>& meta() const { return meta_; }
  void addMeta(MetaEntry entry) { meta_.push_back(std::move(entry)); }

  // Where its definitions, states and outputs come from in the source a frontend translated, in
  // the order given; a construct may have several (equal expressions are one definition), and the
  // same twice where it was given twice (the printer writes it once).
  [[nodiscard]] const std::vector<SourceOf>& sources() const { return sources_; }
  void addSource(SourceOf source) { sources_.push_back(std::move(source)); }
  // The positions of output `o`: its own, then those of the definition that computes it.
  [[nodiscard]] std::vector<SourcePosition> sourcesOfOutput(std::size_t o) const;
  // The positions of the definition `node`.
  [[nodiscard]] std::vector<SourcePosition> sourcesOfNode(NodeId node) const;

  // The matrices and blocks contractions read, in MatrixId and BlockId order.
  [[nodiscard]] const std::vector<MatrixSpec>& matrices() const { return matrices_; }
  [[nodiscard]] const std::vector<BlockSpec>& blocks() const { return blocks_; }

  // Points per cell of the point set, as the matrices fix it (their row count, the same for all of
  // them); 0 for a program without matrices, whose points need not form cells.
  [[nodiscard]] std::size_t pointsPerCell() const {
    return matrices_.empty() ? 0 : matrices_.front().shape.rows;
  }

  [[nodiscard]] ComputeType computeType() const { return computeType_; }
  void setComputeType(ComputeType t) { computeType_ = t; }

  // The interval of its calls (`every` in the core format), in the unit of the time `t`: the
  // program is called at the multiples of it, 0 the first, whatever else its consumer does then.
  // There its states are updated and its checks tested, and in between its outputs are those of the
  // last call. None where the consumer chooses the calls: after the time steps for a program with
  // state, when it needs the values for one without. Such a program is one whose consumer keeps to
  // it (DerivedOutput.h), and every other one refuses it.
  [[nodiscard]] const std::optional<double>& callInterval() const { return callInterval_; }
  void setCallInterval(std::optional<double> interval) { callInterval_ = interval; }

  // Canonical byte form of everything the emitted kernel depends on, and of
  // the interval of the calls, without which programs of other values would be
  // the same one; nothing else. Deterministic across runs and builds: the walk is a
  // depth-first post-order from the roots in root order, visiting children in
  // Arena::children() order, so the result is a function of the DAG's *shape*
  // and not of NodeId values, which in turn depend on frontend construction
  // order. Channel names are absent — Binding resolves them to slot indices, so
  // they do not reach the emitter; a Field is serialised as its index in
  // inputs() or state(). Grid file paths are absent for the same reason, which
  // is why GridDesc has to supply canonicalKey().
  [[nodiscard]] std::string canonicalForm() const;

  // Stable, backend-independent fingerprint of the whole program. Used as the
  // kernel-cache key and as the identity for "have I already compiled this".
  //
  // This is the hash of canonicalForm(), and the cache is expected to keep the
  // bytes and compare them on a hit rather than trusting 64 bits. A fingerprint
  // collision does not produce a diagnostic, it produces a silently wrong kernel;
  // the string compare costs nothing at cache-lookup frequency. Lowering options
  // (LICM configuration) are deliberately NOT in here — they shape the kernel but
  // not the program, and the cache mixes them in alongside arch and backend.
  [[nodiscard]] std::uint64_t fingerprint() const;

  // --- construction (frontends only) ---
  void addOutput(const std::string& name, reader::scripting::DataType type, NodeId root);
  void addInput(const std::string& name, reader::scripting::DataType type);
  void addState(const std::string& name,
                double initial,
                NodeId root,
                ValueType type = ValueType::Real);
  GridId internGrid(const reader::datafield::GridDesc& desc);
  void addCheck(NodeId root, std::string message, std::map<std::string, std::string> names = {}) {
    checks_.push_back(
        CheckSpec{.root = root, .message = std::move(message), .names = std::move(names)});
  }
  // `check` of `other`, whose condition is `root` here, with where it stands in the source.
  void addCheckOf(const Program& other, const CheckSpec& check, NodeId root);
  // Leaves out the checks for which `keep`, by their number, is false: those that are known to hold
  // (Proofs.h). What they alone read stays an input of the program, which nothing reads.
  void keepChecks(const std::vector<bool>& keep);
  // The checks of `other`, with their roots mapped by `map` (by NodeId of `other`; the same ids
  // where it is empty): what a frontend program carries along when it is rebuilt.
  void addChecksOf(const Program& other, const std::vector<NodeId>& map = {});

  // The same program -- its arena, inputs, grids, matrices and blocks -- that computes `roots` as
  // the outputs `names`, F64, and has no state, no check and no interval: what evaluates a part of
  // a program with the binding of the program, the operands of its contractions included.
  [[nodiscard]] Program withRoots(const std::vector<std::string>& names,
                                  const std::vector<NodeId>& roots) const {
    Program part = *this;
    part.outputs_.clear();
    part.roots_.clear();
    part.state_.clear();
    part.checks_.clear();
    part.callInterval_.reset();
    for (std::size_t i = 0; i < roots.size() && i < names.size(); ++i) {
      part.addOutput(names[i], reader::scripting::DataType::F64, roots[i]);
    }
    return part;
  }

  // Returns the id of the matrix or block of that name, declaring it first if needed. Throws
  // std::invalid_argument if the name is known with another shape or length, and for a matrix whose
  // row count differs from the ones already declared: the point set has one cell structure.
  MatrixId internMatrix(const std::string& name, const MatrixShape& shape);
  BlockId internBlock(const std::string& name, std::size_t length);

  private:
  Arena arena_;
  std::vector<VarSpec> inputs_;
  std::vector<VarSpec> outputs_;
  std::vector<StateSpec> state_;
  std::vector<NodeId> roots_;
  std::vector<CheckSpec> checks_;
  std::vector<reader::datafield::GridDesc> grids_;
  std::vector<MetaEntry> meta_;
  std::vector<SourceOf> sources_;
  std::vector<MatrixSpec> matrices_;
  std::vector<BlockSpec> blocks_;
  ComputeType computeType_{ComputeType::F64};
  std::optional<double> callInterval_;
};

/// The first check of `program`, `"no root" (from lib.sderiv:3:5)`, for a message that names no
/// point: it may be one of a function of a library.
[[nodiscard]] std::string firstCheckText(const Program& program);

/// The nodes that the outputs, the states and the checks of `program` read, directly or through
/// others, in ascending order: operands before what reads them.
[[nodiscard]] std::vector<NodeId> nodesRead(const Program& program);

/// How many operations `program` has: the nodes it reads (nodesRead()) but for the inputs, the
/// states and the constants, the definitions of its normal form (Core.h).
[[nodiscard]] std::size_t operationsOf(const Program& program);

/// From how many operations on a program is unusually large. There is no largest size, as what a
/// machine can handle depends on it; but GCC takes half a minute for a kernel of so many, and
/// minutes for one of a few times as many.
inline constexpr std::size_t UnusualOperations = 10000;

/// The warning about a program of `operations` operations: a sentence on it, `it has 23456
/// operations, ...`, without a period; empty, unless they are unusually many.
[[nodiscard]] std::string sizeWarning(std::size_t operations);

// Structural checks that do not need a DataTable: every Field channel is
// declared as an input or a state, every root is in range, no Lookup references
// an out-of-range GridId, every contraction names a declared matrix and block of
// matching length, and arities match. Declared state (Program::state()) is the
// way to keep a value across calls.
//
// Throws std::invalid_argument; the caller turns that into logError.
void validate(const Program& program);

// The names of the channels (inputs and states) the expressions under `roots` read.
[[nodiscard]] std::set<std::string> channelsRead(const Program& program,
                                                 const std::vector<NodeId>& roots);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_PROGRAM_H_
