// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_IR_H_
#define SEISSOL_SRC_EXPR_IR_H_

// Shared expression IR: a hash-consed Arena of Nodes, with pointwise ops (Fn).
//
//   * `arity(Fn)` is a table: Select is ternary, and the comparison ops sit
//     between the unary and the binary ones, so the enum order carries no
//     meaning.
//   * `Node` has a third fixed child `c` (Select) and an (argBegin,argCount)
//     span for variable-arity nodes (Lookup coordinates, d = 1..6).
//   * `Kind::Lookup` samples an external data grid. In this IR `Kind::Field` is a
//     named input channel, and an ASAGI-style data grid is a "grid" everywhere.
//   * There are no kinds for time integrals, temporal reductions, derivatives or
//     the output cadence: a state, the inputs `int_q` and `dx_q` of derived
//     outputs and the cadence of the consumer express them.
//   * Const interning keys on the bit pattern, not on `==` (see NodeEq).

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <functional>
#include <string>
#include <unordered_map>
#include <vector>

namespace seissol::expr {

using NodeId = std::int32_t;
inline constexpr NodeId NoNode = -1;

using GridId = std::int32_t;
inline constexpr GridId NoGrid = -1;

// A bound projection matrix and a bound per-cell coefficient vector, see Kind::Contract.
using MatrixId = std::int32_t;
inline constexpr MatrixId NoMatrix = -1;

using BlockId = std::int32_t;
inline constexpr BlockId NoBlock = -1;

// Upper bound on Lookup coordinate count, from the grid dimensionality easi
// supports. Bounded so a Lookup's argument span always fits a small stack array.
inline constexpr std::int32_t MaxLookupDimension = 6;

// Upper bound on the values of a percentile: what a GPU thread keeps in its local memory to select
// from (720 of a RotD50 in steps of a quarter degree fit).
inline constexpr std::int32_t MaxPercentileValues = 1024;

// The type of a value. A program computes in its compute type (Program::computeType(), which the
// consumer chooses, e.g. binary32 in a single-precision build): that is Real. Where a script
// converts a value to binary64 (or binary32), that value has this type, and so has everything
// computed from it, until it is converted back (to Real). There is no implicit conversion: the
// operands of an operation have one type, apart from literals, which take the type of the others
// (see typed()). So a script is valid or not independently of the compute type it runs in.
//
// I64 and Bool are the lowering's, never a script's: a whole number (the indices and offsets of a
// written-out lookup, exact as 64-bit integers where binary64 would cost a device with little
// binary64 throughput dearly), and the truth value of a comparison, which a select takes as its
// condition and `and` and `or` combine. A comparison of type Bool compares its operands in their
// own type; a select with a Bool condition chooses between operands of its own type. Elsewhere the
// operands of an operation have its type, as above; a comparison in a script stays 0 or 1 in the
// type of its operands.
enum class ValueType : std::uint8_t { Real, F32, F64, I64, Bool };

const char* name(ValueType type);

enum class Kind : std::uint8_t {
  Const,  // literal
  Field,  // named input channel (vx, x, t, group, …) — resolved via Binding
  PW,     // pointwise op, arity from the Fn
  Lookup, // sample an external data grid at the given coordinates
  // A value the point obtains from a contraction rather than from a column:
  //   value[p] = sum_m M[p mod rows][m] * block[cell(p)][m],  cell(p) = p / rows
  // with M a bound matrix (MatrixId) and the block a bound vector per cell (BlockId). A leaf:
  // both operands are bound inputs, not DAG values. Every point computes its own dot product,
  // so points stay independent of each other.
  Contract,
  Cast, // the value of `a`, converted to Node::type
  // The parts of a lookup once the lowering has written it out (expandLookups()), never in the
  // program of a frontend: a field of the geometry of a grid (Node::comp holds the GridField,
  // Node::axis the axis), the same at all points, read where and when the kernel runs; and the
  // element of component Node::comp of the array of a grid at the offset Node::a (I64), in
  // binary64 -- or, for a component below zero, the knot of axis a at that offset (-1 - 2 a), or
  // the reciprocal of the spacing after it (-2 - 2 a), of an axis of knots (knotsOf(), ArrayView).
  GridParam,
  GridLoad,
  // The percentile `a` (0 to 100) of the values of the span (argBegin, argCount) at the point:
  // their order statistics (a negative zero before a positive one), and between two of them the
  // linear interpolation of numpy.percentile (method "linear") in binary64, rounded to the type
  // of the node (percentilePosition(), interpolatePercentile()). NaN where `a` or a value is NaN,
  // or `a` is outside [0, 100].
  Percentile
};

/// The component of a Kind::GridLoad that reads the knots of axis `axis`, and the one that reads
/// the reciprocals of their spacings.
[[nodiscard]] constexpr std::int32_t knotsOf(std::int32_t axis) { return -1 - 2 * axis; }
[[nodiscard]] constexpr std::int32_t inverseSpacingsOf(std::int32_t axis) { return -2 - 2 * axis; }

/// What a Kind::GridParam reads of the geometry of a grid (reader::datafield::ArrayView): Min and
/// DeltaInv in binary64, the others whole numbers (I64). Before and After are the slices of the
/// file along an axis that are not resident: none but on the time axis of a grid with a window.
enum class GridField : std::uint8_t { Min, DeltaInv, Num, Stride, ComponentStride, Before, After };

const char* name(Kind kind);

// Pointwise ops. Arity is fixed per op; the enum order carries no meaning any
// more (see delta 1) — always go through arity().
enum class Fn : std::uint8_t {
  // unary
  Neg,
  Sqrt,
  Abs,
  Exp,
  Log,
  Log2,
  Log10,
  Sign,
  Floor,
  Ceil,
  Round,
  Rcp,
  Sin,
  Cos,
  Tan,
  Asin,
  Acos,
  Atan,
  Sinh,
  Cosh,
  Tanh,
  Asinh,
  Acosh,
  Atanh,
  Erf,
  // binary
  Add,
  Sub,
  Mul,
  Div,
  Pow,
  Min,
  Max,
  Atan2,
  Mod,
  // binary, boolean-valued (0.0 / 1.0 in the compute type)
  Lt,
  Le,
  Eq,
  And,
  Or,
  // ternary
  Select,
  // the lowering's, never a script's: a * b + c, rounded once (LowerOptions::contract)
  Fma
};

constexpr int arity(Fn f) {
  switch (f) {
  case Fn::Neg:
  case Fn::Sqrt:
  case Fn::Abs:
  case Fn::Exp:
  case Fn::Log:
  case Fn::Log2:
  case Fn::Log10:
  case Fn::Sign:
  case Fn::Floor:
  case Fn::Ceil:
  case Fn::Round:
  case Fn::Rcp:
  case Fn::Sin:
  case Fn::Cos:
  case Fn::Tan:
  case Fn::Asin:
  case Fn::Acos:
  case Fn::Atan:
  case Fn::Sinh:
  case Fn::Cosh:
  case Fn::Tanh:
  case Fn::Asinh:
  case Fn::Acosh:
  case Fn::Atanh:
  case Fn::Erf:
    return 1;
  case Fn::Select:
  case Fn::Fma:
    return 3;
  default:
    return 2;
  }
}

/// Whether `f` is an elementary function, whose last bits depend on the math library that computes
/// it. The others are exact or correctly rounded (IEEE 754): the same bits everywhere, in one type.
constexpr bool isElementary(Fn f) {
  switch (f) {
  case Fn::Exp:
  case Fn::Log:
  case Fn::Log2:
  case Fn::Log10:
  case Fn::Sin:
  case Fn::Cos:
  case Fn::Tan:
  case Fn::Asin:
  case Fn::Acos:
  case Fn::Atan:
  case Fn::Atan2:
  case Fn::Sinh:
  case Fn::Cosh:
  case Fn::Tanh:
  case Fn::Asinh:
  case Fn::Acosh:
  case Fn::Atanh:
  case Fn::Erf:
  case Fn::Pow:
    return true;
  default:
    return false;
  }
}

/// By how many units in the last place OpenCL C lets the elementary function `f` be off in binary32
/// (its specification, "Relative Error as ULPs"), but no less than the 4 that hold for the other
/// maths libraries. On a Data Center GPU Max, pow is off by up to 7.2, tanh by 5.0 and tan by 4.6;
/// in binary64, every function stays within 4 there as well.
constexpr int openClUlps(Fn f) {
  switch (f) {
  case Fn::Erf:
  case Fn::Pow:
    return 16;
  case Fn::Atan2:
    return 6;
  case Fn::Tan:
  case Fn::Atan:
  case Fn::Tanh:
  case Fn::Atanh:
    return 5;
  default:
    return 4;
  }
}

struct Node {
  Kind kind{};
  // The type of the value (see ValueType): the target of a Cast. A frontend leaves it Real
  // elsewhere; typed() gives every node of the program its type.
  ValueType type{ValueType::Real};
  Fn fn{};                   // PW
  std::int32_t axis{};       // GridParam
  std::int32_t ch{};         // Field: interned channel id
  GridId grid{NoGrid};       // Lookup
  std::int32_t comp{};       // Lookup: component within the grid
  MatrixId matrix{NoMatrix}; // Contract
  BlockId block{NoBlock};    // Contract
  double value{};            // Const
  NodeId a{NoNode};          // PW arg0 / Cast.x / GridLoad offset
  NodeId b{NoNode};          // PW arg1
  NodeId c{NoNode};          // PW arg2 (Select, Fma)
  std::int32_t argBegin{0};  // Lookup: coordinate children; Percentile: the values; span into
  std::int32_t argCount{0};  // Arena::args_
  // PW: computed as written, each operation rounded on its own, also by a lowering that contracts
  // products into sums elsewhere (LowerOptions::contract). The arithmetic of a written-out lookup,
  // whose samples are the same bits on every backend (expandLookups()).
  bool strict{false};
};

class Arena;

// Structural equality / hash, keyed per kind. Const compares BIT PATTERNS:
// `x.value == y.value` would make the relation non-reflexive for NaN (a NaN key
// could never be found again in the pool) and leave the 0.0/-0.0
// hash-vs-equal agreement up to the standard library.
struct NodeEq {
  const Arena* arena{nullptr};
  bool operator()(const Node& x, const Node& y) const;
};
struct NodeHash {
  const Arena* arena{nullptr};
  std::size_t operator()(const Node& n) const;
};

// The interning arena. Owns every node and hands out stable NodeIds; equal
// subtrees get equal ids, so CSE falls out of construction and both the plan
// builder and the linearizer keep working on plain id equality.
//
// The copy/move operations are explicit. NodeHash/NodeEq hold a back-pointer to
// the owning Arena — they
// need it to reach args_ for Lookup nodes — and that pointer is not reachable
// after the map has been constructed (unordered_map::hash_function() returns a
// copy). A defaulted move would therefore carry pool_ over with a hasher still
// aimed at the moved-from Arena, whose args_ is empty; the next intern() of a
// Lookup then reads a dangling span. Program holds an Arena by value and
// frontends return Program by value, so this path is taken on every build.
// The fix is to rebuild pool_ from nodes_ after the transfer: O(n), once.
class Arena {
  public:
  Arena();
  ~Arena() = default;
  Arena(const Arena& other);
  Arena& operator=(const Arena& other);
  Arena(Arena&& other) noexcept;
  Arena& operator=(Arena&& other) noexcept;

  [[nodiscard]] const Node& operator[](NodeId id) const { return nodes_[id]; }
  [[nodiscard]] std::size_t size() const { return nodes_.size(); }

  [[nodiscard]] int channel(const std::string& name);
  // -1 if the name was never interned; does not intern.
  [[nodiscard]] int findChannel(const std::string& name) const;
  [[nodiscard]] const std::string& channelName(int id) const { return channelNames_[id]; }
  [[nodiscard]] std::size_t channelCount() const { return channelNames_.size(); }

  // The node constructors. `type` is the type of the value (Node::type), which only typed()
  // gives; a frontend leaves it Real, and converts with cast().
  NodeId konst(double v, ValueType type = ValueType::Real);
  NodeId field(int ch, ValueType type = ValueType::Real);
  NodeId field(const std::string& name) { return field(channel(name)); }
  NodeId pw(Fn f, NodeId x, ValueType type = ValueType::Real);
  NodeId pw(Fn f, NodeId x, NodeId y, ValueType type = ValueType::Real);
  NodeId pw(Fn f, NodeId x, NodeId y, NodeId z, ValueType type = ValueType::Real);
  // A binary operation computed as written, without contraction (Node::strict).
  NodeId strictPw(Fn f, NodeId x, NodeId y, ValueType type);
  // A field of the geometry of a grid, in its type (GridField), and the element of component
  // `component` of its array at the whole number `offset`, in binary64 (Kind::GridParam,
  // Kind::GridLoad).
  NodeId gridParam(GridId grid, GridField field, std::int32_t axis);
  NodeId gridLoad(GridId grid, std::int32_t component, NodeId offset);
  NodeId lookup(GridId grid,
                std::int32_t component,
                const std::vector<NodeId>& coords,
                ValueType type = ValueType::Real);
  NodeId contract(MatrixId matrix, BlockId block, ValueType type = ValueType::Real);
  // The percentile `p` of `values` (Kind::Percentile), in the order given: 1 to
  // MaxPercentileValues of them.
  NodeId percentile(NodeId p, const std::vector<NodeId>& values, ValueType type = ValueType::Real);
  // The value of `x`, converted to `type`.
  NodeId cast(ValueType type, NodeId x);

  // Ordered children, uniform across kinds. Returns {} for leaves.
  [[nodiscard]] std::vector<NodeId> children(NodeId id) const;
  // Allocation-free variant for hot walks; `out` is cleared first.
  void children(NodeId id, std::vector<NodeId>& out) const;

  [[nodiscard]] const NodeId* args(const Node& n) const { return args_.data() + n.argBegin; }

  private:
  NodeId intern(const Node& n);
  void rebuildPool();

  std::vector<Node> nodes_;
  std::vector<NodeId> args_;
  std::unordered_map<Node, NodeId, NodeHash, NodeEq> pool_;
  std::vector<std::string> channelNames_;
  std::unordered_map<std::string, int> channelIds_;
};

const char* name(Fn f);
bool fnFromName(const std::string& s, Fn& out);

/// Where the percentile `p` of `count` values lies among their order statistics (Kind::Percentile),
/// in binary64 with every operation rounded on its own, as every backend computes it: v = (count -
/// 1) * q with q = p / 100, the lower order statistic at floor(v), counted from 0, the upper one
/// after it (or the same at the last), and the fraction t = v - floor(v). Not valid where `p` is
/// NaN or outside [0, 100].
struct PercentilePosition {
  bool valid{false};
  std::size_t lower{0};
  std::size_t upper{0};
  double fraction{0};
};
[[nodiscard]] PercentilePosition percentilePosition(double p, std::size_t count);

/// The value of Kind::Percentile from its order statistics `a` and `b` at the fraction `t`
/// (percentilePosition()), in binary64 with every operation rounded on its own: for finite `a` and
/// `b`, numpy's linear interpolation (a + (b - a) * t below 0.5, b - (b - a) * (1 - t) from 0.5
/// on); else its limit, `a` at t = 0 and where a == b, and a + b elsewhere (NaN between the two
/// infinities).
[[nodiscard]] double interpolatePercentile(double a, double b, double t);

/// Whether `x` comes before `y` in the order of the values of a percentile: by value, a negative
/// zero before a positive one; no NaN.
template <typename T>
[[nodiscard]] bool percentileBefore(T x, T y) {
  return x < y || (x == y && std::signbit(x) && !std::signbit(y));
}

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_IR_H_
