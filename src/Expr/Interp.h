// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_INTERP_H_
#define SEISSOL_SRC_EXPR_INTERP_H_

// Tiled batch/SoA interpreter over a LoweredProgram. Always available, and the
// correctness oracle every other backend is checked against — which is why the
// pointwise semantics live here, once, rather than being restated per backend.
//
// Dispatch is per instruction per tile, not per point: one switch amortised over
// `tileSize` lanes, with the lane loop left in a shape the vectoriser can take.
// The instruction stream arrives already lowered, already slot-allocated, and
// already split into stages.
//
// SEAMS. Two things enter through a narrow interface rather than a #include:
//   * GridArrays gives the arrays of the grids a written-out lookup reads
//     (Opcode::GridParam, Opcode::GridLoad), adapted onto datafield::Grid by the
//     backend.
//   * TileIo is exactly Binding::gather / Binding::scatter, including the
//     dst[channel * count + lane] layout, adapted by a (Binding, DataTable)
//     pair.

#include "Expr/Ir.h"
#include "Expr/Lower.h"
#include "Expr/Maths.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Interpolation.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <string>
#include <vector>

namespace seissol::expr {

// --- pointwise semantics -----------------------------------------------------
//
// Written once, as a list, and expanded twice: into the scalar applyPw() below
// and into the vectorised lane loops in Interp.cpp. Two hand-written copies of
// 40 operator definitions would drift, and the drift would show up as a backend
// that is subtly wrong rather than one that fails to build.
//
// Semantics worth stating rather than inferring:
//   * Select evaluates BOTH branches. It is an operator over already-computed
//     values, not a branch. That is why layered models are handled by
//     partitioning the point set (Binding::groupRanges) instead of by a select
//     chain — the chain would read every grid at every point.
//   * Min/Max are fmin/fmax: a NaN operand loses against a number. Where both are equal they give
//     the first, which matters for zeros of different sign: C leaves open which one fmax(0, -0)
//     is, and the compilers of SeisSol and of the kernels may choose differently. Hence they are
//     written out -- as a loop also many times faster with GCC, which calls the maths library for
//     every value. A device computes its own fmin and fmax (pwText() in Codegen.cpp).
//   * The functions that every maths library rounds in its own way come from `maths` (Maths.h): a
//     kernel compiled for the processor calls them at the same addresses.
//   * Pow with the exponent 2 is the product, as in Lua 5.4: it is rounded right, which pow(x, 2)
//     of the maths library is not at one value in a thousand, and many times faster.
//   * Sign is (x>0)-(x<0): zero for both signed zeros and for NaN.
//   * Rcp is an exact 1/x, not a hardware reciprocal estimate. A backend that
//     substitutes an approximation is no longer bit-comparable against this
//     interpreter and has to say so.
//   * Eq is an exact floating-point comparison, so NaN != NaN. It exists for
//     integer-valued channels (group, fault tag), where it is exact and safe.
//   * Mod is Lua's `%`: the remainder of the floored division, i.e. fmod pulled
//     onto the sign of the divisor where the two differ. fmod alone is C's
//     truncated remainder, which differs from `%` whenever the operands have
//     opposite signs; and x - floor(x/y)*y is not it either, as it rounds.
#define SEISSOL_EXPR_PW_LIST(UNARY, BINARY, TERNARY)                                               \
  UNARY(Neg, (-x))                                                                                 \
  UNARY(Sqrt, (std::sqrt(x)))                                                                      \
  UNARY(Abs, (std::abs(x)))                                                                        \
  UNARY(Exp, (maths::exp(x)))                                                                      \
  UNARY(Log, (maths::log(x)))                                                                      \
  UNARY(Log2, (maths::log2(x)))                                                                    \
  UNARY(Log10, (maths::log10(x)))                                                                  \
  UNARY(Sign, (T((x > T(0)) - (x < T(0)))))                                                        \
  UNARY(Floor, (std::floor(x)))                                                                    \
  UNARY(Ceil, (std::ceil(x)))                                                                      \
  UNARY(Round, (std::round(x)))                                                                    \
  UNARY(Rcp, (T(1) / x))                                                                           \
  UNARY(Sin, (maths::sin(x)))                                                                      \
  UNARY(Cos, (maths::cos(x)))                                                                      \
  UNARY(Tan, (maths::tan(x)))                                                                      \
  UNARY(Asin, (maths::asin(x)))                                                                    \
  UNARY(Acos, (maths::acos(x)))                                                                    \
  UNARY(Atan, (maths::atan(x)))                                                                    \
  UNARY(Sinh, (maths::sinh(x)))                                                                    \
  UNARY(Cosh, (maths::cosh(x)))                                                                    \
  UNARY(Tanh, (maths::tanh(x)))                                                                    \
  UNARY(Asinh, (maths::asinh(x)))                                                                  \
  UNARY(Acosh, (maths::acosh(x)))                                                                  \
  UNARY(Atanh, (maths::atanh(x)))                                                                  \
  UNARY(Erf, (maths::erf(x)))                                                                      \
  BINARY(Add, (x + y))                                                                             \
  BINARY(Sub, (x - y))                                                                             \
  BINARY(Mul, (x * y))                                                                             \
  BINARY(Div, (x / y))                                                                             \
  BINARY(Pow, (y == T(2) ? x * x : maths::pow(x, y)))                                              \
  BINARY(Min, ((y < x || x != x) ? y : x))                                                         \
  BINARY(Max, ((x < y || x != x) ? y : x))                                                         \
  BINARY(Atan2, (maths::atan2(x, y)))                                                              \
  BINARY(Mod,                                                                                      \
         ((std::fmod(x, y) != T(0) && ((std::fmod(x, y) < T(0)) != (y < T(0))))                    \
              ? std::fmod(x, y) + y                                                                \
              : std::fmod(x, y)))                                                                  \
  BINARY(Lt, (x < y ? T(1) : T(0)))                                                                \
  BINARY(Le, (x <= y ? T(1) : T(0)))                                                               \
  BINARY(Eq, (x == y ? T(1) : T(0)))                                                               \
  BINARY(And, ((x != T(0) && y != T(0)) ? T(1) : T(0)))                                            \
  BINARY(Or, ((x != T(0) || y != T(0)) ? T(1) : T(0)))                                             \
  TERNARY(Select, (x != T(0) ? y : z))                                                             \
  TERNARY(Fma, (std::fma(x, y, z)))

// Scalar evaluation of one pointwise op. `args` holds arity(f) values.
template <typename T>
T applyPw(Fn f, const T* args) {
  switch (f) {
#define SEISSOL_EXPR_PW_SCALAR_UNARY(NAME, EXPR)                                                   \
  case Fn::NAME: {                                                                                 \
    const T x = args[0];                                                                           \
    return (EXPR);                                                                                 \
  }
#define SEISSOL_EXPR_PW_SCALAR_BINARY(NAME, EXPR)                                                  \
  case Fn::NAME: {                                                                                 \
    const T x = args[0];                                                                           \
    const T y = args[1];                                                                           \
    return (EXPR);                                                                                 \
  }
#define SEISSOL_EXPR_PW_SCALAR_TERNARY(NAME, EXPR)                                                 \
  case Fn::NAME: {                                                                                 \
    const T x = args[0];                                                                           \
    const T y = args[1];                                                                           \
    const T z = args[2];                                                                           \
    return (EXPR);                                                                                 \
  }
    SEISSOL_EXPR_PW_LIST(
        SEISSOL_EXPR_PW_SCALAR_UNARY, SEISSOL_EXPR_PW_SCALAR_BINARY, SEISSOL_EXPR_PW_SCALAR_TERNARY)
#undef SEISSOL_EXPR_PW_SCALAR_UNARY
#undef SEISSOL_EXPR_PW_SCALAR_BINARY
#undef SEISSOL_EXPR_PW_SCALAR_TERNARY
  }
  return T(0);
}

/// Kind::Percentile of the percentile `p` of the `n` values at `values`, which it reorders: the
/// order statistics are the same bits whatever finds them (percentileBefore() orders all of them
/// but a NaN), the rest is percentilePosition() and interpolatePercentile().
template <typename T>
T percentileOf(T p, T* values, std::size_t n) {
  const auto position = percentilePosition(static_cast<double>(p), n);
  if (!position.valid || std::any_of(values, values + n, [](T x) { return std::isnan(x); })) {
    return std::numeric_limits<T>::quiet_NaN();
  }
  const auto before = [](T x, T y) { return percentileBefore(x, y); };
  std::nth_element(values, values + position.lower, values + n, before);
  const T a = values[position.lower];
  // the next order statistic: the least of those after the lower one
  const T b = position.upper == position.lower
                  ? a
                  : *std::min_element(values + position.lower + 1, values + n, before);
  return static_cast<T>(
      interpolatePercentile(static_cast<double>(a), static_cast<double>(b), position.fraction));
}

// --- seams -------------------------------------------------------------------

// The arrays of the grids a program samples, by GridId: what a written-out lookup reads the
// geometry (Opcode::GridParam) and the elements (Opcode::GridLoad) of, when it runs -- the window
// of a time-dependent grid moves both. And where a sample beyond a grid that fails there is
// reported.
class GridArrays {
  public:
  GridArrays() = default;
  virtual ~GridArrays() = default;
  GridArrays(const GridArrays&) = delete;
  GridArrays& operator=(const GridArrays&) = delete;
  GridArrays(GridArrays&&) = delete;
  GridArrays& operator=(GridArrays&&) = delete;

  [[nodiscard]] virtual const reader::datafield::ArrayView& array(GridId grid) const = 0;
  /// A check of a lookup of `grid` found what `kind` says (CheckKind): a sample beyond the volume
  /// of a grid that fails there, or a time the window of a time-dependent grid did not serve.
  virtual void report(GridId grid, CheckKind kind) const = 0;
  /// The point `point` (of the table, past the permutation of a binding) does not meet the check
  /// `check` of the program; `inputs` are its inputs, in the order of Program::inputs(). Throws
  /// std::runtime_error unless overridden.
  virtual void
      failed(std::int32_t check, std::size_t point, const std::vector<double>& inputs) const;
};

// Everything one contraction reads, resolved for one call: the matrix and the block with their
// layouts (cf. reader::scripting::MatrixInput and BlockInput). Binding produces it.
struct ContractOperands {
  const void* matrix{nullptr};
  reader::scripting::DataType matrixType{reader::scripting::DataType::F64};
  std::size_t rows{0};
  std::size_t cols{0};
  std::size_t leadingDimension{0};
  const void* block{nullptr};
  reader::scripting::DataType blockType{reader::scripting::DataType::F64};
  std::size_t cellStride{0};
  std::size_t modeStride{0};
  const std::uint32_t* cellIndex{nullptr};
};

// The reference contraction, which every backend is checked against bit for bit:
//   dst[lane] = sum_m T(M[row][m]) * T(block[cell][m]),  cell = p / rows, row = p mod rows,
// for the point p = points[lane] (or first + lane when `points` is null), summed one coefficient
// after the other in ascending m, in the compute type, each product and each sum rounded, or with
// `fused` (Instruction::fused) both at once. One point is one dot product; there is nothing to
// reorder.
template <typename T>
void contractLanes(const ContractOperands& operands,
                   const std::size_t* points,
                   std::size_t first,
                   std::size_t count,
                   T* dst,
                   bool fused = false);

extern template void contractLanes<double>(
    const ContractOperands&, const std::size_t*, std::size_t, std::size_t, double*, bool);
extern template void contractLanes<float>(
    const ContractOperands&, const std::size_t*, std::size_t, std::size_t, float*, bool);

// Binding::gather / Binding::scatter, with the table already bound in.
template <typename T>
class TileIo {
  public:
  TileIo() = default;
  virtual ~TileIo() = default;
  TileIo(const TileIo&) = delete;
  TileIo& operator=(const TileIo&) = delete;
  TileIo(TileIo&&) = delete;
  TileIo& operator=(TileIo&&) = delete;

  // dst[inputIndex * count + lane]
  virtual void gather(std::size_t first, std::size_t count, T* dst) const = 0;
  // src[outputIndex * count + lane]
  virtual void scatter(std::size_t first, std::size_t count, const T* src) = 0;

  // The operands of the contraction of `block` against `matrix` for this call. Only programs with
  // contractions ask; the default refuses.
  [[nodiscard]] virtual ContractOperands contraction(MatrixId matrix, BlockId block) const;

  // The declared states of the points of the tile at `first`, dst[state * count + lane], and back
  // after the tile. Only programs with state ask; the default refuses.
  virtual void gatherState(std::size_t first, std::size_t count, T* dst) const;
  virtual void scatterState(std::size_t first, std::size_t count, const T* src);

  // The point of each lane of the tile starting at `first`, for a reordered point set; null when
  // lane l is point first + l.
  [[nodiscard]] virtual const std::size_t* points(std::size_t /*first*/) const { return nullptr; }
};

extern template class TileIo<double>;
extern template class TileIo<float>;

/// What is wrong with the arithmetic of this build of the interpreter, or nothing: whether it is
/// built without value-changing optimizations, some of which a compiler may apply by default (icpx
/// from -O2 on). It evaluates operations whose result such an optimization changes --
/// a NaN compared with itself, the maximum with a NaN and of two zeros, a division against the
/// multiplication by the reciprocal, a product and a sum against their contraction, an infinity
/// minus itself, the sign of zero, a product below the smallest normal number -- and compares the
/// bits.
[[nodiscard]] std::string interpreterFault();

// A contiguous run of points the tiling must not cross, from
// Binding::groupRanges(); a program without a group input gets one range.
struct PointRange {
  std::size_t begin{0};
  std::size_t end{0};
};

// --- tile sizing -------------------------------------------------------------

inline constexpr std::size_t DefaultTileBudgetBytes = 16384; // half a 32 KiB L1D
inline constexpr std::size_t TileLaneGranularity = 8;
inline constexpr std::size_t MinTileSize = 8;
inline constexpr std::size_t MaxTileSize = 2048;

// The tile width follows from the live-value count, not the other way round: the
// value tile is what has to stay in L1, and after slot reuse the live count is a
// property of the program. The budget covers the value tile only — the input and
// output tiles and any grid stencil working set share the same L1, which is why
// the default is half of it rather than all of it.
std::size_t chooseTileSize(std::int32_t peakSlots, ComputeType type, std::size_t budgetBytes);

/// A perturbed evaluation, the reference against which a backend on a GPU is checked (the
/// specification's "Checking a GPU backend"): every operation of the maths library is off by up to
/// `boundedUlps` ulp, the distance of another one, with `openCl` in binary32 by up to what OpenCL C
/// allows (openClUlps()), and every division and square root in binary32 by up to `quotientUlps`,
/// for a backend that does not round them correctly; by how many, SplitMix64 of `seed`, the point
/// and the operation draws. The other operations, which a GPU computes as the interpreter does,
/// stay as they are.
struct Perturbation {
  bool on{false};
  std::uint64_t seed{0};
  int boundedUlps{4};
  bool openCl{false};
  int quotientUlps{0};
};

struct InterpreterOptions {
  std::size_t tileSize{0}; // 0 -> chooseTileSize
  std::size_t budgetBytes{DefaultTileBudgetBytes};
  /// Computes each multiply-add of a lowering that contracts products into sums
  /// (LowerOptions::contract) as the product and the sum it stands for, each rounded: the values of
  /// the program as written, and the decisions of its selects comparable with those of the
  /// contracted one.
  bool asWritten{false};
  Perturbation perturbation;
  /// Where non-null, one signature per point of the decisions of its selects (SplitMix64 over the
  /// selects in order and whether each took its first branch): two evaluations decide every
  /// select of a point alike where its signatures agree. Sized by the caller, to the points.
  std::vector<std::uint64_t>* decisions{nullptr};
  /// Where non-null, per select (by its instruction in the run stage) whether it took its first
  /// branch, per point: what the evaluation record chooses points by, both branches of every
  /// select.
  ///
  /// Where either of the two is given, the interpreter skips no part of the code that no point of
  /// a tile needs (StageCode::branches): every select decides at every point, as the signatures
  /// of two evaluations compare them.
  std::map<std::size_t, std::vector<std::uint8_t>>* branches{nullptr};
};

/// The mix of SplitMix64.
[[nodiscard]] constexpr std::uint64_t splitMix64(std::uint64_t x) {
  x += 0x9e3779b97f4a7c15ULL;
  x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
  x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
  return x ^ (x >> 31U);
}

// --- interpreter -------------------------------------------------------------

template <typename T>
class TileInterpreter {
  public:
  // `program` supplies the input/output counts and the compute type; `lowered`
  // the instruction stream. Both must outlive the interpreter.
  TileInterpreter(const Program& program,
                  const LoweredProgram& lowered,
                  const GridArrays* grids,
                  const InterpreterOptions& options);

  [[nodiscard]] std::size_t tileSize() const { return tileSize_; }

  // Runs the Precompute stage over every point and fills the hoisted persistent
  // slots. Must happen once, before the first run(), and again after anything
  // that invalidates the invariants it was told about. Explicit rather than lazy
  // on purpose: the cost belongs in the profile where it is spent.
  //
  // `persistent` holds the hoisted values, persistent[(slot - stateSlots) * numPoints + point];
  // the states come and go through the TileIo.
  void precompute(const TileIo<T>& io,
                  std::size_t numPoints,
                  T* persistent,
                  const std::vector<PointRange>& partitions = {});

  // Runs the Run stage: gather, evaluate, scatter, and write state back. State
  // updates are parallel assignment — every state root sees the values from
  // before this call, because all stores happen after all instructions.
  void run(TileIo<T>& io,
           std::size_t numPoints,
           T* persistent,
           const std::vector<PointRange>& partitions = {});

  private:
  void runStage(const StageCode& stage,
                const TileIo<T>& io,
                const T* inputTile,
                T* outputTile,
                T* stateTile,
                T* persistent,
                std::size_t numPoints,
                std::size_t first,
                std::size_t count);

  const LoweredProgram* lowered_;
  const GridArrays* grids_;
  std::size_t tileSize_{0};
  bool asWritten_{false};
  Perturbation perturbation_;
  std::vector<std::uint64_t>* decisions_{nullptr};
  std::map<std::size_t, std::vector<std::uint8_t>>* branches_{nullptr};
  // the transients of a tile, each in its type (StageCode::slotTypes), at their offsets in bytes
  std::vector<double> scratch_;
  std::vector<std::size_t> precomputeOffsets_;
  std::vector<std::size_t> runOffsets_;
  // the writes of each stage by their positions (Store::position): the outputs, then the
  // persistent slots, each list in its order
  struct Write {
    std::int32_t position{0};
    const Store* store{nullptr};
    bool persistent{false};
  };
  std::vector<Write> precomputeWrites_;
  std::vector<Write> runWrites_;
  std::vector<T> inputTile_;
  std::vector<T> outputTile_;
  std::vector<T> stateTile_;
  std::int32_t numInputs_{0};
  std::int32_t numOutputs_{0};
  std::int32_t stateSlots_{0};
};

extern template class TileInterpreter<double>;
extern template class TileInterpreter<float>;

// Fills the declared states, slot-major over `numPoints` points, from StateSpec::initial. Binding
// calls this for the states it keeps; exposed here so the layout has exactly one definition.
template <typename T>
void initialiseState(const Program& program, T* persistent, std::size_t numPoints);

extern template void initialiseState<double>(const Program&, double*, std::size_t);
extern template void initialiseState<float>(const Program&, float*, std::size_t);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_INTERP_H_
