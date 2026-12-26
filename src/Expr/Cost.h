// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_COST_H_
#define SEISSOL_SRC_EXPR_COST_H_

// What a program costs per point, counted rather than measured.
//
// This is exact, not an estimate, and that is the point: after lowering there is
// no branching left and no data-dependent control flow, so the instruction list
// IS the execution. Every point runs the same sequence. A Select evaluates both
// arms because Interp.h says it does, so even that costs a fixed amount.
//
// WHAT IT IS FOR. Three things that were all guesswork before:
//   * deciding whether compiling is worth its 40 ms -- a program of twelve adds
//     will not repay it, one with four transcendentals per point will;
//   * putting a number next to a backend choice in the log, so "the interpreter
//     was slow" becomes a statement someone can check;
//   * sizing a batch, on the GPU in particular, where the useful question is
//     arithmetic intensity rather than raw flops -- which needs the byte counts
//     next to the operation counts, so they are here too.
//
// WHAT IT IS NOT. Not a timing model. A transcendental is one operation here and
// twenty to fifty cycles in reality, and the ratio moves between libm versions,
// between f32 and f64, and between host and device. The weighted figure carries
// a stated multiplier so the assumption is visible; the raw counts are what to
// compare across programs.

#include "Expr/Lower.h"
#include "Expr/Program.h"

#include <cstdint>
#include <string>

namespace seissol::expr {

/// Operation counts for ONE point, split by what actually differs in cost.
struct StageCost {
  /// Add, subtract, negate, and the comparison ops -- everything that is a
  /// single cheap instruction.
  std::uint64_t additive{0};
  /// Multiply. Separate from additive because a fused multiply-add is one
  /// instruction and the split is what tells you whether that applies.
  std::uint64_t multiplicative{0};
  /// Divide and reciprocal. An order of magnitude above a multiply and not
  /// pipelined the same way.
  std::uint64_t divisions{0};
  /// sqrt, exp, log, the trigonometric and hyperbolic family, erf, pow.
  std::uint64_t transcendentals{0};
  /// The elements of grids read, width^d per sample: a random access each, counted apart from the
  /// loads of the tile. The arithmetic of a sample is written out (expandLookups()) and counted
  /// with the operations above.
  std::uint64_t gridLoads{0};
  /// The operations on whole numbers and truth values (ComputeType::I64 and Bool): the indices,
  /// offsets and conditions of the written-out lookups, and their conversions. Integer
  /// instructions, counted with the operations, but not as floating-point operations.
  std::uint64_t integer{0};
  /// The multiply-adds: of the contractions of a block, one per coefficient, and
  /// of the products contracted into sums (Fn::Fma). A contraction of a block
  /// also loads one matrix entry and one block coefficient per multiply-add,
  /// which are counted under `loads`.
  std::uint64_t fma{0};
  /// Loads from the gathered tile or the persistent buffer, and stores back.
  std::uint64_t loads{0};
  std::uint64_t stores{0};

  [[nodiscard]] std::uint64_t operations() const {
    return additive + multiplicative + divisions + transcendentals + fma + integer;
  }

  /// The floating-point operations, as SeisSol counts them (monitoring::FlopCounter): an operation
  /// one, also one of the maths library, and a multiply-add two, as the generated kernels count
  /// theirs. Not a measure of time (see weighted()).
  [[nodiscard]] std::uint64_t flops() const {
    return additive + multiplicative + divisions + transcendentals + 2 * fma;
  }

  /// Operations with the expensive ones weighted, for a single comparable
  /// number. The multipliers are stated rather than tuned: a divide counts as
  /// `DivisionWeight` and a transcendental as `TranscendentalWeight`, both
  /// order-of-magnitude figures for a modern core in f64.
  static constexpr std::uint64_t DivisionWeight = 8;
  static constexpr std::uint64_t TranscendentalWeight = 20;

  [[nodiscard]] std::uint64_t weighted() const {
    return additive + multiplicative + fma + integer + DivisionWeight * divisions +
           TranscendentalWeight * transcendentals;
  }

  /// Bytes moved per point through the tile and the persistent buffer, at the
  /// program's compute type. Grid samples are excluded: what a lookup touches
  /// depends on the stencil and on cache residency, and a number that pretends
  /// otherwise is worse than none.
  [[nodiscard]] std::uint64_t bytes(ComputeType type) const;

  /// Weighted operations per byte. The figure that decides whether a device
  /// kernel will be bound by arithmetic or by memory.
  [[nodiscard]] double intensity(ComputeType type) const;
};

struct ProgramCost {
  StageCost precompute;
  StageCost run;

  /// One line for a log: counts, the weighted figure and the intensity.
  [[nodiscard]] std::string summary(ComputeType type) const;
};

/// Count what one point costs. Exact for everything except a lookup, whose cost
/// is reported as a count rather than folded in. `program` supplies the forms of
/// the matrices a contraction runs over.
[[nodiscard]] ProgramCost
    cost(const Program& program, const LoweredProgram& lowered, ComputeType type);

/// The floating-point operations of `program` per point and call (StageCost::flops()), as the
/// backends lower it: those of the run stage; the precompute stage runs once.
[[nodiscard]] std::uint64_t flopsPerPoint(const Program& program);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_COST_H_
