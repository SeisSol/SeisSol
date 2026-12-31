// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Expand.h"

#include "Expr/Branches.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Types.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

namespace df = reader::datafield;

constexpr ValueType F64 = ValueType::F64;
constexpr ValueType I64 = ValueType::I64;
constexpr ValueType Bool = ValueType::Bool;

[[noreturn]] void fail(const std::string& what) { throw std::invalid_argument("expr: " + what); }

/// One axis of a lookup, located: the first node of the stencil, the weights of its nodes, the last
/// node of the axis and the elements between two nodes (whole numbers); whether the coordinate lies
/// beyond the volume (Bool); and, on the time axis of a time-dependent grid, whether it lies beyond
/// the resident window where the file goes on (Bool).
struct Axis {
  NodeId start{NoNode};
  std::vector<NodeId> weights;
  NodeId top{NoNode};
  NodeId stride{NoNode};
  NodeId clamped{NoNode};
  NodeId stale{NoNode};
};

class Expander {
  public:
  Expander(const Program& in, bool contract) : in_(in), from_(in.arena()), contract_(contract) {}

  ExpandedProgram expand() {
    Program& out = result_.program;
    out.setComputeType(in_.computeType());
    for (const auto& grid : in_.grids()) {
      static_cast<void>(out.internGrid(grid));
    }
    for (const auto& matrix : in_.matrices()) {
      static_cast<void>(out.internMatrix(matrix.name, matrix.shape));
    }
    for (const auto& block : in_.blocks()) {
      static_cast<void>(out.internBlock(block.name, block.length));
    }
    for (const auto& input : in_.inputs()) {
      out.addInput(input.name, input.type);
    }
    result_.uses.assign(in_.grids().size(), GridUse{});

    // what the outputs and the states need, made in the order of the arena, which is topological
    uses_.assign(from_.size(), 0);
    std::vector<NodeId> stack(in_.roots().begin(), in_.roots().end());
    for (const auto& state : in_.state()) {
      stack.push_back(state.root);
    }
    for (const auto& check : in_.checks()) {
      stack.push_back(check.root);
    }
    std::vector<NodeId> kids;
    while (!stack.empty()) {
      const NodeId id = stack.back();
      stack.pop_back();
      if (id == NoNode || uses_[static_cast<std::size_t>(id)]++ != 0) {
        continue;
      }
      from_.children(id, kids);
      stack.insert(stack.end(), kids.begin(), kids.end());
    }
    mapped_.assign(from_.size(), NoNode);
    for (std::size_t index = 0; index < from_.size(); ++index) {
      if (uses_[index] != 0) {
        mapped_[index] = make(static_cast<NodeId>(index));
      }
    }
    // the checks of the samples the program uses at some points only, now that the conditions of
    // the selects after them are made
    for (const Pending& check : pending_) {
      addCheck(
          check.grid, check.kind, reach_.value().masked(check.lookup, check.root, truth(false)));
    }

    for (std::size_t i = 0; i < in_.outputs().size(); ++i) {
      out.addOutput(in_.outputs()[i].name, in_.outputs()[i].type, mapped(in_.roots()[i]));
    }
    for (const auto& state : in_.state()) {
      out.addState(state.name, state.initial, mapped(state.root), state.type);
    }
    // a point fails a check where its condition is zero; a NaN is true, as every value but zero
    for (std::size_t i = 0; i < in_.checks().size(); ++i) {
      const NodeId condition = mapped(in_.checks()[i].root);
      const ValueType type = arena()[condition].type;
      out.addCheck(condition, in_.checks()[i].message, in_.checks()[i].names);
      result_.checks.push_back(GridCheck{.grid = NoGrid,
                                         .kind = CheckKind::User,
                                         .root = eq(condition, arena().konst(0.0, type)),
                                         .index = static_cast<std::int32_t>(i)});
    }
    return std::move(result_);
  }

  private:
  [[nodiscard]] Arena& arena() { return result_.program.arena(); }
  [[nodiscard]] NodeId mapped(NodeId id) const { return mapped_[static_cast<std::size_t>(id)]; }

  // the numbers of the samples, and their arithmetic, each operation rounded on its own
  NodeId k(double value) { return arena().konst(value, F64); }
  NodeId sadd(NodeId x, NodeId y) { return arena().strictPw(Fn::Add, x, y, F64); }
  NodeId ssub(NodeId x, NodeId y) { return arena().strictPw(Fn::Sub, x, y, F64); }
  NodeId smul(NodeId x, NodeId y) { return arena().strictPw(Fn::Mul, x, y, F64); }
  NodeId sdiv(NodeId x, NodeId y) { return arena().pw(Fn::Div, x, y, F64); }
  // the whole numbers: indices, node counts, offsets
  NodeId n(std::int64_t value) { return arena().konst(static_cast<double>(value), I64); }
  NodeId iadd(NodeId x, NodeId y) { return arena().pw(Fn::Add, x, y, I64); }
  NodeId isub(NodeId x, NodeId y) { return arena().pw(Fn::Sub, x, y, I64); }
  NodeId imul(NodeId x, NodeId y) { return arena().pw(Fn::Mul, x, y, I64); }
  NodeId imin(NodeId x, NodeId y) { return arena().pw(Fn::Min, x, y, I64); }
  NodeId imax(NodeId x, NodeId y) { return arena().pw(Fn::Max, x, y, I64); }
  NodeId whole(NodeId x) { return arena().cast(I64, x); }
  NodeId real(NodeId x) { return arena().cast(F64, x); }
  // truth values: comparisons of numbers of either kind, and what combines them
  NodeId truth(bool value) { return arena().konst(value ? 1.0 : 0.0, Bool); }
  NodeId lt(NodeId x, NodeId y) { return arena().pw(Fn::Lt, x, y, Bool); }
  NodeId le(NodeId x, NodeId y) { return arena().pw(Fn::Le, x, y, Bool); }
  NodeId eq(NodeId x, NodeId y) { return arena().pw(Fn::Eq, x, y, Bool); }
  NodeId both(NodeId x, NodeId y) { return arena().pw(Fn::And, x, y, Bool); }
  NodeId either(NodeId x, NodeId y) { return arena().pw(Fn::Or, x, y, Bool); }
  /// `x` where `condition` (Bool), else `y`, in the type `type` of both
  NodeId choose(NodeId condition, NodeId x, NodeId y, ValueType type) {
    return arena().pw(Fn::Select, condition, x, y, type);
  }

  NodeId make(NodeId id) {
    const Node& node = from_[id];
    Arena& a = arena();
    switch (node.kind) {
    case Kind::Const:
      return a.konst(node.value, node.type);
    case Kind::Field:
      return a.field(a.channel(from_.channelName(node.ch)), node.type);
    case Kind::PW:
      if (node.strict) {
        return a.strictPw(node.fn, mapped(node.a), mapped(node.b), node.type);
      }
      if (contract_ && (node.fn == Fn::Add || node.fn == Fn::Sub)) {
        if (const NodeId fused = contracted(node); fused != NoNode) {
          return fused;
        }
      }
      switch (arity(node.fn)) {
      case 1:
        return a.pw(node.fn, mapped(node.a), node.type);
      case 2:
        return a.pw(node.fn, mapped(node.a), mapped(node.b), node.type);
      default:
        return a.pw(node.fn, mapped(node.a), mapped(node.b), mapped(node.c), node.type);
      }
    case Kind::Cast:
      return a.cast(node.type, mapped(node.a));
    case Kind::Contract:
      return a.contract(node.matrix, node.block, node.type);
    case Kind::Lookup:
      return lookup(id, node);
    case Kind::GridParam:
      return a.gridParam(node.grid, static_cast<GridField>(node.comp), node.axis);
    case Kind::GridLoad:
      return a.gridLoad(node.grid, node.comp, mapped(node.a));
    case Kind::Percentile: {
      std::vector<NodeId> values;
      const NodeId* args = from_.args(node);
      values.reserve(node.argCount);
      for (std::int32_t i = 0; i < node.argCount; ++i) {
        values.push_back(mapped(args[i]));
      }
      return a.percentile(mapped(node.a), values, node.type);
    }
    }
    fail(std::string("a node of the kind ") + name(node.kind) + " cannot be written out");
  }

  /// The sum or the difference `node` as a fused multiply-add, where an operand is a product, or a
  /// negated one, that nothing else reads (LowerOptions::contract); NoNode otherwise. A product
  /// that is needed anyway would save nothing.
  NodeId contracted(const Node& node) {
    const auto readOnce = [&](NodeId id, Fn fn) {
      const Node& operand = from_[id];
      return operand.kind == Kind::PW && operand.fn == fn && !operand.strict &&
             uses_[static_cast<std::size_t>(id)] == 1;
    };
    const auto signedBy = [&](bool negative, NodeId x) {
      return negative ? arena().pw(Fn::Neg, x, node.type) : x;
    };
    for (const bool left : {true, false}) {
      NodeId product = left ? node.a : node.b;
      bool negative = !left && node.fn == Fn::Sub;
      while (readOnce(product, Fn::Neg)) {
        product = from_[product].a;
        negative = !negative;
      }
      if (readOnce(product, Fn::Mul)) {
        return arena().pw(Fn::Fma,
                          signedBy(negative, mapped(from_[product].a)),
                          mapped(from_[product].b),
                          signedBy(left && node.fn == Fn::Sub, mapped(left ? node.b : node.a)),
                          node.type);
      }
    }
    return NoNode;
  }

  NodeId lookup(NodeId id, const Node& node) {
    Arena& a = arena();
    const GridId grid = node.grid;
    if (grid < 0 || static_cast<std::size_t>(grid) >= in_.grids().size()) {
      fail("a lookup of grid " + std::to_string(grid) + ", which the program does not declare");
    }
    const df::GridDesc& desc = in_.grids()[static_cast<std::size_t>(grid)];
    const std::int32_t dimensions = node.argCount;
    GridUse& use = result_.uses[static_cast<std::size_t>(grid)];
    if (use.dimensions != 0 && use.dimensions != dimensions) {
      fail("the grid " + desc.label() + " is sampled with " + std::to_string(use.dimensions) +
           " and with " + std::to_string(dimensions) + " coordinates");
    }
    use.dimensions = dimensions;
    use.components = std::max(use.components, node.comp + 1);

    // the coordinates in binary64, which typed() gave the type of the lookup
    const bool wide = resolve(node.type, in_.computeType()) == ComputeType::F64;
    const NodeId* args = from_.args(node);
    std::vector<Axis> axes;
    for (std::int32_t d = 0; d < dimensions; ++d) {
      const NodeId coordinate = mapped(args[d]);
      axes.push_back(locate(grid, d, wide ? coordinate : real(coordinate), desc));
    }

    // the checks before the sample, so that their parts end before it: beyond the axes that fail
    NodeId outside = NoNode;
    for (const Axis& axis : axes) {
      if (axis.clamped != NoNode) {
        outside = outside == NoNode ? axis.clamped : either(outside, axis.clamped);
      }
    }
    if (outside != NoNode) {
      check(id, grid, CheckKind::Outside, outside);
    }
    for (const Axis& axis : axes) {
      if (axis.stale != NoNode) {
        check(id, grid, CheckKind::Window, axis.stale);
      }
    }

    // the offsets of the elements without the component, so that the lookups of several
    // components at one point share them
    const NodeId sample = reduce(grid, node.comp, axes, 0, n(0));
    return wide ? sample : a.cast(node.type, sample);
  }

  /// The check `root` of the lookup `lookup` of `in_`, of `grid` and `kind`, where the program uses
  /// the sample: now where it uses it everywhere, else once the conditions of the selects around it
  /// are made.
  void check(NodeId lookup, GridId grid, CheckKind kind, NodeId root) {
    if (!reach_.has_value()) {
      reach_.emplace(in_, arena(), [this](NodeId condition) { return mapped(condition); }, Bool);
    }
    if (reach_->everywhere(lookup)) {
      addCheck(grid, kind, root);
    } else {
      pending_.push_back(Pending{.lookup = lookup, .grid = grid, .kind = kind, .root = root});
    }
  }

  /// Adds `root` to the check of `grid` and `kind`: one truth value per grid and kind for the whole
  /// program, the `or` of those of its lookups, made as each lookup is made where the program uses
  /// it everywhere -- so that a kernel keeps one value per check alive to its end, not one per
  /// lookup.
  void addCheck(GridId grid, CheckKind kind, NodeId root) {
    for (GridCheck& check : result_.checks) {
      if (check.grid == grid && check.kind == kind) {
        check.root = either(check.root, root);
        return;
      }
    }
    result_.checks.push_back(GridCheck{.grid = grid, .kind = kind, .root = root});
  }

  /// The stencil of the scheme of axis `d` at the coordinate `x`: locateAxis in Interpolation.cpp
  /// for a uniform axis, locateKnots() for one of knots.
  Axis locate(GridId grid, std::int32_t d, NodeId x, const df::GridDesc& desc) {
    const auto axisIndex = static_cast<std::size_t>(d);
    const df::Interpolation interpolation = desc.interpolationOf(axisIndex);
    const bool fails = desc.boundaryOf(axisIndex) == df::BoundaryMode::Fail;
    if (desc.axisOf(axisIndex) == df::AxisKind::Knots) {
      return locateKnots(grid, d, x, desc, interpolation, fails);
    }
    Arena& a = arena();
    Axis axis;
    const NodeId num = a.gridParam(grid, GridField::Num, d);
    axis.top = isub(num, n(1));
    axis.stride = a.gridParam(grid, GridField::Stride, d);
    const NodeId top = real(axis.top);
    const NodeId raw = smul(ssub(x, a.gridParam(grid, GridField::Min, d)),
                            a.gridParam(grid, GridField::DeltaInv, d));
    // `raw > 0`, not `raw >= 0`: NaN clamps onto the lower end
    const NodeId positive = lt(k(0), raw);
    const NodeId above = lt(top, raw);
    const NodeId clampedRaw = choose(positive, choose(above, top, raw, F64), k(0), F64);

    // beyond the volume: below or above it, or NaN. On the time axis of a grid with a window, the
    // volume is that of the file, whose slices beyond the window it knows; a time beyond the window
    // where the file goes on is no sample beyond the volume, but one the window should have served.
    const NodeId below = lt(raw, k(0));
    const NodeId undefined = eq(eq(raw, raw), truth(false));
    const bool windowed = desc.timeAxis.has_value() && *desc.timeAxis == d;
    NodeId someBefore = NoNode;
    NodeId someAfter = NoNode;
    if (windowed) {
      someBefore = lt(n(0), a.gridParam(grid, GridField::Before, d));
      someAfter = lt(n(0), a.gridParam(grid, GridField::After, d));
      if (fails) {
        axis.clamped = either(undefined,
                              either(both(below, eq(someBefore, truth(false))),
                                     both(above, eq(someAfter, truth(false)))));
      }
    } else if (fails) {
      axis.clamped = either(either(below, undefined), above);
    }
    // Whether the window does not hold the stencil the file gives the time, where the file goes on:
    // `early` where the stencil reaches before the window, `late` where it reaches beyond it. The
    // window keeps a slice to spare on either side of the times it is placed for (TimeWindowSlack),
    // so the predicates need not be exact at its ends -- they also hold in its first cell, or on
    // the last node but one for the cubic stencil, which those times never reach -- and are those
    // the stencil computes anyway, in whole numbers where they are new: no binary64 operation (a
    // negated comparison would be one again on a device), and no tolerance.
    const auto stale = [&](NodeId early, NodeId late) {
      if (windowed) {
        axis.stale = either(both(early, someBefore), both(late, someAfter));
      }
    };

    if (interpolation == df::Interpolation::Nearest) {
      // half away from zero, as std::lround
      axis.start = whole(a.pw(Fn::Round, clampedRaw, F64));
      axis.weights = {k(1)};
      stale(eq(axis.start, n(0)), above);
      return axis;
    }
    if (interpolation == df::Interpolation::Previous || interpolation == df::Interpolation::Next) {
      // the nodes below the coordinate: those of an index below raw, all beyond the axis
      const NodeId below = choose(above, num, whole(a.pw(Fn::Ceil, clampedRaw, F64)), I64);
      axis.start = interpolation == df::Interpolation::Previous ? imax(isub(below, n(1)), n(0))
                                                                : imin(below, axis.top);
      axis.weights = {k(1)};
      stale(eq(axis.start, n(0)), above);
      return axis;
    }

    // the base cell is the last one with a right neighbour: a coordinate on the last node is s = 1
    // in the cell before
    const NodeId twoNodes = le(n(2), num);
    const NodeId maxBase = choose(twoNodes, isub(num, n(2)), n(0), I64);
    const NodeId lowerReal = a.pw(Fn::Floor, clampedRaw, F64);
    const NodeId lower = whole(lowerReal);
    const NodeId past = lt(maxBase, lower);
    const NodeId index = choose(past, maxBase, lower, I64);
    const NodeId s =
        choose(past, choose(twoNodes, k(1), k(0), F64), ssub(clampedRaw, lowerReal), F64);
    const NodeId oneMinusS = ssub(k(1), s);

    if (interpolation == df::Interpolation::Linear) {
      axis.start = index;
      axis.weights = {oneMinusS, s};
      stale(eq(lower, n(0)), above);
      return axis;
    }

    const Window window = cubicWindow(num, index);
    // the stencil moved inside the window, at its start or at its end, or a window too short for it
    const NodeId cramped = eq(window.fits, truth(false));
    const NodeId before = n(-df::kernelOf(interpolation).offset);
    stale(either(cramped, lt(window.slot, before)), either(cramped, lt(before, window.slot)));

    // Keys' cubic convolution in the factored form of interpolationWeights()
    const NodeId s2 = smul(s, s);
    const NodeId s3 = smul(s2, s);
    const std::vector<NodeId> cubic = {
        smul(k(0.5), ssub(sadd(a.pw(Fn::Neg, s3, F64), smul(k(2), s2)), s)),
        smul(k(0.5), sadd(ssub(smul(k(3), s3), smul(k(5), s2)), k(2))),
        smul(k(0.5), sadd(sadd(smul(k(-3), s3), smul(k(4), s2)), s)),
        smul(k(0.5), ssub(s3, s2))};
    axis.start = window.start;
    axis.weights = cubicWeights(window, cubic, s);
    return axis;
  }

  /// The four nodes of a cubic stencil: from the one before the base cell, moved inside the axis at
  /// its ends.
  struct Window {
    NodeId start{NoNode};
    /// the place of the base among them (I64)
    NodeId slot{NoNode};
    /// whether the axis has four nodes, and whether the base is where the scheme has it as well
    NodeId fits{NoNode};
    NodeId full{NoNode};
  };

  /// The window around the base cell `index` of an axis of `num` nodes.
  Window cubicWindow(NodeId num, NodeId index) {
    const df::StencilKernel kernel = df::kernelOf(df::Interpolation::Cubic);
    const auto width = static_cast<std::int64_t>(kernel.width);
    Window window;
    window.fits = le(n(width), num);
    const NodeId maxStart = isub(num, n(width));
    const NodeId first = choose(window.fits, iadd(index, n(kernel.offset)), n(0), I64);
    window.start = choose(
        lt(first, n(0)),
        n(0),
        choose(lt(maxStart, first), choose(lt(n(0), maxStart), maxStart, n(0), I64), first, I64),
        I64);
    window.slot = isub(index, window.start);
    window.full = both(window.fits, eq(window.slot, n(-kernel.offset)));
    return window;
  }

  /// The weights `cubic` of the four nodes of `window` where they lie around the base cell;
  /// elsewhere linear ones between the base and its neighbour, linearFallbackWeights(): 1 - `s` at
  /// the base, `s` at its neighbour.
  std::vector<NodeId>
      cubicWeights(const Window& window, const std::vector<NodeId>& cubic, NodeId s) {
    std::vector<NodeId> weights;
    for (std::size_t j = 0; j < cubic.size(); ++j) {
      const auto node = static_cast<std::int64_t>(j);
      const NodeId fallback = choose(eq(window.slot, n(node)),
                                     ssub(k(1), s),
                                     choose(eq(window.slot, n(node - 1)), s, k(0), F64),
                                     F64);
      weights.push_back(choose(window.full, cubic[j], fallback, F64));
    }
    return weights;
  }

  /// The stencil of the scheme of axis `d`, an axis of knots, at the coordinate `x`. The knots
  /// below the coordinate (or at it) are counted by a binary search of a fixed number of steps, as
  /// many as a grid of the most knots the axis can have needs, which a NaN leaves at none. Linear
  /// and cubic interpolate in the cell from the last knot at or below the coordinate (a
  /// coordinate on a knot has s = 0 there, and the value of the knot), nearest takes the knot on
  /// the side of the middle of that cell the coordinate is on, previous and next the value of the
  /// last knot below it, or of the first at or above it (a coordinate on a knot belongs to the cell
  /// below it, as in easi's layered model). Beyond the knots the value at the nearest end.
  Axis locateKnots(GridId grid,
                   std::int32_t d,
                   NodeId x,
                   const df::GridDesc& desc,
                   df::Interpolation interpolation,
                   bool fails) {
    Arena& a = arena();
    if (desc.timeAxis.has_value() && *desc.timeAxis == d) {
      fail("the time axis of the grid " + desc.label() + " has knots; a time axis is uniform");
    }
    Axis axis;
    const NodeId num = a.gridParam(grid, GridField::Num, d);
    axis.top = isub(num, n(1));
    axis.stride = a.gridParam(grid, GridField::Stride, d);
    const auto knot = [&](NodeId at) { return a.gridLoad(grid, knotsOf(d), at); };
    // the steps of the search: down from the largest power of two not above the most knots
    const auto axisIndex = static_cast<std::size_t>(d);
    const std::size_t most = desc.data != nullptr && axisIndex < desc.data->knots.size()
                                 ? std::max<std::size_t>(1, desc.data->knots[axisIndex].size())
                                 : df::MaxKnotsOfFile;
    std::int64_t highest = 1;
    while (static_cast<std::size_t>(highest) * 2 <= most) {
      highest *= 2;
    }
    const auto counted = [&](bool orAt) {
      NodeId found = n(0);
      for (std::int64_t step = highest; step >= 1; step /= 2) {
        const NodeId candidate = iadd(found, n(step));
        const NodeId probe = knot(isub(imin(candidate, num), n(1)));
        const NodeId taken = orAt ? le(probe, x) : lt(probe, x);
        found = choose(both(le(candidate, num), taken), candidate, found, I64);
      }
      return found;
    };
    if (fails) {
      const NodeId undefined = eq(eq(x, x), truth(false));
      axis.clamped = either(either(lt(x, knot(n(0))), undefined), lt(knot(axis.top), x));
    }

    if (interpolation == df::Interpolation::Previous || interpolation == df::Interpolation::Next) {
      const NodeId below = counted(false);
      axis.start = interpolation == df::Interpolation::Previous ? imax(isub(below, n(1)), n(0))
                                                                : imin(below, axis.top);
      axis.weights = {k(1)};
      return axis;
    }

    // the cell from the last knot at or below the coordinate, the first cell below the first knot
    // and the last one beyond the last knot; one knot is a cell of its own
    const NodeId atOrBelow = counted(true);
    const NodeId index = imax(imin(isub(atOrBelow, n(1)), isub(num, n(2))), n(0));
    if (interpolation == df::Interpolation::Nearest) {
      // two knots meet halfway between them, where the upper one begins, as in easi and ASAGI
      const NodeId next = imin(iadd(index, n(1)), axis.top);
      const NodeId middle = smul(k(0.5), sadd(knot(index), knot(next)));
      axis.start = choose(le(middle, x), next, index, I64);
      axis.weights = {k(1)};
      return axis;
    }
    const NodeId raw = smul(ssub(x, knot(index)), a.gridLoad(grid, inverseSpacingsOf(d), index));
    // in [0, 1], a NaN at 0, and 1 from the last knot on, where the product need not be one
    const NodeId within = choose(le(k(0), raw), choose(lt(k(1), raw), k(1), raw, F64), k(0), F64);
    const NodeId s = choose(eq(atOrBelow, num), k(1), within, F64);
    if (interpolation == df::Interpolation::Linear) {
      axis.start = index;
      axis.weights = {ssub(k(1), s), s};
      return axis;
    }

    // cubic: the polynomial that has the values of the two knots of the cell, and there the slopes
    // of the parabolas through three knots each, in the form of easi's cubicWeights(). Between
    // knots at equal distances, it is Keys' cubic convolution. The slopes, times the length of the
    // cell, are lower0 (f1 - f0) + lower1 (f2 - f1) and upper0 (f2 - f1) + upper1 (f3 - f2).
    const Window window = cubicWindow(num, index);
    const NodeId x0 = knot(imax(isub(index, n(1)), n(0)));
    const NodeId x1 = knot(index);
    const NodeId x2 = knot(imin(iadd(index, n(1)), axis.top));
    const NodeId x3 = knot(imin(iadd(index, n(2)), axis.top));
    const NodeId below = ssub(x1, x0);
    const NodeId cell = ssub(x2, x1);
    const NodeId above = ssub(x3, x2);
    const NodeId square = smul(cell, cell);
    const NodeId lower0 = sdiv(square, smul(below, sadd(below, cell)));
    const NodeId lower1 = sdiv(below, sadd(below, cell));
    const NodeId upper0 = sdiv(above, sadd(cell, above));
    const NodeId upper1 = sdiv(square, smul(above, sadd(cell, above)));
    // Hermite's polynomials: the value of the upper knot, and the two slopes
    const NodeId oneMinusS = ssub(k(1), s);
    const NodeId s2 = smul(s, s);
    const NodeId value = smul(s2, ssub(k(3), smul(k(2), s)));
    const NodeId lower = smul(smul(s, oneMinusS), oneMinusS);
    const NodeId upper = smul(s2, ssub(s, k(1)));
    const std::vector<NodeId> cubic = {
        smul(a.pw(Fn::Neg, lower0, F64), lower),
        ssub(sadd(ssub(k(1), value), smul(ssub(lower0, lower1), lower)), smul(upper0, upper)),
        sadd(sadd(value, smul(lower1, lower)), smul(ssub(upper0, upper1), upper)),
        smul(upper1, upper)};
    axis.start = window.start;
    axis.weights = cubicWeights(window, cubic, s);
    return axis;
  }

  /// The tensor product over the axes from `d` on, of the elements of component `component` from
  /// `offset` on: the sum over the last axis innermost, each sum from zero in the order of its
  /// nodes, as the reduction of sampleBatch() forms them.
  NodeId reduce(GridId grid,
                std::int32_t component,
                const std::vector<Axis>& axes,
                std::size_t d,
                NodeId offset) {
    Arena& a = arena();
    const Axis& axis = axes[d];
    NodeId sum = k(0);
    for (std::size_t i = 0; i < axis.weights.size(); ++i) {
      // only the upper end needs a clamp: the start is not negative
      const NodeId shifted =
          i == 0 ? axis.start : iadd(axis.start, n(static_cast<std::int64_t>(i)));
      const NodeId along = imul(imin(shifted, axis.top), axis.stride);
      const NodeId at = d == 0 ? along : iadd(offset, along);
      const NodeId value = d + 1 == axes.size() ? a.gridLoad(grid, component, at)
                                                : reduce(grid, component, axes, d + 1, at);
      sum = sadd(sum, smul(axis.weights[i], value));
    }
    return sum;
  }

  /// The check of a lookup of `in_` (its NodeId) that the program uses at some points only.
  struct Pending {
    NodeId lookup{NoNode};
    GridId grid{NoGrid};
    CheckKind kind{CheckKind::Outside};
    NodeId root{NoNode};
  };

  const Program& in_;
  const Arena& from_;
  bool contract_;
  /// by NodeId of `in_`: how many values, outputs, next states and checks read it
  std::vector<std::int32_t> uses_;
  ExpandedProgram result_;
  std::vector<NodeId> mapped_;
  std::optional<Reach> reach_;
  std::vector<Pending> pending_;
};

} // namespace

ExpandedProgram expandLookups(const Program& program, bool contract) {
  return Expander(program, contract).expand();
}

std::vector<GridUse> gridUses(const Program& program) {
  const Arena& arena = program.arena();
  std::vector<GridUse> uses(program.grids().size());
  std::vector<char> seen(arena.size(), 0);
  std::vector<NodeId> stack(program.roots().begin(), program.roots().end());
  for (const auto& state : program.state()) {
    stack.push_back(state.root);
  }
  for (const auto& check : program.checks()) {
    stack.push_back(check.root);
  }
  std::vector<NodeId> kids;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (id == NoNode || seen[static_cast<std::size_t>(id)] != 0) {
      continue;
    }
    seen[static_cast<std::size_t>(id)] = 1;
    const Node& node = arena[id];
    if (node.kind == Kind::Lookup && node.grid >= 0 &&
        static_cast<std::size_t>(node.grid) < uses.size()) {
      GridUse& use = uses[static_cast<std::size_t>(node.grid)];
      if (use.dimensions != 0 && use.dimensions != node.argCount) {
        fail("the grid " + program.grids()[static_cast<std::size_t>(node.grid)].label() +
             " is sampled with " + std::to_string(use.dimensions) + " and with " +
             std::to_string(node.argCount) + " coordinates");
      }
      use.dimensions = node.argCount;
      use.components = std::max(use.components, node.comp + 1);
    }
    arena.children(id, kids);
    stack.insert(stack.end(), kids.begin(), kids.end());
  }
  return uses;
}

double gridField(const df::ArrayView& view, GridField field, std::int32_t axis) {
  const auto d = static_cast<std::size_t>(axis);
  switch (field) {
  case GridField::Min:
    return view.min[d];
  case GridField::DeltaInv:
    return view.deltaInv[d];
  case GridField::Num:
    return static_cast<double>(view.num[d]);
  case GridField::Stride:
    return static_cast<double>(view.stride[d]);
  case GridField::ComponentStride:
    return static_cast<double>(view.componentStride);
  case GridField::Before:
    return static_cast<double>(view.before[d]);
  case GridField::After:
    return static_cast<double>(view.after[d]);
  }
  return 0.0;
}

std::string checkMessage(CheckKind kind, const std::string& path) {
  switch (kind) {
  case CheckKind::Outside:
    return "expr: a point sampled the grid " + path +
           " beyond its volume, where its boundary mode is to fail.";
  case CheckKind::User:
    return "expr: a point does not meet a check of the program on the grid " + path;
  case CheckKind::Window:
    return "expr: a point sampled the time-dependent grid " + path +
           " at a time its window does not hold, where the file goes on. The window holds the "
           "slices of the times from one synchronization point to the next: a script that samples "
           "the grid at other times (t + 1, say) needs all slices of the file resident "
           "(residentslices in &datafield); otherwise, SeisSol did not move the window in time.";
  }
  return "expr: a check of the grid " + path + " failed";
}

} // namespace seissol::expr
