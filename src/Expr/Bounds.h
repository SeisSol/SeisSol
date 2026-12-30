// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_BOUNDS_H_
#define SEISSOL_SRC_EXPR_BOUNDS_H_

// The values a program takes on a domain, as intervals (Interval.h): what the proofs of its checks
// stand on (Proofs.h). Whatever a backend computes for inputs of the domain lies in the interval
// of its node.
//
// PARTS. An operand of a select is taken only where its condition says so, and a condition says
// something of the values it compares: in `if x > 0 then log(x) else 0`, the logarithm is one of
// positive numbers. So a value has an interval per part of the domain (Bounds::Part): the points
// where some conditions hold or fail, or some values lie in given intervals. What a condition says
// goes from its comparisons back through the operations they are computed with (`3 * x - 1 < 5`
// bounds x), and forward again as the values are computed in the part.
//
// THE COST. A value is computed once per part that says something of an operand of it, with a
// budget of operations over all parts (allow()); beyond it, and beyond a depth of nested selects,
// it is the interval of one pass over the program, in which every select may take either operand.
// All of it is deterministic: the same program and the same domain give the same intervals.
//
// STATES. The values a state takes at the calls of a run are those of an interval that holds its
// initial value and that every call keeps: found by iteration, one group of states that depend on
// each other after the other, in the order in which they depend on each other. So the entries of a
// window, each the previous value of the one before it, take one step each, whatever its length.
// An end that keeps growing goes on to the next constant of the program or power of two, and to an
// infinity after a few steps. A call whose checks do not hold ends the run, so the values the next
// call finds are those where they hold.

#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Interpolation.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::expr {

/// What is known of the data a program computes with.
struct Domain {
  /// The values of an input, by its name: one interval, or several in ascending order (the groups
  /// of a mesh, each a point). An input that is not here may have any value, a NaN too.
  std::map<std::string, std::vector<Interval>> inputs;
  /// The array of a grid that a file holds, by GridId, null where it is not known; the program has
  /// the values of its inline grids itself.
  std::function<const reader::datafield::ArrayView*(GridId)> grid;
  /// Whether the states may come from another run than one of this program on this domain, so that
  /// nothing is known of them.
  bool statesFromElsewhere{false};
  Arithmetic arithmetic;
};

/// What the samples of a grid can be.
class SampleBounds {
  public:
  /// Of the grid `desc`, whose array is `view`: null where it is not known.
  SampleBounds(const reader::datafield::GridDesc& desc, const reader::datafield::ArrayView* view);

  /// The values of component `component` at coordinates in `coordinates`, one per axis, in
  /// binary64. `cost` grows by what it took, in operations.
  [[nodiscard]] Interval
      sample(std::int32_t component, const std::vector<Interval>& coordinates, std::size_t& cost);

  /// Of the knots of axis `axis` that lie inside `coordinate`, the middle one, and of an axis that
  /// takes the nearest knot the last coordinate before the middle between two of them; none for an
  /// axis without knots.
  [[nodiscard]] std::optional<double> knotInside(std::size_t axis,
                                                 const Interval& coordinate) const;

  /// Whether the values of the grid are known.
  [[nodiscard]] bool known() const { return view_.has_value(); }

  private:
  struct Nodes {
    std::size_t first{0};
    std::size_t last{0};
  };
  [[nodiscard]] Nodes nodesOf(std::size_t axis, const Interval& coordinate, bool idle) const;
  [[nodiscard]] Nodes nodesAt(std::size_t axis, double coordinate) const;
  [[nodiscard]] Interval valuesOf(std::int32_t component, const std::vector<Nodes>& nodes) const;
  [[nodiscard]] double weightOf(std::size_t axis, const Interval& coordinate, std::size_t& cost);

  std::vector<reader::datafield::Interpolation> interpolations_;
  std::shared_ptr<const reader::datafield::GridData> data_;
  std::optional<reader::datafield::ArrayView> view_;
  /// per component all values of the grid, once they were asked for
  std::map<std::int32_t, Interval> whole_;
  /// per cubic axis of knots its weightOf() over all of it, once it was asked for
  std::map<std::size_t, double> weights_;
};

class Bounds {
  public:
  /// A part of the domain. It belongs to the Bounds that made it.
  class Part {
public:
    /// Whether it is known to hold no point.
    [[nodiscard]] bool empty() const { return empty_; }

private:
    friend class Bounds;
    /// The values of a node here, and those around this part.
    struct Narrowed {
      NodeId node{NoNode};
      Interval values;
      Interval around;
    };
    Part* outer_{nullptr};
    /// The innermost part around this one that says something of a node below lowest_.
    Part* next_{nullptr};
    /// The lowest node this part says something of: a node below it has the values it has around.
    NodeId lowest_{0};
    int depth_{0};
    bool empty_{false};
    std::vector<Narrowed> narrowed_;
    std::unordered_map<NodeId, Interval> values_;
    std::map<std::pair<NodeId, bool>, std::unique_ptr<Part>> branches_;
  };

  /// The values of `program`, which has its types (typed()) and outlives this, on `domain`. Its
  /// states take up to `stateBudget` operations.
  Bounds(const Program& program, const Domain& domain, std::size_t stateBudget);
  ~Bounds() = default;
  Bounds(const Bounds&) = delete;
  Bounds& operator=(const Bounds&) = delete;
  Bounds(Bounds&&) = delete;
  Bounds& operator=(Bounds&&) = delete;

  /// The whole domain.
  [[nodiscard]] Part& everywhere() { return root_; }
  /// The points of `part` where `condition` holds, or does not. It is kept with `part`.
  [[nodiscard]] Part& where(NodeId condition, bool holds, Part& part);
  /// The points of `part` where the nodes have these values. `part` outlives it.
  [[nodiscard]] std::unique_ptr<Part> within(const std::vector<std::pair<NodeId, Interval>>& values,
                                             Part& part);

  /// The values of `node` at the points of `part`.
  [[nodiscard]] Interval value(NodeId node, Part& part);

  /// Stays in a part, so that the values asked for there cost no way to it and back.
  class Stay {
public:
    Stay(Bounds& bounds, Part& part);
    ~Stay();
    Stay(const Stay&) = delete;
    Stay& operator=(const Stay&) = delete;
    Stay(Stay&&) = delete;
    Stay& operator=(Stay&&) = delete;

private:
    Bounds& bounds_;
    Part& before_;
  };

  /// The operations from now on until values are those of the one pass over the program.
  void allow(std::size_t operations);
  [[nodiscard]] bool exhausted() const { return spent_ >= budget_; }
  [[nodiscard]] std::size_t spent() const { return spent_; }

  [[nodiscard]] const Program& program() const { return program_; }
  /// The type `node` is computed in.
  [[nodiscard]] ComputeType typeOf(NodeId node) const {
    return types_[static_cast<std::size_t>(node)];
  }
  /// Whether `node` is 0 or 1: a comparison, or a combination of such.
  [[nodiscard]] bool isTruth(NodeId node) const {
    return truths_[static_cast<std::size_t>(node)] != 0;
  }
  /// The values of an input of several intervals, by its node, each in its type; empty for one of
  /// one interval.
  [[nodiscard]] const std::vector<Interval>& piecesOf(NodeId node) const;
  /// The values of a state at the start of any call, by its number in the program.
  [[nodiscard]] const Interval& stateValues(std::size_t state) const { return stateValues_[state]; }
  /// The samples of a grid.
  [[nodiscard]] SampleBounds& grid(GridId grid);

  private:
  // the values in the current part
  [[nodiscard]] Interval evaluate(NodeId node);
  [[nodiscard]] std::optional<Interval> find(NodeId node);
  void store(NodeId node, const Interval& values);
  [[nodiscard]] std::optional<Interval> computed(NodeId id);
  [[nodiscard]] std::optional<Interval> operand(NodeId node);
  [[nodiscard]] std::optional<Interval> selected(NodeId id, const Node& node);
  [[nodiscard]] std::optional<Interval> combined(NodeId id, const Node& node);
  /// The interval of an operation other than a select, of operands in `args`, in their order.
  [[nodiscard]] Interval
      applied(const Node& node, ComputeType type, const std::vector<Interval>& args);
  [[nodiscard]] Interval
      sum(const Node& node, ComputeType type, const Interval& x, const Interval& y);
  [[nodiscard]] Interval known(NodeId node);
  void onePass();

  // the parts
  void moveTo(Part& part);
  [[nodiscard]] Part& homeOf(NodeId node, Part& part) const;
  void open(Part& part, Part& outer);
  void close(Part& part);

  // what a condition, or an interval, says of the operands of a node: about `part`, whose outer
  // part is the current one
  void imply(NodeId condition, bool holds, Part& part, int depth);
  void implyOperands(NodeId condition, bool holds, Part& part, int depth);
  void ordered(const Node& node, bool holds, Part& part, int depth);
  void equal(const Node& node, bool holds, Part& part, int depth);
  void chosen(const Node& node, bool holds, Part& part, int depth);
  void restrict(NodeId node, const Interval& values, Part& part, int depth);
  void exclude(NodeId node, double value, Part& part, int depth);
  void propagate(NodeId id, const Interval& values, Part& part, int depth);
  void propagateArithmetic(
      const Node& node, ComputeType type, const Interval& values, Part& part, int depth);
  void propagatePower(NodeId base, double exponent, const Interval& power, Part& part, int depth);
  void narrow(NodeId node, const Interval& values, Part& part);
  [[nodiscard]] Interval look(NodeId node, const Part& part);

  // the states
  void rankStates();
  void solveStates();
  void solveGroup(std::size_t group);
  void refineStates();
  [[nodiscard]] double widened(double end, int round, ComputeType type) const;
  [[nodiscard]] Interval initialOf(std::size_t state) const;
  void setState(std::size_t state, const Interval& values);
  void forget();

  const Program& program_;
  const Arena& arena_;
  Arithmetic arithmetic_;
  std::function<const reader::datafield::ArrayView*(GridId)> arrays_;
  std::vector<std::unique_ptr<SampleBounds>> grids_;

  std::vector<NodeId> read_; // the nodes the program reads, ascending
  std::vector<ComputeType> types_;
  std::vector<char> truths_;
  /// per constant and channel its values
  std::vector<Interval> leaves_;
  /// per input of several intervals, by its node
  std::unordered_map<NodeId, std::vector<Interval>> pieces_;
  /// per channel its nodes, one per type it is read in
  std::vector<std::vector<NodeId>> fields_;
  /// per node its values from one pass over the program
  std::vector<Interval> coarse_;

  /// per node what the current part and those around it say of it
  std::vector<Interval> bound_;
  Part root_;
  Part* current_{&root_};
  std::vector<Interval> rootValues_;
  /// per node when its value everywhere was computed, 0 for not yet
  std::vector<std::uint64_t> rootStamps_;
  std::uint64_t clock_{0};
  std::vector<NodeId> pending_;
  // the operands of the operation computed now, and their values
  std::vector<NodeId> kids_;
  std::vector<Interval> args_;
  int nesting_{0};
  std::size_t propagated_{0};
  bool inOnePass_{false};

  std::size_t spent_{0};
  std::size_t budget_{std::numeric_limits<std::size_t>::max()};

  std::vector<Interval> stateValues_;
  /// the states in groups that depend on each other, each after those it depends on
  std::vector<std::vector<std::size_t>> groups_;
  std::vector<char> cyclic_;
  /// per node the last group it reads a state of, -1 for none; per group when its values changed
  std::vector<std::int32_t> ranks_;
  std::vector<std::uint64_t> changed_;
  std::vector<double> rungs_;
};

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_BOUNDS_H_
