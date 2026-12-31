// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Bounds.h"

#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Types.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Datafield/Interpolation.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <ranges>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

namespace df = reader::datafield;

constexpr double Inf = Interval::Infinity;

/// How deep selects are followed into their operands, one inside the other.
constexpr int MaxNesting = 500;
/// How far a condition is followed back through the operations of its operands, and how many of
/// them one condition may touch.
constexpr int MaxDepth = 64;
constexpr std::size_t MaxPropagated = 4096;

/// The nodes of a grid looked at for one sample; the values of a larger part of it are those of the
/// whole grid.
constexpr std::size_t MaxSampledNodes = 4096;
/// The nodes of a grid whose values are looked at at all.
constexpr std::size_t MaxGridNodes = std::size_t{1} << 30U;
/// How many nodes of a grid cost as much as an operation.
constexpr std::size_t NodesPerOperation = 16;

/// The iteration of a state: the rounds that take the values as they are, those that go on to the
/// next constant or power of two, those that go on by many of these, and those back again, as long
/// as they make a difference.
constexpr int ExactRounds = 3;
constexpr int FineRounds = 8;
constexpr int CoarseRounds = 6;
constexpr int CoarseStep = 16;
constexpr int DescendingRounds = 20;
/// The rounds that take into account what the checks say of the states.
constexpr int CheckedRounds = 2;

Interval negated(const Interval& x) { return apply(Fn::Neg, &x, ComputeType::F64, Arithmetic{}); }

/// The cell of an axis of the `num` knots at `knots` that `x` is in, by the knot it begins with, as
/// the written-out lookup finds it (Expand.cpp): the first one before the knots and for a NaN, the
/// last one beyond them.
std::int64_t cellOf(const double* knots, std::int64_t num, double x) {
  const std::int64_t atOrBelow =
      std::isnan(x) ? 0 : std::upper_bound(knots, knots + num, x) - knots;
  return std::max<std::int64_t>(std::min(atOrBelow - 1, num - 2), 0);
}

} // namespace

// =================================================================== grids =====

SampleBounds::SampleBounds(const df::GridDesc& desc, const df::ArrayView* view) {
  if (desc.kind == df::GridKind::Inline && desc.data != nullptr) {
    data_ = desc.data;
    df::ArrayView array;
    array.data = data_->values.data();
    array.type = df::ElementType::Double;
    array.dimensions = static_cast<unsigned>(data_->knots.size());
    std::size_t nodes = 1;
    for (const auto& knots : data_->knots) {
      nodes *= knots.size();
    }
    if (array.dimensions == 0 || array.dimensions > df::MaxGridDimensions || nodes == 0 ||
        data_->values.size() % nodes != 0) {
      return;
    }
    array.components = static_cast<unsigned>(data_->values.size() / nodes);
    std::size_t stride = array.components;
    for (std::size_t d = 0; d < data_->knots.size(); ++d) {
      array.num[d] = static_cast<unsigned>(data_->knots[d].size());
      array.stride[d] = stride;
      array.knots[d] = data_->knots[d].data();
      stride *= data_->knots[d].size();
    }
    view_ = array;
  } else if (view != nullptr && view->data != nullptr) {
    // the slices of a window are known, those of the file before and after it are not
    for (unsigned d = 0; d < view->dimensions; ++d) {
      if (view->before[d] != 0 || view->after[d] != 0) {
        return;
      }
    }
    view_ = *view;
  }
  if (view_.has_value()) {
    std::size_t nodes = 1;
    for (std::size_t d = 0; d < view_->dimensions; ++d) {
      interpolations_.push_back(desc.interpolationOf(d));
      nodes *= view_->num[d];
    }
    if (nodes == 0 || nodes > MaxGridNodes) {
      view_.reset();
    }
  }
}

/// The nodes a sample at `x` reads along axis `axis`, as the written-out lookup finds them
/// (Expand.cpp): a NaN those of the lower end.
SampleBounds::Nodes SampleBounds::nodesAt(std::size_t axis, double x) const {
  const df::ArrayView& view = view_.value();
  const auto num = static_cast<std::int64_t>(view.num[axis]);
  const std::int64_t top = num - 1;
  const df::Interpolation scheme = interpolations_[axis];
  const auto from = [&](std::int64_t first, std::int64_t width) {
    return Nodes{.first = static_cast<std::size_t>(first),
                 .last = static_cast<std::size_t>(std::min(first + width - 1, top))};
  };
  // the value of the last node below the coordinate, or of the first at or above it
  const auto step = [&](std::int64_t below) {
    return from(scheme == df::Interpolation::Previous ? std::max<std::int64_t>(below - 1, 0)
                                                      : std::min(below, top),
                1);
  };
  const bool steps = scheme == df::Interpolation::Previous || scheme == df::Interpolation::Next;
  // of the cell that begins with node `index`, its two nodes, or four with those around it
  const auto around = [&](std::int64_t index) {
    return scheme == df::Interpolation::Linear ? from(index, 2)
                                               : from(std::min(std::max<std::int64_t>(index - 1, 0),
                                                               std::max<std::int64_t>(num - 4, 0)),
                                                      4);
  };

  if (const double* knots = view.knots[axis]; knots != nullptr) {
    if (steps) {
      return step(std::isnan(x) ? 0 : std::lower_bound(knots, knots + num, x) - knots);
    }
    const std::int64_t index = cellOf(knots, num, x);
    if (scheme == df::Interpolation::Nearest) {
      const std::int64_t next = std::min(index + 1, top);
      return from(0.5 * (knots[index] + knots[next]) <= x ? next : index, 1);
    }
    return around(index);
  }

  double raw = (x - view.min[axis]) * view.deltaInv[axis];
  const bool above = raw > static_cast<double>(top);
  raw = raw > 0.0 ? std::min(raw, static_cast<double>(top)) : 0.0;
  if (steps) {
    return step(above ? num : static_cast<std::int64_t>(std::ceil(raw)));
  }
  if (scheme == df::Interpolation::Nearest) {
    return from(std::lround(raw), 1);
  }
  return around(
      std::min(static_cast<std::int64_t>(std::floor(raw)), std::max<std::int64_t>(num - 2, 0)));
}

/// The nodes that samples at coordinates in `coordinate` read along axis `axis`; with `idle` also
/// one that they give the weight zero, which spoils a sample if it is no number.
SampleBounds::Nodes
    SampleBounds::nodesOf(std::size_t axis, const Interval& coordinate, bool idle) const {
  const df::ArrayView& view = view_.value();
  constexpr double Undefined = std::numeric_limits<double>::quiet_NaN();
  if (!coordinate.hasNumber()) {
    return nodesAt(axis, Undefined);
  }
  Nodes nodes{.first = nodesAt(axis, coordinate.lo).first,
              .last = nodesAt(axis, coordinate.hi).last};
  // a sample on a node gives the node after it the weight zero
  if (!idle && interpolations_[axis] == df::Interpolation::Linear && nodes.last > nodes.first) {
    const std::size_t node = nodes.last - 1;
    const bool on =
        view.knots[axis] != nullptr
            ? coordinate.hi == view.knots[axis][node]
            : (coordinate.hi - view.min[axis]) * view.deltaInv[axis] == static_cast<double>(node);
    nodes.last = on ? node : nodes.last;
  }
  if (coordinate.nan) {
    const Nodes lower = nodesAt(axis, Undefined);
    nodes.first = std::min(nodes.first, lower.first);
    nodes.last = std::max(nodes.last, lower.last);
  }
  return nodes;
}

/// What the magnitudes of the weights of the cubic stencil of axis `axis` add up to, at most, for
/// coordinates in `coordinate`. The weights add up to one, and the two outer ones are the negative
/// ones: -lower0 s (1 - s)^2 and -upper1 s^2 (1 - s) (Expand.cpp), no more together than a quarter
/// of the larger one of lower0 and upper1. At equal distances both are a half.
double SampleBounds::weightOf(std::size_t axis, const Interval& coordinate, std::size_t& cost) {
  const df::ArrayView& view = view_.value();
  const double* knots = view.knots[axis];
  if (knots == nullptr) {
    return 1.25;
  }
  const auto num = static_cast<std::int64_t>(view.num[axis]);
  const auto largest = [&](std::int64_t first, std::int64_t last) {
    double factor = 0.0;
    // the cells at the ends of the axis are linear
    first = std::max<std::int64_t>(first, 1);
    last = std::min(last, num - 3);
    for (std::int64_t k = first; k <= last; ++k) {
      const double below = knots[k] - knots[k - 1];
      const double cell = knots[k + 1] - knots[k];
      const double above = knots[k + 2] - knots[k + 1];
      const double lower0 = cell * cell / (below * (below + cell));
      const double upper1 = cell * cell / (above * (cell + above));
      if (!std::isfinite(lower0) || !std::isfinite(upper1)) {
        return Inf;
      }
      factor = std::max({factor, lower0, upper1});
    }
    cost +=
        static_cast<std::size_t>(std::max<std::int64_t>(last - first + 1, 0)) / NodesPerOperation;
    return 1.0 + 0.5 * factor;
  };
  // a NaN is in the first cell
  const std::int64_t first =
      coordinate.nan || !coordinate.hasNumber() ? 0 : cellOf(knots, num, coordinate.lo);
  const std::int64_t last = coordinate.hasNumber() ? cellOf(knots, num, coordinate.hi) : 0;
  if (last - first < static_cast<std::int64_t>(MaxSampledNodes)) {
    return largest(first, last);
  }
  auto found = weights_.find(axis);
  if (found == weights_.end()) {
    found = weights_.emplace(axis, largest(0, num - 2)).first;
  }
  return found->second;
}

Interval SampleBounds::valuesOf(std::int32_t component, const std::vector<Nodes>& nodes) const {
  const df::ArrayView& view = view_.value();
  const std::size_t dimensions = nodes.size();
  std::vector<std::size_t> at(dimensions);
  std::size_t offset = static_cast<std::size_t>(component) * view.componentStride;
  for (std::size_t d = 0; d < dimensions; ++d) {
    at[d] = nodes[d].first;
    offset += at[d] * view.stride[d];
  }
  Interval values = Interval::none();
  const auto scan = [&](const auto* data) {
    while (true) {
      // the first axis innermost
      for (std::size_t i = nodes[0].first; i <= nodes[0].last; ++i) {
        const auto value =
            static_cast<double>(data[offset + (i - nodes[0].first) * view.stride[0]]);
        if (std::isnan(value)) {
          values.nan = true;
        } else {
          values.lo = std::min(values.lo, value);
          values.hi = std::max(values.hi, value);
        }
      }
      std::size_t d = 1;
      for (; d < dimensions; ++d) {
        if (at[d] < nodes[d].last) {
          ++at[d];
          offset += view.stride[d];
          break;
        }
        offset -= (at[d] - nodes[d].first) * view.stride[d];
        at[d] = nodes[d].first;
      }
      if (d >= dimensions) {
        return;
      }
    }
  };
  if (view.type == df::ElementType::Float) {
    scan(static_cast<const float*>(view.data));
  } else {
    scan(static_cast<const double*>(view.data));
  }
  return values;
}

Interval SampleBounds::sample(std::int32_t component,
                              const std::vector<Interval>& coordinates,
                              std::size_t& cost) {
  for (const Interval& coordinate : coordinates) {
    if (coordinate.isNone()) {
      return Interval::none();
    }
  }
  if (!view_.has_value() || coordinates.size() != view_->dimensions || component < 0 ||
      std::cmp_greater_equal(component, view_->components)) {
    return Interval::any();
  }
  const auto count = [](const std::vector<Nodes>& nodes) {
    std::size_t product = 1;
    for (const Nodes& along : nodes) {
      product *= along.last - along.first + 1;
    }
    return product;
  };
  auto found = whole_.find(component);
  if (found == whole_.end()) {
    std::vector<Nodes> all;
    all.reserve(view_->dimensions);
    for (std::size_t d = 0; d < view_->dimensions; ++d) {
      all.push_back(Nodes{.first = 0, .last = static_cast<std::size_t>(view_->num[d]) - 1});
    }
    found = whole_.emplace(component, valuesOf(component, all)).first;
    cost += count(all) / NodesPerOperation;
  }
  const Interval& whole = found->second;
  if (whole.hasNumber() && !whole.isBounded()) {
    return Interval::any();
  }

  std::vector<Nodes> nodes;
  bool linear = false;
  bool cubic = false;
  // what the magnitudes of the weights of a sample add up to, whose sum is one
  double weight = 1.0;
  for (std::size_t d = 0; d < coordinates.size(); ++d) {
    nodes.push_back(nodesOf(d, coordinates[d], whole.nan));
    linear = linear || interpolations_[d] == df::Interpolation::Linear;
    if (interpolations_[d] == df::Interpolation::Cubic) {
      cubic = true;
      weight *= weightOf(d, coordinates[d], cost);
    }
  }
  const std::size_t sampled = count(nodes);
  Interval values = whole;
  if (sampled <= MaxSampledNodes) {
    values = valuesOf(component, nodes);
    cost += sampled / NodesPerOperation;
  }
  if (!values.hasNumber()) {
    return values;
  }
  const auto from = [&](double lo, double hi) {
    return Interval{.lo = lo, .hi = hi, .nan = values.nan};
  };
  if (cubic) {
    const double beyond = 0.5 * (weight - 1.0) * (values.hi - values.lo) +
                          1e-12 * weight * std::max(std::abs(values.lo), std::abs(values.hi));
    if (!std::isfinite(beyond)) {
      return Interval::any();
    }
    return outward(from(values.lo - beyond, values.hi + beyond));
  }
  if (linear) {
    // a mean of the values with weights that are not negative, each a few roundings off
    constexpr double Rounding = 1e-14;
    const double size = std::max(std::abs(values.lo), std::abs(values.hi));
    const double below = values.lo >= 0 ? values.lo : size;
    const double above = values.hi <= 0 ? -values.hi : size;
    return from(values.lo - below * Rounding, values.hi + above * Rounding);
  }
  return values;
}

std::optional<double> SampleBounds::knotInside(std::size_t axis, const Interval& coordinate) const {
  if (!view_.has_value() || axis >= view_->dimensions || view_->knots[axis] == nullptr ||
      !coordinate.hasNumber()) {
    return std::nullopt;
  }
  const double* knots = view_->knots[axis];
  if (interpolations_[axis] == df::Interpolation::Nearest) {
    const std::size_t lowest = nodesAt(axis, coordinate.lo).first;
    const std::size_t highest = nodesAt(axis, coordinate.hi).first;
    if (lowest >= highest) {
      return std::nullopt;
    }
    const double* below = knots + lowest + (highest - lowest) / 2;
    return std::nextafter(0.5 * (below[0] + below[1]), -Inf);
  }
  const double* end = knots + view_->num[axis];
  const double* first = std::lower_bound(knots, end, coordinate.lo);
  const double* last = std::lower_bound(knots, end, coordinate.hi);
  if (first >= last) {
    return std::nullopt;
  }
  return first[(last - first) / 2];
}

// =================================================================== parts =====

Bounds::Stay::Stay(Bounds& bounds, Part& part) : bounds_(bounds), before_(*bounds.current_) {
  bounds_.moveTo(part);
}

Bounds::Stay::~Stay() { bounds_.moveTo(before_); }

void Bounds::moveTo(Part& part) {
  const auto enter = [&](const Part& inner) {
    for (const auto& narrowed : inner.narrowed_) {
      bound_[static_cast<std::size_t>(narrowed.node)] = narrowed.values;
    }
  };
  const auto leave = [&](const Part& inner) {
    for (const auto& narrowed : inner.narrowed_) {
      bound_[static_cast<std::size_t>(narrowed.node)] = narrowed.around;
    }
  };
  Part* to = &part;
  if (to->outer_ == current_ && to != current_) {
    enter(*to);
    current_ = to;
    return;
  }
  std::vector<Part*> way;
  while (current_ != to) {
    if (current_->depth_ >= to->depth_) {
      leave(*current_);
      current_ = current_->outer_;
    } else {
      way.push_back(to);
      to = to->outer_;
    }
  }
  for (auto* inner : std::views::reverse(way)) {
    enter(*inner);
    current_ = inner;
  }
}

/// The part around `part`, or itself, that says something of an operand of `node`: where the values
/// of `node` are those it has in `part`.
Bounds::Part& Bounds::homeOf(NodeId node, Part& part) const {
  Part* home = &part;
  while (node < home->lowest_) {
    home = home->next_;
  }
  return *home;
}

void Bounds::open(Part& part, Part& outer) {
  part.outer_ = &outer;
  part.depth_ = outer.depth_ + 1;
  part.empty_ = outer.empty_;
}

/// The part is made, while its outer one is the current one.
void Bounds::close(Part& part) {
  part.lowest_ = std::numeric_limits<NodeId>::max();
  for (auto& narrowed : part.narrowed_) {
    part.lowest_ = std::min(part.lowest_, narrowed.node);
    narrowed.around = bound_[static_cast<std::size_t>(narrowed.node)];
  }
  part.next_ = part.outer_->lowest_ < part.lowest_ ? part.outer_ : part.outer_->next_;
}

Bounds::Part& Bounds::where(NodeId condition, bool holds, Part& part) {
  auto& slot = part.branches_[{condition, holds}];
  if (slot != nullptr) {
    return *slot;
  }
  auto made = std::make_unique<Part>();
  const Stay stay(*this, part);
  open(*made, part);
  const std::size_t propagated = std::exchange(propagated_, 0);
  imply(condition, holds, *made, 0);
  // once more, with what a later comparison of the condition said of the values of an earlier one,
  // and of those that values bounded before are computed of
  if (!made->empty_ && !made->narrowed_.empty() && arena_[condition].kind == Kind::PW) {
    implyOperands(condition, holds, *made, 0);
    for (std::size_t k = 0; k < made->narrowed_.size() && !made->empty_; ++k) {
      const Part::Narrowed again = made->narrowed_[k];
      propagate(again.node, again.values, *made, 1);
    }
  }
  if (!made->empty_ && (!holds || isTruth(condition))) {
    narrow(condition, Interval::of(holds ? 1.0 : 0.0), *made);
  }
  propagated_ = propagated;
  close(*made);
  // the parts made meanwhile left the slot where it is
  slot = std::move(made);
  return *slot;
}

std::unique_ptr<Bounds::Part> Bounds::within(const std::vector<std::pair<NodeId, Interval>>& values,
                                             Part& part) {
  auto made = std::make_unique<Part>();
  const Stay stay(*this, part);
  open(*made, part);
  const std::size_t propagated = std::exchange(propagated_, 0);
  for (const auto& [node, interval] : values) {
    confine(node, interval, *made, 0);
  }
  propagated_ = propagated;
  close(*made);
  return made;
}

// ================================================================== values =====

Interval Bounds::value(NodeId node, Part& part) {
  if (part.empty_) {
    return Interval::none();
  }
  const Stay stay(*this, part);
  return evaluate(node);
}

/// The values of `node` in the current part. The operands it needs come first, without recursion: a
/// sum of ten thousand terms is ten thousand operations deep.
Interval Bounds::evaluate(NodeId node) {
  const std::size_t base = pending_.size();
  pending_.push_back(node);
  Interval values;
  while (pending_.size() > base) {
    const NodeId next = pending_.back();
    auto found = find(next);
    if (!found.has_value()) {
      found = computed(next);
      if (!found.has_value()) {
        continue;
      }
      found = meet(*found, bound_[static_cast<std::size_t>(next)]);
      store(next, *found);
    }
    values = *found;
    pending_.pop_back();
  }
  return values;
}

std::optional<Interval> Bounds::find(NodeId node) {
  const auto at = static_cast<std::size_t>(node);
  const Kind kind = arena_[node].kind;
  if (kind == Kind::Const || kind == Kind::Field) {
    return meet(leaves_[at], bound_[at]);
  }
  const Part& home = homeOf(node, *current_);
  if (home.outer_ == nullptr) {
    const std::int32_t rank = ranks_[at];
    if (rootStamps_[at] != 0 &&
        (rank < 0 || rootStamps_[at] > changed_[static_cast<std::size_t>(rank)])) {
      return rootValues_[at];
    }
  } else if (const auto found = home.values_.find(node); found != home.values_.end()) {
    return found->second;
  }
  if (exhausted()) {
    return meet(coarse_[at], bound_[at]);
  }
  return std::nullopt;
}

void Bounds::store(NodeId node, const Interval& values) {
  Part& home = homeOf(node, *current_);
  if (home.outer_ == nullptr) {
    rootValues_[static_cast<std::size_t>(node)] = values;
    rootStamps_[static_cast<std::size_t>(node)] = ++clock_;
  } else {
    home.values_[node] = values;
  }
}

/// The values of an operand, or none while they are to be computed before.
std::optional<Interval> Bounds::operand(NodeId node) {
  auto found = find(node);
  if (!found.has_value()) {
    pending_.push_back(node);
  }
  return found;
}

std::optional<Interval> Bounds::computed(NodeId id) {
  const Node& node = arena_[id];
  if (node.kind == Kind::PW && node.fn == Fn::Select) {
    return selected(id, node);
  }
  if (node.kind == Kind::PW && (node.fn == Fn::And || node.fn == Fn::Or)) {
    return combined(id, node);
  }
  arena_.children(id, kids_);
  args_.clear();
  for (const NodeId kid : kids_) {
    if (const auto values = operand(kid)) {
      args_.push_back(*values);
    }
  }
  if (args_.size() < kids_.size()) {
    return std::nullopt;
  }
  ++spent_;
  return applied(node, typeOf(id), args_);
}

std::optional<Interval> Bounds::selected(NodeId id, const Node& node) {
  const auto condition = operand(node.a);
  if (!condition.has_value() || condition->isNone()) {
    return condition;
  }
  if (const auto taken = truthOf(*condition)) {
    return operand(*taken ? node.b : node.c);
  }
  if (nesting_ >= MaxNesting) {
    const auto x = operand(node.b);
    const auto y = operand(node.c);
    return x.has_value() && y.has_value() ? std::optional(hull(*x, *y)) : std::nullopt;
  }
  ++spent_;
  Part& here = homeOf(id, *current_);
  Interval values = Interval::none();
  ++nesting_;
  for (const bool side : {true, false}) {
    values = hull(values, value(side ? node.b : node.c, where(node.a, side, here)));
  }
  --nesting_;
  return values;
}

std::optional<Interval> Bounds::combined(NodeId id, const Node& node) {
  // the truth value of an operand that is the one of the whole
  const bool decides = node.fn == Fn::Or;
  const auto x = operand(node.a);
  if (!x.has_value() || x->isNone()) {
    return x;
  }
  const auto first = truthOf(*x);
  if (first == decides) {
    return Interval::of(decides ? 1.0 : 0.0);
  }
  std::optional<bool> second;
  if (first.has_value() || nesting_ >= MaxNesting) {
    const auto y = operand(node.b);
    if (!y.has_value() || y->isNone()) {
      return y;
    }
    second = truthOf(*y);
  } else {
    // the second one matters where the first does not decide
    ++nesting_;
    const Interval y = value(node.b, where(node.a, !decides, homeOf(id, *current_)));
    --nesting_;
    second = y.isNone() ? decides : truthOf(y);
  }
  ++spent_;
  if (second == decides) {
    return Interval::of(decides ? 1.0 : 0.0);
  }
  return first.has_value() && second.has_value() ? Interval::of(decides ? 0.0 : 1.0)
                                                 : Interval::truthValue();
}

Interval Bounds::applied(const Node& node, ComputeType type, const std::vector<Interval>& args) {
  if (type != ComputeType::F32 && type != ComputeType::F64) {
    return Interval::any();
  }
  switch (node.kind) {
  case Kind::PW:
    if (arity(node.fn) == 2 && node.a == node.b) {
      return applyToSame(node.fn, args[0], type, arithmetic_);
    }
    if (node.fn == Fn::Add || node.fn == Fn::Sub) {
      return sum(node, type, args[0], args[1]);
    }
    return apply(node.fn, args.data(), type, arithmetic_);
  case Kind::Cast:
    return convert(args[0], type);
  case Kind::Lookup:
    return convert(grid(node.grid).sample(node.comp, args, spent_), type);
  case Kind::Percentile: {
    // between two of the values, and undefined with any of them or beyond 0 to 100 percent
    const Interval& p = args[0];
    Interval values = Interval::none();
    for (std::size_t k = 1; k < args.size(); ++k) {
      if (args[k].isNone() || p.isNone()) {
        return Interval::none();
      }
      values = hull(values, args[k]);
    }
    spent_ += args.size();
    if (!values.hasNumber() || !p.hasNumber()) {
      return Interval::undefined();
    }
    values.nan =
        values.nan || p.nan || p.lo < 0 || p.hi > 100 || !std::isfinite(values.hi - values.lo);
    return convert(values, type);
  }
  default:
    // what a projection gives, and the parts of a written-out lookup
    return Interval::any();
  }
}

/// The values of a sum or a difference, with a product among its operands contracted into it or not
/// (Expand.cpp: Expander::contracted()).
Interval Bounds::sum(const Node& node, ComputeType type, const Interval& x, const Interval& y) {
  const std::array<Interval, 2> args{x, y};
  Interval values = apply(node.fn, args.data(), type, arithmetic_);
  if (!arithmetic_.contracts || node.strict) {
    return values;
  }
  for (const bool left : {true, false}) {
    NodeId product = left ? node.a : node.b;
    bool negative = !left && node.fn == Fn::Sub;
    while (arena_[product].kind == Kind::PW && arena_[product].fn == Fn::Neg) {
      product = arena_[product].a;
      negative = !negative;
    }
    const Node& factors = arena_[product];
    if (factors.kind != Kind::PW || factors.fn != Fn::Mul || factors.strict) {
      continue;
    }
    const Interval added = node.fn == Fn::Sub ? negated(y) : y;
    const Interval other = left ? added : x;
    const Interval fused = contracted(
        known(factors.a), known(factors.b), negative, factors.a == factors.b, other, type);
    // no further from the product as it is rounded than a rounding, which may be known to be less
    // than its factors say
    const Interval rounded = unrounded(known(product), type);
    const std::array<Interval, 2> terms{negative ? negated(rounded) : rounded, other};
    values = hull(values, meet(fused, apply(Fn::Add, terms.data(), type, arithmetic_)));
  }
  return values;
}

/// The values of a node that a value computed now is made of, whatever is known of them.
Interval Bounds::known(NodeId node) {
  if (!inOnePass_) {
    if (const auto found = find(node)) {
      return *found;
    }
  }
  const auto at = static_cast<std::size_t>(node);
  return meet(coarse_[at], bound_[at]);
}

/// The values of all nodes from one pass over the program, in which a select may take either
/// operand.
void Bounds::onePass() {
  inOnePass_ = true;
  for (const NodeId id : read_) {
    const auto at = static_cast<std::size_t>(id);
    const Node& node = arena_[id];
    if (node.kind == Kind::Const || node.kind == Kind::Field) {
      coarse_[at] = leaves_[at];
      continue;
    }
    arena_.children(id, kids_);
    args_.clear();
    for (const NodeId kid : kids_) {
      args_.push_back(coarse_[static_cast<std::size_t>(kid)]);
    }
    coarse_[at] = applied(node, typeOf(id), args_);
  }
  inOnePass_ = false;
}

SampleBounds& Bounds::grid(GridId grid) {
  auto& bounds = grids_.at(static_cast<std::size_t>(grid));
  if (bounds == nullptr) {
    const df::GridDesc& desc = program_.grids()[static_cast<std::size_t>(grid)];
    bounds = std::make_unique<SampleBounds>(desc, arrays_ ? arrays_(grid) : nullptr);
  }
  return *bounds;
}

const std::vector<Interval>& Bounds::piecesOf(NodeId node) const {
  static const std::vector<Interval> One;
  const auto found = pieces_.find(node);
  return found == pieces_.end() ? One : found->second;
}

void Bounds::allow(std::size_t operations) {
  if (exhausted()) {
    forget();
  }
  budget_ = spent_ + operations;
}

void Bounds::forget() {
  std::ranges::fill(rootStamps_, 0);
  root_.branches_.clear();
}

// ============================================================== conditions =====

Interval Bounds::look(NodeId node, const Part& part) {
  for (const auto& narrowed : part.narrowed_) {
    if (narrowed.node == node) {
      return narrowed.values;
    }
  }
  return evaluate(node);
}

void Bounds::narrow(NodeId node, const Interval& values, Part& part) {
  for (auto& narrowed : part.narrowed_) {
    if (narrowed.node == node) {
      narrowed.values = values;
      return;
    }
  }
  part.narrowed_.push_back(Part::Narrowed{.node = node, .values = values, .around = {}});
}

/// What it says of its operands that `condition` holds, or does not.
void Bounds::imply(NodeId condition, bool holds, Part& part, int depth) {
  if (part.empty_ || depth > MaxDepth) {
    return;
  }
  const Interval now = look(condition, part);
  if (now.isNone()) {
    part.empty_ = true;
    return;
  }
  if (const auto truth = truthOf(now)) {
    // nothing new where it does anyway
    part.empty_ = *truth != holds;
    return;
  }
  implyOperands(condition, holds, part, depth);
}

void Bounds::implyOperands(NodeId condition, bool holds, Part& part, int depth) {
  const Node& node = arena_[condition];
  if (node.kind == Kind::PW) {
    switch (node.fn) {
    case Fn::Lt:
    case Fn::Le:
      ordered(node, holds, part, depth);
      return;
    case Fn::Eq:
      equal(node, holds, part, depth);
      return;
    case Fn::And:
    case Fn::Or: {
      // both operands, or the one the other leaves it to
      const bool decides = node.fn == Fn::Or;
      if (holds != decides) {
        imply(node.a, holds, part, depth + 1);
        imply(node.b, holds, part, depth + 1);
      } else if (truthOf(look(node.a, part)) == !holds) {
        imply(node.b, holds, part, depth + 1);
      } else if (truthOf(look(node.b, part)) == !holds) {
        imply(node.a, holds, part, depth + 1);
      }
      return;
    }
    case Fn::Select:
      chosen(node, holds, part, depth);
      return;
    default:
      break;
    }
  }
  // a number as a condition: zero, or anything else
  if (holds) {
    exclude(condition, 0.0, part, depth);
  } else {
    confine(condition, Interval::of(0.0), part, depth);
  }
}

/// `a < b` or `a <= b`; where it does not hold, one of them may be a NaN.
void Bounds::ordered(const Node& node, bool holds, Part& part, int depth) {
  const ComputeType type = typeOf(node.a);
  const bool strict = node.fn == Fn::Lt;
  if (node.a == node.b) {
    if (!strict) {
      confine(node.a, holds ? Interval::number(-Inf, Inf) : Interval::undefined(), part, depth);
    }
    return;
  }
  const Interval a = look(node.a, part);
  const Interval b = look(node.b, part);
  if (holds) {
    confine(node.a, Interval::number(-Inf, strict ? before(b.hi, type) : b.hi), part, depth);
    confine(node.b, Interval::number(strict ? after(a.lo, type) : a.lo, Inf), part, depth);
    return;
  }
  if (!b.nan) {
    confine(node.a,
            Interval{.lo = strict ? b.lo : after(b.lo, type), .hi = Inf, .nan = true},
            part,
            depth);
  }
  if (!a.nan) {
    confine(node.b,
            Interval{.lo = -Inf, .hi = strict ? a.hi : before(a.hi, type), .nan = true},
            part,
            depth);
  }
}

void Bounds::equal(const Node& node, bool holds, Part& part, int depth) {
  if (node.a == node.b) {
    confine(node.a, holds ? Interval::number(-Inf, Inf) : Interval::undefined(), part, depth);
    return;
  }
  // `c == 0` is how a condition is negated
  for (const bool left : {true, false}) {
    const Node& zero = arena_[left ? node.a : node.b];
    if (zero.kind == Kind::Const && zero.value == 0.0) {
      imply(left ? node.b : node.a, !holds, part, depth + 1);
      return;
    }
  }
  const Interval a = look(node.a, part);
  const Interval b = look(node.b, part);
  if (holds) {
    confine(node.a, Interval::number(b.lo, b.hi), part, depth);
    confine(node.b, Interval::number(a.lo, a.hi), part, depth);
    return;
  }
  if (b.isPoint()) {
    exclude(node.a, b.lo, part, depth);
  }
  if (a.isPoint()) {
    exclude(node.b, a.lo, part, depth);
  }
}

/// A select as a condition, as `and` and `or` are translated to: where one operand cannot be as it
/// has to, it is the other one.
void Bounds::chosen(const Node& node, bool holds, Part& part, int depth) {
  if (const auto taken = truthOf(look(node.a, part))) {
    imply(*taken ? node.b : node.c, holds, part, depth + 1);
    return;
  }
  for (const bool side : {true, false}) {
    const Interval there = value(side ? node.b : node.c, where(node.a, side, *current_));
    if (there.isNone() || truthOf(there) == !holds) {
      imply(node.a, !side, part, depth + 1);
      imply(side ? node.c : node.b, holds, part, depth + 1);
      return;
    }
  }
}

/// `node` is not `value`, which can only be used where that is an end of its interval.
void Bounds::exclude(NodeId node, double value, Part& part, int depth) {
  const ComputeType type = typeOf(node);
  const Interval now = look(node, part);
  confine(node,
          Interval{.lo = now.lo == value ? after(value, type) : now.lo,
                   .hi = now.hi == value ? before(value, type) : now.hi,
                   .nan = true},
          part,
          depth);
}

/// `node` has a value in `values`.
void Bounds::confine(NodeId node, const Interval& values, Part& part, int depth) {
  if (part.empty_) {
    return;
  }
  const Interval now = look(node, part);
  Interval both = fitted(meet(now, values), typeOf(node));
  if (const auto found = pieces_.find(node); found != pieces_.end()) {
    Interval inPieces = Interval::none();
    for (const Interval& piece : found->second) {
      inPieces = hull(inPieces, meet(piece, both));
    }
    both = inPieces;
  }
  if (both.isNone()) {
    part.empty_ = true;
    return;
  }
  if (both == now || ++propagated_ > MaxPropagated) {
    return;
  }
  narrow(node, both, part);
  if (depth < MaxDepth) {
    propagate(node, both, part, depth + 1);
  }
}

/// What it says of the operands of `id` that its value is in `values`.
void Bounds::propagate(NodeId id, const Interval& values, Part& part, int depth) {
  ++spent_;
  const Node& node = arena_[id];
  const ComputeType type = typeOf(id);
  if (node.kind == Kind::Field) {
    // the same input, read in another type
    for (const NodeId other : fields_[static_cast<std::size_t>(node.ch)]) {
      if (other != id) {
        const bool wider = type == ComputeType::F32 && typeOf(other) == ComputeType::F64;
        confine(
            other, wider ? unrounded(values, type) : convert(values, typeOf(other)), part, depth);
      }
    }
    return;
  }
  if (node.kind == Kind::Cast) {
    const bool rounds = type == ComputeType::F32 && typeOf(node.a) == ComputeType::F64;
    confine(node.a, rounds ? unrounded(values, type) : values, part, depth);
    return;
  }
  if (node.kind != Kind::PW) {
    return;
  }
  switch (node.fn) {
  case Fn::Neg:
    confine(node.a, negated(values), part, depth);
    return;
  case Fn::Abs: {
    const Interval x = look(node.a, part);
    confine(node.a,
            Interval{.lo = x.lo > -values.lo ? values.lo : -values.hi,
                     .hi = x.hi < values.lo ? -values.lo : values.hi,
                     .nan = values.nan},
            part,
            depth);
    return;
  }
  case Fn::Min:
  case Fn::Max: {
    // no operand is beyond the extreme one, but a NaN; and where one cannot be it, the other is
    const bool least = node.fn == Fn::Min;
    const Interval beyond = least ? Interval{.lo = values.lo, .hi = Inf, .nan = true}
                                  : Interval{.lo = -Inf, .hi = values.hi, .nan = true};
    confine(node.a, beyond, part, depth);
    confine(node.b, beyond, part, depth);
    if (!values.nan) {
      const Interval a = look(node.a, part);
      const Interval b = look(node.b, part);
      const auto cannot = [&](const Interval& x) {
        return least ? x.lo > values.hi : x.hi < values.lo;
      };
      const Interval extreme{.lo = values.lo, .hi = values.hi, .nan = false};
      if (cannot(b)) {
        confine(node.a, extreme, part, depth);
      }
      if (cannot(a)) {
        confine(node.b, extreme, part, depth);
      }
    }
    return;
  }
  case Fn::Select: {
    if (const auto taken = truthOf(look(node.a, part))) {
      confine(*taken ? node.b : node.c, values, part, depth);
      return;
    }
    for (const bool side : {true, false}) {
      const Interval there = value(side ? node.b : node.c, where(node.a, side, *current_));
      if (meet(there, values).isNone()) {
        imply(node.a, !side, part, depth);
        confine(side ? node.c : node.b, values, part, depth);
        return;
      }
    }
    return;
  }
  case Fn::Lt:
  case Fn::Le:
  case Fn::Eq:
  case Fn::And:
  case Fn::Or:
    if (const auto truth = truthOf(values)) {
      implyOperands(id, *truth, part, depth);
    }
    return;
  default:
    if (!values.nan) {
      propagateArithmetic(node, type, values, part, depth);
    }
    return;
  }
}

/// The same for an operation that gives a number, in `values`, only of numbers.
void Bounds::propagateArithmetic(
    const Node& node, ComputeType type, const Interval& values, Part& part, int depth) {
  const int ulps = type == ComputeType::F32 ? arithmetic_.quotientUlps : 0;
  // an operation on exact values, whose result is no NaN
  const auto exact = [](Fn fn, const Interval& x, const Interval& y) {
    const std::array<Interval, 2> args{x, y};
    const Interval result = outward(apply(fn, args.data(), ComputeType::F64, Arithmetic{}));
    return result.hasNumber() ? Interval::number(result.lo, result.hi)
                              : Interval::number(-Inf, Inf);
  };
  // a term that is a product may have come into the sum before it was rounded
  const auto term = [&](NodeId id, const Interval& x) {
    NodeId product = id;
    while (arena_[product].kind == Kind::PW && arena_[product].fn == Fn::Neg) {
      product = arena_[product].a;
    }
    const bool contracts =
        arithmetic_.contracts && arena_[product].kind == Kind::PW && arena_[product].fn == Fn::Mul;
    confine(id, contracts ? unrounded(x, type) : x, part, depth);
  };
  const Interval wide = unrounded(values, type);
  switch (node.fn) {
  case Fn::Add:
    term(node.a, exact(Fn::Sub, wide, look(node.b, part)));
    term(node.b, exact(Fn::Sub, wide, look(node.a, part)));
    return;
  case Fn::Sub:
    term(node.a, exact(Fn::Add, wide, look(node.b, part)));
    term(node.b, exact(Fn::Sub, look(node.a, part), wide));
    return;
  case Fn::Mul: {
    if (node.a == node.b) {
      const Interval x = look(node.a, part);
      const double most = after(std::sqrt(std::max(wide.hi, 0.0)), ComputeType::F64);
      const double least = wide.lo > 0 ? before(std::sqrt(wide.lo), ComputeType::F64) : 0.0;
      confine(node.a,
              Interval::number(x.lo > -least ? least : -most, x.hi < least ? -least : most),
              part,
              depth);
      return;
    }
    for (const bool left : {true, false}) {
      Interval other = look(left ? node.b : node.a, part);
      if (!wide.holds(0)) {
        // neither factor is zero
        other.lo = other.lo == 0.0 ? after(0.0, ComputeType::F64) : other.lo;
        other.hi = other.hi == 0.0 ? before(0.0, ComputeType::F64) : other.hi;
      }
      if (other.hasNumber() && !other.holds(0)) {
        other.nan = false;
        confine(left ? node.a : node.b, exact(Fn::Div, wide, other), part, depth);
      }
    }
    return;
  }
  case Fn::Div:
  case Fn::Rcp: {
    const bool reciprocal = node.fn == Fn::Rcp;
    const NodeId divisor = reciprocal ? node.a : node.b;
    const Interval ratio = unrounded(values, type, ulps);
    if (!reciprocal) {
      const Interval by = look(divisor, part);
      if (by.isBounded() && (values.isBounded() || !by.holds(0))) {
        confine(node.a, exact(Fn::Mul, ratio, by), part, depth);
      }
    }
    const Interval dividend = reciprocal ? Interval::of(1.0) : look(node.a, part);
    if (dividend.isBounded() && !ratio.holds(0)) {
      confine(divisor, exact(Fn::Div, dividend, ratio), part, depth);
    }
    return;
  }
  case Fn::Sqrt: {
    const Interval root = unrounded(values, type, ulps);
    const Interval positive = Interval::number(std::max(root.lo, 0.0), std::max(root.hi, 0.0));
    const Interval squared = exact(Fn::Mul, positive, positive);
    confine(node.a, Interval::number(std::max(squared.lo, 0.0), squared.hi), part, depth);
    return;
  }
  case Fn::Pow: {
    const Interval exponent = look(node.b, part);
    if (exponent.isPoint()) {
      const Interval result = unrounded(values, type, arithmetic_.ulpsOf(Fn::Pow, type));
      propagatePower(node.a, exponent.lo, result, part, depth);
    }
    return;
  }
  case Fn::Floor:
    confine(node.a, exact(Fn::Add, values, Interval::number(0.0, 1.0)), part, depth);
    return;
  case Fn::Ceil:
    confine(node.a, exact(Fn::Add, values, Interval::number(-1.0, 0.0)), part, depth);
    return;
  case Fn::Round:
    confine(node.a, exact(Fn::Add, values, Interval::number(-0.5, 0.5)), part, depth);
    return;
  case Fn::Log:
  case Fn::Log2:
  case Fn::Log10:
    confine(node.a, Interval::number(0.0, Inf), part, depth);
    return;
  default:
    return;
  }
}

/// `base` to the power `exponent` is in `power`: how large it is, and its sign as far as that
/// shows.
void Bounds::propagatePower(
    NodeId base, double exponent, const Interval& power, Part& part, int depth) {
  const bool whole = std::floor(exponent) == exponent;
  // where the exponent is not whole, the base may be negative only if it is infinite
  const bool infinite = exponent > 0 ? !power.isBounded() : power.holds(0);
  if (exponent == 0.0 || std::isinf(exponent) || (!whole && infinite)) {
    return;
  }
  const double most = std::max(std::abs(power.lo), std::abs(power.hi));
  const double least = std::max({0.0, power.lo, -power.hi});
  // the roots of these, further out by more than pow() and the rounded inverse may be off
  const double inverse = 1.0 / exponent;
  const auto root = [&](double size, double direction) {
    const double value = std::pow(size, inverse);
    const double slack = 1e-15 * (4.0 + std::abs(std::log(size) * inverse));
    return std::isfinite(slack) ? value * (1.0 + direction * slack) : value;
  };
  const double largest = root(inverse > 0 ? most : least, 1.0);
  const double smallest = root(inverse > 0 ? least : most, -1.0);
  if (std::isnan(largest) || std::isnan(smallest)) {
    return;
  }
  const bool odd = whole && std::fmod(exponent, 2.0) != 0.0;
  const Interval x = look(base, part);
  const bool positive = !whole || x.lo > -smallest || (odd && power.lo > 0);
  const bool negative = x.hi < smallest || (odd && power.hi < 0);
  confine(base,
          Interval::number(positive ? smallest : -largest, negative ? -smallest : largest),
          part,
          depth);
}

// ================================================================== states =====

/// The states in groups that depend on each other, each group after those it depends on (the
/// strongly connected components, by Tarjan's algorithm), and per node the last group it reads.
void Bounds::rankStates() {
  const auto& states = program_.state();
  std::unordered_map<std::int32_t, std::size_t> stateOf;
  for (std::size_t s = 0; s < states.size(); ++s) {
    if (const int channel = arena_.findChannel(states[s].name); channel >= 0) {
      stateOf.emplace(channel, s);
    }
  }
  std::vector<std::vector<std::size_t>> reads(states.size());
  std::vector<std::size_t> seen(arena_.size(), 0);
  std::vector<NodeId> stack;
  for (std::size_t s = 0; s < states.size(); ++s) {
    stack.assign(1, states[s].root);
    while (!stack.empty()) {
      const NodeId id = stack.back();
      stack.pop_back();
      if (std::exchange(seen[static_cast<std::size_t>(id)], s + 1) == s + 1) {
        continue;
      }
      if (arena_[id].kind == Kind::Field) {
        if (const auto found = stateOf.find(arena_[id].ch); found != stateOf.end()) {
          reads[s].push_back(found->second);
        }
        continue;
      }
      arena_.children(id, kids_);
      stack.insert(stack.end(), kids_.begin(), kids_.end());
    }
  }

  constexpr std::size_t Unvisited = std::numeric_limits<std::size_t>::max();
  std::vector<std::size_t> index(states.size(), Unvisited);
  std::vector<std::size_t> low(states.size(), 0);
  std::vector<std::size_t> groupOf(states.size(), Unvisited);
  std::vector<std::size_t> open;
  std::size_t visited = 0;
  struct Visit {
    std::size_t state{0};
    std::size_t next{0};
  };
  std::vector<Visit> visits;
  const auto visit = [&](std::size_t s) {
    index[s] = low[s] = visited++;
    open.push_back(s);
    visits.push_back(Visit{.state = s, .next = 0});
  };
  for (std::size_t s = 0; s < states.size(); ++s) {
    if (index[s] != Unvisited) {
      continue;
    }
    visit(s);
    while (!visits.empty()) {
      const std::size_t from = visits.back().state;
      if (visits.back().next < reads[from].size()) {
        const std::size_t to = reads[from][visits.back().next++];
        if (index[to] == Unvisited) {
          visit(to);
        } else if (groupOf[to] == Unvisited) {
          low[from] = std::min(low[from], index[to]);
        }
        continue;
      }
      visits.pop_back();
      if (!visits.empty()) {
        low[visits.back().state] = std::min(low[visits.back().state], low[from]);
      }
      if (low[from] == index[from]) {
        std::vector<std::size_t> group;
        do {
          group.push_back(open.back());
          groupOf[open.back()] = groups_.size();
          open.pop_back();
        } while (group.back() != from);
        const bool itself =
            std::find(reads[from].begin(), reads[from].end(), from) != reads[from].end();
        cyclic_.push_back(group.size() > 1 || itself ? 1 : 0);
        groups_.push_back(std::move(group));
      }
    }
  }
  changed_.assign(groups_.size(), 0);

  for (const NodeId id : read_) {
    std::int32_t rank = -1;
    if (arena_[id].kind == Kind::Field) {
      if (const auto found = stateOf.find(arena_[id].ch); found != stateOf.end()) {
        rank = static_cast<std::int32_t>(groupOf[found->second]);
      }
    } else {
      arena_.children(id, kids_);
      for (const NodeId kid : kids_) {
        rank = std::max(rank, ranks_[static_cast<std::size_t>(kid)]);
      }
    }
    ranks_[static_cast<std::size_t>(id)] = rank;
  }
}

void Bounds::setState(std::size_t state, const Interval& values) {
  stateValues_[state] = values;
  const int channel = arena_.findChannel(program_.state()[state].name);
  if (channel < 0) {
    return;
  }
  for (const NodeId id : fields_[static_cast<std::size_t>(channel)]) {
    leaves_[static_cast<std::size_t>(id)] = values;
    changed_[static_cast<std::size_t>(ranks_[static_cast<std::size_t>(id)])] = ++clock_;
  }
  root_.branches_.clear();
}

/// The first value of a state, in the type it is kept in.
Interval Bounds::initialOf(std::size_t state) const {
  const StateSpec& spec = program_.state()[state];
  return convert(Interval::of(spec.initial), resolve(spec.type, program_.computeType()));
}

void Bounds::solveStates() {
  for (std::size_t group = 0; group < groups_.size(); ++group) {
    solveGroup(group);
  }
  refineStates();
}

void Bounds::solveGroup(std::size_t group) {
  const auto& states = groups_[group];
  for (const std::size_t s : states) {
    setState(s, initialOf(s));
  }
  std::vector<Interval> next(states.size());
  const auto call = [&] {
    for (std::size_t k = 0; k < states.size(); ++k) {
      next[k] = value(program_.state()[states[k]].root, root_);
    }
  };
  if (cyclic_[group] == 0) {
    call();
    setState(states.front(), hull(initialOf(states.front()), next.front()));
    return;
  }
  for (int round = 0;; ++round) {
    call();
    bool grows = false;
    for (std::size_t k = 0; k < states.size(); ++k) {
      const Interval& now = stateValues_[states[k]];
      Interval both = hull(now, next[k]);
      grows = grows || both != now;
      if (round >= ExactRounds && both.hasNumber()) {
        const ComputeType type = resolve(program_.state()[states[k]].type, program_.computeType());
        both.hi = both.hi == now.hi ? both.hi : widened(both.hi, round - ExactRounds, type);
        both.lo = both.lo == now.lo ? both.lo : -widened(-both.lo, round - ExactRounds, type);
      }
      next[k] = both;
    }
    if (!grows) {
      break;
    }
    for (std::size_t k = 0; k < states.size(); ++k) {
      setState(states[k], next[k]);
    }
  }
  // back from where the widening went too far: what a call makes of values that hold all those the
  // state can take holds them, too
  bool shrinks = true;
  for (int round = 0; shrinks && round < DescendingRounds; ++round) {
    call();
    shrinks = false;
    for (std::size_t k = 0; k < states.size(); ++k) {
      const Interval& now = stateValues_[states[k]];
      next[k] = meet(now, hull(initialOf(states[k]), next[k]));
      shrinks = shrinks || !(next[k].hi - next[k].lo > 0.99 * (now.hi - now.lo));
    }
    for (std::size_t k = 0; k < states.size(); ++k) {
      setState(states[k], next[k]);
    }
  }
}

/// Where an upper end that keeps growing goes on to: the next constant of the program or power of
/// two, in larger steps later, and at last zero or the infinity.
double Bounds::widened(double end, int round, ComputeType type) const {
  if (std::isinf(end)) {
    return end;
  }
  double next = end < 0 ? 0.0 : Inf;
  if (round < FineRounds + CoarseRounds) {
    if (end == 0) {
      return end;
    }
    const int step = round < FineRounds ? 1 : CoarseStep;
    const double exponent = std::log2(std::abs(end)) / step;
    double power = (end > 0 ? std::ceil(exponent) : std::floor(exponent)) * step;
    const auto powerOfTwo = [&] { return end > 0 ? std::exp2(power) : -std::exp2(power); };
    // the logarithm of a number just beyond a power of two is that of the power
    if (powerOfTwo() < end) {
      power += end > 0 ? step : -step;
    }
    next = std::min(next, powerOfTwo());
    if (const auto rung = std::ranges::lower_bound(rungs_, end); rung != rungs_.end()) {
      next = std::min(next, *rung);
    }
  }
  return convert(Interval::number(next, next), type).hi;
}

/// What the checks say of the states: a call where one does not hold is the last one.
void Bounds::refineStates() {
  if (program_.checks().empty()) {
    return;
  }
  for (int round = 0; round < CheckedRounds; ++round) {
    Part* passed = &root_;
    for (const CheckSpec& check : program_.checks()) {
      passed = &where(check.root, true, *passed);
    }
    std::vector<Interval> next;
    bool shrinks = false;
    for (std::size_t s = 0; s < stateValues_.size(); ++s) {
      next.push_back(
          meet(stateValues_[s], hull(initialOf(s), value(program_.state()[s].root, *passed))));
      shrinks = shrinks || next.back() != stateValues_[s];
    }
    if (!shrinks) {
      return;
    }
    for (std::size_t s = 0; s < next.size(); ++s) {
      setState(s, next[s]);
    }
  }
}

// ================================================================= program =====

Bounds::Bounds(const Program& program, const Domain& domain, std::size_t stateBudget)
    : program_(program), arena_(program.arena()), arithmetic_(domain.arithmetic),
      arrays_(domain.grid), grids_(program.grids().size()), read_(nodesRead(program)),
      types_(arena_.size(), program.computeType()), truths_(arena_.size(), 0),
      leaves_(arena_.size()), fields_(arena_.channelCount()), coarse_(arena_.size()),
      bound_(arena_.size()), rootValues_(arena_.size()), rootStamps_(arena_.size(), 0),
      stateValues_(program.state().size()), ranks_(arena_.size(), -1) {
  for (const NodeId id : read_) {
    const auto at = static_cast<std::size_t>(id);
    const Node& node = arena_[id];
    const ComputeType type = resolve(node.type, program.computeType());
    types_[at] = type;
    const bool number = type == ComputeType::F32 || type == ComputeType::F64;
    if (node.kind == Kind::Const && number) {
      leaves_[at] = convert(Interval::of(node.value), type);
      truths_[at] = node.value == 0.0 || node.value == 1.0 ? 1 : 0;
      if (std::isfinite(node.value)) {
        rungs_.push_back(leaves_[at].hi);
        rungs_.push_back(-leaves_[at].hi);
      }
    } else if (node.kind == Kind::Field && number) {
      fields_[static_cast<std::size_t>(node.ch)].push_back(id);
      const auto known = domain.inputs.find(arena_.channelName(node.ch));
      if (known != domain.inputs.end() && !known->second.empty()) {
        std::vector<Interval> pieces;
        leaves_[at] = Interval::none();
        for (const Interval& piece : known->second) {
          pieces.push_back(convert(piece, type));
          leaves_[at] = hull(leaves_[at], pieces.back());
        }
        if (pieces.size() > 1) {
          pieces_.emplace(id, std::move(pieces));
        }
      }
    } else if (node.kind == Kind::PW) {
      const auto truth = [&](NodeId kid) { return truths_[static_cast<std::size_t>(kid)] != 0; };
      switch (node.fn) {
      case Fn::Lt:
      case Fn::Le:
      case Fn::Eq:
      case Fn::And:
      case Fn::Or:
        truths_[at] = 1;
        break;
      case Fn::Select:
        truths_[at] = truth(node.b) && truth(node.c) ? 1 : 0;
        break;
      default:
        break;
      }
    }
  }
  for (const StateSpec& state : program.state()) {
    // a state that the domain names is an input to it, and nothing is known of it yet
    if (const int channel = arena_.findChannel(state.name); channel >= 0) {
      for (const NodeId id : fields_[static_cast<std::size_t>(channel)]) {
        leaves_[static_cast<std::size_t>(id)] = Interval::any();
        pieces_.erase(id);
      }
    }
  }
  std::ranges::sort(rungs_);

  onePass();
  if (program.state().empty() || domain.statesFromElsewhere) {
    return;
  }
  rankStates();
  allow(stateBudget);
  solveStates();
  if (exhausted()) {
    forget();
  }
  budget_ = std::numeric_limits<std::size_t>::max();
  onePass();
}

} // namespace seissol::expr
