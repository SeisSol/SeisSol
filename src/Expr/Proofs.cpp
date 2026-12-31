// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Proofs.h"

#include "Common/FromChars.h"
#include "Common/NumberText.h"
#include "Expr/Bounds.h"
#include "Expr/Interp.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/SubnormalNumbers.h"
#include "Expr/Types.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

constexpr double Inf = Interval::Infinity;

/// How many cases may lie in each other.
constexpr int MaxCases = 400;
/// And in how many of them points are tried: where one is open, no case that holds it can be
/// proven.
constexpr int MaxDepthOfPoints = 8;
/// How many inputs vary at the corners of the domain that are tried.
constexpr std::size_t MaxCornerInputs = 4;

std::string numberText(double value) {
  if (std::isnan(value)) {
    return "NaN";
  }
  if (std::isinf(value)) {
    return value < 0 ? "-inf" : "inf";
  }
  // the shortest that reads back as the value, whole numbers without an exponent
  const bool whole = std::abs(value) < 1e15 && value == std::trunc(value);
  return whole ? roundedText(value, 15) : shortestText(value);
}

/// Writes the expression of a node, down to a depth.
class ExpressionPrinter {
  public:
  explicit ExpressionPrinter(const Program& program) : program_(program), arena_(program.arena()) {}

  [[nodiscard]] std::string text(NodeId id, int depth) const { return print(id, depth).first; }

  private:
  /// How tightly an expression binds.
  enum class Binding : std::uint8_t {
    Choice,
    Or,
    And,
    Not,
    Compare,
    Sum,
    Product,
    Sign,
    Power,
    Atom
  };
  using Printed = std::pair<std::string, Binding>;

  [[nodiscard]] std::string
      operand(NodeId id, int depth, Binding least, bool alsoEqual = true) const {
    const auto [text, binding] = print(id, depth);
    return binding > least || (alsoEqual && binding == least) ? text : "(" + text + ")";
  }

  [[nodiscard]] bool isNumber(NodeId id, double value) const {
    return arena_[id].kind == Kind::Const && arena_[id].value == value;
  }

  /// Whether a node is a condition, as far as it shows.
  [[nodiscard]] bool isCondition(NodeId id, int depth) const {
    const Node& node = arena_[id];
    if (node.kind != Kind::PW || depth < 0) {
      return false;
    }
    switch (node.fn) {
    case Fn::Lt:
    case Fn::Le:
    case Fn::Eq:
    case Fn::And:
    case Fn::Or:
      return true;
    case Fn::Select:
      return (isCondition(node.b, depth - 1) || isNumber(node.b, 1) || isNumber(node.b, 0)) &&
             (isCondition(node.c, depth - 1) || isNumber(node.c, 1) || isNumber(node.c, 0));
    default:
      return false;
    }
  }

  [[nodiscard]] Printed
      call(const std::string& name, const std::vector<NodeId>& args, int depth) const {
    std::string text = name + "(";
    for (std::size_t k = 0; k < args.size(); ++k) {
      text += (k == 0 ? "" : ", ") + print(args[k], depth).first;
    }
    return {text + ")", Binding::Atom};
  }

  [[nodiscard]] Printed
      infix(const Node& node, const std::string& sign, Binding binding, int depth) const {
    // what follows a minus or a slash binds more tightly
    const bool associates = node.fn == Fn::Add || node.fn == Fn::Mul || binding < Binding::Compare;
    return {operand(node.a, depth, binding, binding != Binding::Compare) + " " + sign + " " +
                operand(node.b, depth, binding, associates),
            binding};
  }

  [[nodiscard]] Printed print(NodeId id, int depth) const {
    const Node& node = arena_[id];
    if (node.kind == Kind::Const) {
      return {numberText(node.value), node.value < 0 ? Binding::Sign : Binding::Atom};
    }
    if (node.kind == Kind::Field) {
      return {arena_.channelName(node.ch), Binding::Atom};
    }
    if (depth <= 0) {
      return {"...", Binding::Atom};
    }
    const int below = depth - 1;
    switch (node.kind) {
    case Kind::Cast:
      return call(name(node.type), {node.a}, below);
    case Kind::Percentile: {
      std::vector<NodeId> args(1, node.a);
      args.insert(args.end(), arena_.args(node), arena_.args(node) + node.argCount);
      return call("percentile", args, below);
    }
    case Kind::Lookup: {
      const auto& grid = program_.grids()[static_cast<std::size_t>(node.grid)];
      const auto component = static_cast<std::size_t>(node.comp);
      const std::string field = component < grid.componentNames.size()
                                    ? grid.componentNames[component]
                                    : std::to_string(node.comp);
      // as the program names it; a program of an easi model has only its file
      return call((grid.name.empty() ? grid.path : grid.name) + "." + field,
                  std::vector<NodeId>(arena_.args(node), arena_.args(node) + node.argCount),
                  below);
    }
    case Kind::Contract:
      return {program_.blocks()[static_cast<std::size_t>(node.block)].name, Binding::Atom};
    case Kind::PW:
      break;
    default:
      return {"...", Binding::Atom};
    }
    switch (node.fn) {
    case Fn::Neg:
      return {"-" + operand(node.a, below, Binding::Sign, false), Binding::Sign};
    case Fn::Add:
      return infix(node, "+", Binding::Sum, below);
    case Fn::Sub:
      return infix(node, "-", Binding::Sum, below);
    case Fn::Mul:
      return infix(node, "*", Binding::Product, below);
    case Fn::Div:
      return infix(node, "/", Binding::Product, below);
    case Fn::Pow:
      return {operand(node.a, below, Binding::Power, false) + "**" +
                  operand(node.b, below, Binding::Power),
              Binding::Power};
    case Fn::Lt:
      return infix(node, "<", Binding::Compare, below);
    case Fn::Le:
      return infix(node, "<=", Binding::Compare, below);
    case Fn::Eq:
      if (isNumber(node.b, 0) && isCondition(node.a, below)) {
        return {"not " + operand(node.a, below, Binding::Not), Binding::Not};
      }
      return infix(node, "==", Binding::Compare, below);
    case Fn::And:
      return infix(node, "and", Binding::And, below);
    case Fn::Or:
      return infix(node, "or", Binding::Or, below);
    case Fn::Select:
      if (isNumber(node.c, 0) && isCondition(node.b, below)) {
        return {operand(node.a, below, Binding::And) + " and " +
                    operand(node.b, below, Binding::And),
                Binding::And};
      }
      if (isNumber(node.b, 1) && isCondition(node.c, below)) {
        return {operand(node.a, below, Binding::Or) + " or " + operand(node.c, below, Binding::Or),
                Binding::Or};
      }
      return {"if " + operand(node.a, below, Binding::Choice, false) + " then " +
                  operand(node.b, below, Binding::Choice, false) + " else " +
                  operand(node.c, below, Binding::Choice),
              Binding::Choice};
    default: {
      std::vector<NodeId> args;
      arena_.children(id, args);
      return call(name(node.fn), args, below);
    }
    }
  }

  const Program& program_;
  const Arena& arena_;
};

/// A value that two cases tell apart: it is no greater than `at` in the first, and greater in the
/// second.
struct Cut {
  NodeId node{NoNode};
  double at{0.0};
};

class Prover {
  public:
  Prover(const Program& program, const Domain& domain, const ProofOptions& options)
      : program_(program), typed_(typed(program, &origins_)), arena_(typed_.arena()),
        domain_(domain), bounds_(typed_, domain, options.stateBudget), options_(options),
        computed_(arena_.size()), seen_(arena_.size(), 0), uses_(arena_.size(), 0) {}

  [[nodiscard]] Proofs run() {
    Proofs proofs;
    for (std::size_t c = 0; c < typed_.checks().size(); ++c) {
      proofs.checks.push_back(proofOf(c));
    }
    for (const NodeId root : typed_.roots()) {
      bounds_.allow(options_.checkBudget);
      proofs.outputs.push_back(rangeOf(root, passed(typed_.checks().size())));
    }
    for (std::size_t s = 0; s < typed_.state().size(); ++s) {
      proofs.states.push_back(bounds_.stateValues(s));
    }
    proofs.operations = bounds_.spent();
    return proofs;
  }

  private:
  using Point = std::vector<std::pair<std::string, double>>;

  /// The points that pass the checks before `check`.
  [[nodiscard]] Bounds::Part& passed(std::size_t check) {
    Bounds::Part* part = &bounds_.everywhere();
    for (std::size_t c = 0; c < check; ++c) {
      part = &bounds_.where(typed_.checks()[c].root, true, *part);
    }
    return *part;
  }

  /// Whether a condition holds at all points it was looked at; none where that is open.
  [[nodiscard]] static std::optional<bool> truthIn(const Interval& condition) {
    return condition.isNone() ? std::optional<bool>(true) : truthOf(condition);
  }

  [[nodiscard]] Proof proofOf(std::size_t check) {
    bounds_.allow(options_.checkBudget);
    check_ = check;
    const NodeId root = typed_.checks()[check].root;
    Bounds::Part& part = passed(check);
    start_ = &part;
    Proof proof;
    const auto truth = truthIn(bounds_.value(root, part));
    if (truth == true) {
      proof.verdict = Verdict::Proven;
      return proof;
    }
    findInputs(root, part);
    left_ = Proof{};
    if (truth == false) {
      static_cast<void>(tryPoints(root, part));
      left_.everywhere = true;
    } else if (holds(root, part, 0)) {
      proof.verdict = Verdict::Proven;
      return proof;
    } else if (left_.verdict == Verdict::Open) {
      // a new budget may have made the parts anew
      bounds_.allow(options_.checkBudget / 4);
      start_ = &passed(check);
      tryMorePoints(root, *start_);
    }
    if (left_.everywhere) {
      left_.verdict = Verdict::Fails;
      left_.reason.clear();
    }
    if (left_.verdict != Verdict::Proven) {
      unproven_.push_back(root);
    }
    return left_;
  }

  // ---------------------------------------------------------------- points

  /// The inputs the condition `root` depends on, of which something is known: their nodes, one per
  /// input; and the checks before it that a case of `part`, the points that pass them, may still
  /// fail.
  void findInputs(NodeId root, Bounds::Part& part) {
    inputs_.clear();
    reached_ = nodesOf({root});
    std::set<std::int32_t> channels;
    for (const NodeId id : reached_) {
      const Node& node = arena_[id];
      if (node.kind == Kind::Field && channels.insert(node.ch).second &&
          domain_.inputs.contains(arena_.channelName(node.ch))) {
        inputs_.push_back(id);
      }
    }
    guards_.clear();
    for (const NodeId before : unproven_) {
      // whether it holds wherever the inputs it reads have values that they have in `part`
      std::vector<std::pair<NodeId, Interval>> ranges;
      bool shared = false;
      for (const NodeId id : nodesOf({before})) {
        if (arena_[id].kind == Kind::Field) {
          ranges.emplace_back(id, bounds_.value(id, part));
          shared = shared || channels.contains(arena_[id].ch);
        }
      }
      if (shared &&
          truthIn(bounds_.value(before, *bounds_.within(ranges, bounds_.everywhere()))) != true) {
        guards_.push_back(before);
      }
    }
    if (!guards_.empty()) {
      auto roots = guards_;
      roots.push_back(root);
      reached_ = nodesOf(std::move(roots));
    }
  }

  /// The nodes that `roots` are computed of, and these themselves, in ascending order.
  [[nodiscard]] std::vector<NodeId> nodesOf(std::vector<NodeId> roots) {
    ++epoch_;
    std::vector<NodeId> nodes;
    std::vector<NodeId> kids;
    while (!roots.empty()) {
      const NodeId id = roots.back();
      roots.pop_back();
      if (std::exchange(seen_[static_cast<std::size_t>(id)], epoch_) == epoch_) {
        continue;
      }
      nodes.push_back(id);
      arena_.children(id, kids);
      roots.insert(roots.end(), kids.begin(), kids.end());
    }
    std::ranges::sort(nodes);
    return nodes;
  }

  /// Whether no point of `part` passes the checks before: `group == 1 or group == 2`, say, bounds
  /// the groups of all points together to 1 to 3, and in the case of group 3, it fails.
  [[nodiscard]] bool barred(Bounds::Part& part) {
    return std::ranges::any_of(guards_, [&](NodeId guard) {
      const Interval condition = bounds_.value(guard, part);
      return condition.isNone() || truthOf(condition) == false;
    });
  }

  /// `value`, a value of `input` in `range`, with no more than `digits` digits, as the numbers a
  /// model is written with, if that is in the range, too.
  [[nodiscard]] double
      shortened(double value, int digits, const Interval& range, NodeId input) const {
    const std::string text = roundedText(value, digits);
    double read = value;
    fromChars(text.data(), text.data() + text.size(), read);
    const double number = convert(Interval::of(read), bounds_.typeOf(input)).lo;
    return range.holds(number) ? number : value;
  }

  /// The values of an input in `part` that are tried: one in the middle, the first and the last,
  /// but for the last digits, which a bound may have of a rounding.
  [[nodiscard]] std::array<double, 3> triedValues(NodeId input, Bounds::Part& part) {
    const int digits = bounds_.typeOf(input) == ComputeType::F32 ? 6 : 12;
    const Interval values = bounds_.value(input, part);
    return {valueAt(input, values, 0.5, digits),
            shortened(values.lo, digits, values, input),
            shortened(values.hi, digits, values, input)};
  }

  /// Whether `root` holds at some points of `part`: at its middle and on its boundary, and at those
  /// of what is left of it where the condition is to fail. Not where it fails at one of them, and
  /// none where it is open at one. What was found is in left_.
  [[nodiscard]] std::optional<bool> tryPoints(NodeId root, Bounds::Part& part) {
    const auto tried = tryPointsOf(part, root, part);
    Bounds::Part& failing = bounds_.where(root, false, part);
    if (tried == false || failing.empty()) {
      return tried;
    }
    const Proof first = left_;
    const auto more = tryPointsOf(failing, root, part);
    if (more != false) {
      left_ = tried == true ? left_ : first;
    }
    return more == false || tried == true ? more : tried;
  }

  /// The same for the points in the middle and on the boundary of `from`, a part of `part`.
  [[nodiscard]] std::optional<bool>
      tryPointsOf(Bounds::Part& from, NodeId root, Bounds::Part& part) {
    const std::size_t count = inputs_.size();
    std::vector<std::array<double, 3>> values;
    values.reserve(inputs_.size());
    for (const NodeId input : inputs_) {
      values.push_back(triedValues(input, from));
    }
    // which value of each input: all in the middle, all first, all last; then one input first or
    // last, the others in the middle; then the other corners
    std::vector<std::vector<std::size_t>> tried;
    for (const std::size_t which : {0, 1, 2}) {
      tried.emplace_back(count, which);
    }
    for (std::size_t k = 0; k < count && count > 1; ++k) {
      for (const std::size_t which : {1, 2}) {
        tried.emplace_back(count, 0);
        tried.back()[k] = which;
      }
    }
    if (count > 1) {
      const std::size_t bits = std::min(count, MaxCornerInputs);
      for (std::size_t corner = 1; corner + 1 < (std::size_t{1} << bits); ++corner) {
        tried.emplace_back(count, 0);
        for (std::size_t k = 0; k < count; ++k) {
          tried.back()[k] = ((corner >> (k % bits)) & 1U) != 0 ? 2 : 1;
        }
      }
    }

    std::optional<bool> result = true;
    std::vector<double> point(count);
    for (const auto& which : tried) {
      for (std::size_t k = 0; k < count; ++k) {
        point[k] = values[k][which[k]];
      }
      const auto truth = tryPoint(point, root, part, result.has_value());
      if (truth == false) {
        return false;
      }
      result = truth.has_value() ? result : std::nullopt;
      if (count == 0) {
        break;
      }
    }
    return result;
  }

  /// Computes the condition and the checks before it as they are written, where the inputs have the
  /// values `values`: into computed_, without a value for what depends on more than these. An
  /// interval does not know the sign of a zero, and so not that of what is divided by it.
  void computeAt(const std::vector<double>& values) {
    for (const NodeId id : reached_) {
      auto& value = computed_[static_cast<std::size_t>(id)];
      value.reset();
      const Node& node = arena_[id];
      const bool single = bounds_.typeOf(id) == ComputeType::F32;
      const auto rounded = [&](double x) {
        return single ? static_cast<double>(static_cast<float>(x)) : x;
      };
      const auto of = [&](NodeId kid) { return computed_[static_cast<std::size_t>(kid)]; };
      if (node.kind == Kind::Const) {
        value = rounded(node.value);
      } else if (node.kind == Kind::Field) {
        for (std::size_t k = 0; k < values.size(); ++k) {
          if (arena_[inputs_[k]].ch == node.ch) {
            value = rounded(values[k]);
          }
        }
      } else if (node.kind == Kind::Cast && of(node.a).has_value()) {
        value = rounded(of(node.a).value());
      } else if (node.kind == Kind::PW && node.fn == Fn::Select) {
        if (const auto condition = of(node.a)) {
          value = of(*condition != 0 ? node.b : node.c);
        }
      } else if (node.kind == Kind::PW) {
        const std::array<NodeId, 3> kids{node.a, node.b, node.c};
        std::array<double, 3> args{};
        std::array<float, 3> singles{};
        bool known = true;
        for (std::size_t k = 0; std::cmp_less(k, arity(node.fn)); ++k) {
          known = known && of(kids[k]).has_value();
          args[k] = of(kids[k]).value_or(0.0);
          singles[k] = static_cast<float>(args[k]);
        }
        if (known) {
          value = single ? static_cast<double>(applyPw<float>(node.fn, singles.data()))
                         : applyPw<double>(node.fn, args.data());
        }
      }
    }
  }

  /// Whether `root` holds at the point of `part` where the inputs have the values `values`, or
  /// there is no such point. Where it fails, whatever the values of which nothing is known, the
  /// point is kept in left_, and where it is open, what stands in the way, if `explain`.
  [[nodiscard]] std::optional<bool>
      tryPoint(const std::vector<double>& values, NodeId root, Bounds::Part& part, bool explain) {
    std::vector<std::pair<NodeId, Interval>> at;
    at.reserve(values.size());
    for (std::size_t k = 0; k < values.size(); ++k) {
      at.emplace_back(inputs_[k], Interval::of(values[k]));
    }
    const auto inside = bounds_.within(at, part);
    if (inside->empty() || truthIn(bounds_.value(root, *inside)) == true || barred(*inside)) {
      return true;
    }
    // a case may say something of the other values, too
    const auto alone = &part == start_ ? nullptr : bounds_.within(at, *start_);
    Bounds::Part& point = alone == nullptr ? *inside : *alone;
    computeAt(values);
    const auto isZero = [&](NodeId id) { return computed_[static_cast<std::size_t>(id)] == 0.0; };
    if ((truthIn(bounds_.value(root, point)) == false || isZero(root)) &&
        std::ranges::none_of(guards_, isZero)) {
      left_ = Proof{};
      left_.verdict = Verdict::Fails;
      for (std::size_t k = 0; k < values.size(); ++k) {
        left_.point.emplace_back(nameOf(inputs_[k]), values[k]);
      }
      return false;
    }
    if (explain) {
      left_.reason = reasonAt(root, point);
    }
    return std::nullopt;
  }

  /// Looks for a point where `root` fails around `part`, a case too small for more of them: where
  /// a condition begins to fail, the last cases in which it holds are not proven either.
  void tryAround(NodeId root, Bounds::Part& part) {
    constexpr int Distances = 8;
    std::vector<double> middle;
    std::vector<Interval> ranges;
    for (const NodeId input : inputs_) {
      ranges.push_back(bounds_.value(input, part));
      middle.push_back(triedValues(input, part).front());
    }
    for (std::size_t k = 0; k < middle.size(); ++k) {
      if (!ranges[k].isBounded() || ranges[k].isPoint()) {
        continue;
      }
      double distance = ranges[k].hi - ranges[k].lo;
      for (int step = 0; step < Distances; ++step, distance *= 10) {
        for (const double at : {ranges[k].lo - distance, ranges[k].hi + distance}) {
          std::vector<double> point = middle;
          point[k] = fitted(Interval::number(-Inf, at), bounds_.typeOf(inputs_[k])).hi;
          if (tryPoint(point, root, *start_, false) == false) {
            return;
          }
        }
      }
    }
  }

  /// Looks for a point of `part` where `root` fails among a number of them, spread over it.
  void tryMorePoints(NodeId root, Bounds::Part& part) {
    constexpr std::size_t Points = 64;
    static constexpr std::array<double, 8> Primes{2, 3, 5, 7, 11, 13, 17, 19};
    std::vector<Interval> ranges;
    ranges.reserve(inputs_.size());
    for (const NodeId input : inputs_) {
      ranges.push_back(bounds_.value(input, part));
    }
    std::vector<double> point(inputs_.size());
    for (std::size_t p = 1; p <= Points && !point.empty() && !bounds_.exhausted(); ++p) {
      for (std::size_t k = 0; k < point.size(); ++k) {
        // the multiples of an irrational number, without their whole parts, fill the unit interval
        const std::size_t turn = k / Primes.size();
        const double step =
            std::sqrt(Primes[k % Primes.size()]) * (1.0 + 0.1 * static_cast<double>(turn));
        const double fraction = std::fmod(static_cast<double>(p) * step, 1.0);
        point[k] = valueAt(inputs_[k], ranges[k], fraction, 3);
      }
      if (tryPoint(point, root, part, false) == false) {
        return;
      }
    }
  }

  /// The value of an input at `fraction` of the way through its values `range`, with no more than
  /// `digits` digits.
  [[nodiscard]] double
      valueAt(NodeId input, const Interval& range, double fraction, int digits) const {
    if (const auto& pieces = bounds_.piecesOf(input); !pieces.empty()) {
      std::vector<double> inside;
      for (const Interval& piece : pieces) {
        if (range.holds(piece.lo)) {
          inside.push_back(piece.lo);
        }
      }
      const auto which = static_cast<std::size_t>(fraction * static_cast<double>(inside.size()));
      return inside.empty() ? range.lo : inside[std::min(which, inside.size() - 1)];
    }
    const double odds = fraction / (1.0 - fraction);
    double value = std::log(odds);
    if (range.isBounded()) {
      value = (1.0 - fraction) * range.lo + fraction * range.hi;
    } else if (range.lo > -Inf) {
      value = range.lo + odds * (1.0 + std::abs(range.lo));
    } else if (range.hi < Inf) {
      value = range.hi - odds * (1.0 + std::abs(range.hi));
    }
    const Interval below = fitted(Interval::number(range.lo, value), bounds_.typeOf(input));
    return below.hasNumber() ? shortened(std::min(below.hi, range.hi), digits, range, input)
                             : range.lo;
  }

  // ----------------------------------------------------------------- cases

  /// Whether `root` holds at every point of `part`, as far as it is found. What was found where it
  /// does not is in left_.
  [[nodiscard]] bool holds(NodeId root, Bounds::Part& part, int depth) {
    const auto truth = truthIn(bounds_.value(root, part));
    if (truth == true) {
      return true;
    }
    // or what it takes for the condition to fail leaves no point that passes the checks before
    Bounds::Part& failing = bounds_.where(root, false, part);
    if (failing.empty() || barred(failing)) {
      return true;
    }
    if (depth <= MaxDepthOfPoints && tryPoints(root, part) != true) {
      return false;
    }
    std::optional<Cut> cut;
    if (!truth.has_value() && depth < MaxCases && !bounds_.exhausted()) {
      cut = chooseCut(root, part);
    }
    if (!cut.has_value()) {
      // a place where it may not hold: its points, those around it, or what stands in the way
      if (depth <= MaxDepthOfPoints || tryPoints(root, part) == true) {
        left_.reason = reasonAt(root, part);
        tryAround(root, part);
      }
      return false;
    }
    for (const auto& half : halvesOf(*cut, part)) {
      if (!half->empty() && !holds(root, *half, depth + 1)) {
        return false;
      }
    }
    return true;
  }

  /// The two cases of `cut` in `part`; a NaN is in the first.
  [[nodiscard]] std::array<std::unique_ptr<Bounds::Part>, 2> halvesOf(const Cut& cut,
                                                                      Bounds::Part& part) {
    const bool nan = bounds_.value(cut.node, part).nan;
    const double beyond = after(cut.at, bounds_.typeOf(cut.node));
    return {bounds_.within({{cut.node, Interval{.lo = -Inf, .hi = cut.at, .nan = nan}}}, part),
            bounds_.within({{cut.node, Interval::number(beyond, Inf)}}, part)};
  }

  /// The comparisons that have to come out one way where `root` holds, as those of `a and b`: that
  /// they do is what a proof is to show, and no case to tell apart.
  template <typename ValuesOf>
  [[nodiscard]] std::set<NodeId> goalsOf(NodeId root, const ValuesOf& valuesOf) const {
    std::set<NodeId> goals;
    std::set<std::pair<NodeId, bool>> found;
    std::vector<std::pair<NodeId, bool>> stack;
    const auto want = [&](NodeId id, bool holds) {
      if (bounds_.isTruth(id) && found.emplace(id, holds).second) {
        stack.emplace_back(id, holds);
      }
    };
    want(root, true);
    while (!stack.empty()) {
      const auto [id, holds] = stack.back();
      stack.pop_back();
      const Node& node = arena_[id];
      if (node.kind != Kind::PW) {
        continue;
      }
      switch (node.fn) {
      case Fn::And:
      case Fn::Or:
        if (holds == (node.fn == Fn::And)) {
          want(node.a, holds);
          want(node.b, holds);
        }
        break;
      case Fn::Select:
        // the operand that is never as it has to be is not to be taken
        for (const bool side : {true, false}) {
          if (truthOf(valuesOf(side ? node.b : node.c)) == !holds) {
            want(node.a, !side);
          }
        }
        want(node.b, holds);
        want(node.c, holds);
        break;
      default:
        goals.insert(id);
        // `c == 0` is how a condition is negated
        for (const bool left : {true, false}) {
          const Node& zero = arena_[left ? node.a : node.b];
          if (node.fn == Fn::Eq && zero.kind == Kind::Const && zero.value == 0.0) {
            want(left ? node.b : node.a, !holds);
          }
        }
        break;
      }
    }
    return goals;
  }

  /// Where to tell cases apart: at a constant that a comparison still open has, at a knot of a
  /// table, between the pieces of an input, or in the middle of the widest value that is used more
  /// than once. None where nothing is left to tell apart.
  [[nodiscard]] std::optional<Cut> chooseCut(NodeId root, Bounds::Part& part) {
    const Bounds::Stay stay(bounds_, part);
    const auto valuesOf = [&](NodeId id) { return bounds_.value(id, part); };
    ++epoch_;
    std::vector<NodeId> live;
    if (const auto cut = cutIn({root}, goalsOf(root, valuesOf), part, live)) {
      return cut;
    }
    // and where the checks before tell points apart; a value may be used by them and by `root`
    std::vector<NodeId> before;
    const auto cut = cutIn(guards_, {}, part, before);
    return cut.has_value() ? cut : widest(live, valuesOf);
  }

  /// A constant that a comparison in `roots` still open in `part` has, but for `goals`, or a knot
  /// of a table. `live` gets the nodes that `roots` are computed of in `part`, without those that
  /// were seen since the epoch began.
  [[nodiscard]] std::optional<Cut> cutIn(std::vector<NodeId> roots,
                                         const std::set<NodeId>& goals,
                                         Bounds::Part& part,
                                         std::vector<NodeId>& live) {
    const auto valuesOf = [&](NodeId id) { return bounds_.value(id, part); };
    std::vector<NodeId> stack = std::move(roots);
    std::vector<NodeId> kids;
    NodeId compared = NoNode;
    std::vector<double> constants;
    std::optional<Cut> atKnot;
    while (!stack.empty()) {
      const NodeId id = stack.back();
      stack.pop_back();
      const auto at = static_cast<std::size_t>(id);
      if (std::exchange(seen_[at], epoch_) == epoch_) {
        ++uses_[at];
        continue;
      }
      uses_[at] = 1;
      live.push_back(id);
      const Node& node = arena_[id];
      if (node.kind == Kind::PW && node.fn == Fn::Select) {
        if (const auto taken = truthOf(valuesOf(node.a))) {
          stack.push_back(*taken ? node.b : node.c);
          continue;
        }
      } else if (bounds_.isTruth(id)) {
        if (truthOf(valuesOf(id)).has_value()) {
          continue;
        }
        if (!goals.contains(id)) {
          compare(node, valuesOf, compared, constants);
        }
      } else if (node.kind == Kind::Lookup && !atKnot.has_value()) {
        for (std::int32_t d = 0; d < node.argCount && !atKnot.has_value(); ++d) {
          const NodeId coordinate = arena_.args(node)[d];
          const auto knot =
              bounds_.grid(node.grid).knotInside(static_cast<std::size_t>(d), valuesOf(coordinate));
          if (knot.has_value()) {
            atKnot = cutAt(coordinate, *knot, valuesOf(coordinate));
          }
        }
      }
      // the condition of a select first, the outermost before those inside
      arena_.children(id, kids);
      stack.insert(stack.end(), kids.rbegin(), kids.rend());
    }
    if (!constants.empty()) {
      std::ranges::sort(constants);
      constants.erase(std::ranges::unique(constants).begin(), constants.end());
      return Cut{.node = compared, .at = constants[constants.size() / 2]};
    }
    return atKnot;
  }

  /// `at`, as the last value of the lower case of `node`, if there are values on both sides.
  [[nodiscard]] std::optional<Cut> cutAt(NodeId node, double at, const Interval& values) const {
    const Interval below = fitted(Interval::number(-Inf, at), bounds_.typeOf(node));
    if (values.lo <= below.hi && below.hi < values.hi) {
      return Cut{.node = node, .at = below.hi};
    }
    return std::nullopt;
  }

  /// The constants a comparison has with a value: with the first value found, all of them.
  template <typename ValuesOf>
  void compare(const Node& node,
               const ValuesOf& valuesOf,
               NodeId& compared,
               std::vector<double>& constants) {
    if (node.kind != Kind::PW || (node.fn != Fn::Lt && node.fn != Fn::Le && node.fn != Fn::Eq)) {
      return;
    }
    for (const bool left : {true, false}) {
      const NodeId constant = left ? node.b : node.a;
      const NodeId value = left ? node.a : node.b;
      if (arena_[constant].kind != Kind::Const || arena_[value].kind == Kind::Const ||
          bounds_.isTruth(value) || (compared != NoNode && compared != value)) {
        continue;
      }
      const ComputeType type = bounds_.typeOf(value);
      const double at = valuesOf(constant).lo;
      // the last value on one side of the comparison: `x < 3` ends before 3, `x <= 3` at it
      const bool with = node.fn == Fn::Eq || (node.fn == Fn::Le) == left;
      const bool without = node.fn == Fn::Eq || (node.fn == Fn::Lt) == left;
      const Interval values = valuesOf(value);
      for (const auto& [wanted, last] :
           {std::pair{with, at}, std::pair{without, before(at, type)}}) {
        if (!wanted) {
          continue;
        }
        if (const auto cut = cutAt(value, last, values)) {
          compared = value;
          constants.push_back(cut->at);
        }
      }
    }
  }

  /// The middle of the value that is the widest in relation to its size in all of the domain.
  template <typename ValuesOf>
  [[nodiscard]] std::optional<Cut> widest(std::vector<NodeId>& live, const ValuesOf& valuesOf) {
    const auto sizeOf = [](const Interval& values) {
      return std::max(std::abs(values.lo), std::abs(values.hi));
    };
    std::ranges::sort(live);
    std::optional<Cut> chosen;
    double best = 0.0;
    for (const NodeId id : live) {
      const Kind kind = arena_[id].kind;
      if (kind == Kind::Const || bounds_.isTruth(id)) {
        continue;
      }
      const Interval values = valuesOf(id);
      if (!values.hasNumber() || values.lo == values.hi) {
        continue;
      }
      if (const auto& pieces = bounds_.piecesOf(id); !pieces.empty()) {
        std::vector<double> ends;
        for (const Interval& piece : pieces) {
          if (piece.hi >= values.lo && piece.hi < values.hi) {
            ends.push_back(piece.hi);
          }
        }
        if (!ends.empty()) {
          return Cut{.node = id, .at = ends[ends.size() / 2]};
        }
      }
      if (uses_[static_cast<std::size_t>(id)] < 2 || !values.isBounded()) {
        continue;
      }
      const bool single = bounds_.typeOf(id) == ComputeType::F32;
      const Interval everywhere = bounds_.value(id, *start_);
      const double width =
          (values.hi - values.lo) / sizeOf(everywhere.isBounded() ? everywhere : values);
      if (width <= (single ? 1e-6 : 1e-10) || width <= 1.5 * best) {
        continue;
      }
      // over several powers of two, the middle one
      double middle = 0.5 * values.lo + 0.5 * values.hi;
      if (values.lo > 0 && values.hi > 4 * values.lo) {
        middle = std::sqrt(values.lo) * std::sqrt(values.hi);
      } else if (values.hi < 0 && values.lo < 4 * values.hi) {
        middle = -std::sqrt(-values.lo) * std::sqrt(-values.hi);
      }
      if (const auto cut = cutAt(id, middle, values)) {
        chosen = cut;
        best = width;
      }
    }
    return chosen;
  }

  /// The values of `root` in `part`: of the case that has an end of them, or a NaN, two cases, and
  /// so on, one end after the other.
  [[nodiscard]] Interval rangeOf(NodeId root, Bounds::Part& part) {
    struct Case {
      std::unique_ptr<Bounds::Part> made;
      Interval values;
      bool whole{true};
    };
    // each after the one it lies in, and gone before it
    std::vector<Case> cases;
    const auto partOf = [&](std::size_t k) -> Bounds::Part& {
      return cases[k].made == nullptr ? part : *cases[k].made;
    };
    cases.push_back(Case{.made = nullptr, .values = bounds_.value(root, part)});
    Interval range = cases.front().values;
    start_ = &part;
    if (options_.outputCases > 0) {
      findInputs(root, part);
    }
    for (std::size_t turn = 0; cases.size() < options_.outputCases && !bounds_.exhausted();
         ++turn) {
      std::optional<Cut> cut;
      std::size_t from = 0;
      for (std::size_t next = 0; next < 3; ++next) {
        const std::size_t end = (turn + next) % 3;
        for (std::size_t k = 0; k < cases.size() && !cut.has_value(); ++k) {
          const Interval& values = cases[k].values;
          const std::array<bool, 3> has{values.lo == range.lo, values.hi == range.hi, values.nan};
          if (cases[k].whole && !values.isNone() && !values.isPoint() && has[end]) {
            cut = chooseCut(root, partOf(k));
            cases[k].whole = cut.has_value();
            from = k;
          }
        }
      }
      if (!cut.has_value()) {
        break;
      }
      for (auto& half : halvesOf(*cut, partOf(from))) {
        const Interval values =
            barred(*half) ? Interval::none() : meet(cases[from].values, bounds_.value(root, *half));
        cases.push_back(Case{.made = std::move(half), .values = values});
      }
      cases[from].values = Interval::none();
      range = Interval::none();
      for (const Case& one : cases) {
        range = hull(range, one.values);
      }
    }
    while (!cases.empty()) {
      cases.pop_back();
    }
    return range;
  }

  // --------------------------------------------------------------- reasons

  [[nodiscard]] std::string nameOf(NodeId input) const {
    const std::string& name = arena_.channelName(arena_[input].ch);
    const auto& names = program_.checks()[check_].names;
    const auto given = names.find(name);
    return given != names.end() ? given->second : name;
  }

  [[nodiscard]] std::string quoted(NodeId node) const {
    return "`" + expressionText(typed_, node, 60) + "`";
  }

  /// What stands in the way of `root` in `part`: from the condition down to the operand that is
  /// open, or without a bound, for the first time.
  [[nodiscard]] std::string reasonAt(NodeId root, Bounds::Part& start) {
    if (bounds_.exhausted()) {
      return "it is not decided after " + std::to_string(options_.checkBudget) + " operations";
    }
    Bounds::Part* part = &start;
    NodeId id = root;
    std::vector<SourcePosition> from;
    while (true) {
      const auto at = static_cast<std::size_t>(id);
      if (at < origins_.size() && origins_[at] != NoNode) {
        if (auto positions = program_.sourcesOfNode(origins_[at]); !positions.empty()) {
          from = std::move(positions);
        }
      }
      const NodeId next =
          bounds_.isTruth(id) ? openOperand(arena_[id], part) : unboundedOperand(id, part);
      if (next == NoNode) {
        break;
      }
      id = next;
    }
    return reasonOf(id, *part) + fromText(from);
  }

  /// Of a condition that is open, the operand that leaves it so; NoNode for a comparison of
  /// numbers. For the branch of a select, `part` becomes that where it is taken.
  [[nodiscard]] NodeId openOperand(const Node& node, Bounds::Part*& part) {
    if (node.kind != Kind::PW) {
      return NoNode;
    }
    const auto truth = [&](NodeId id) { return truthOf(bounds_.value(id, *part)); };
    switch (node.fn) {
    case Fn::Select: {
      if (const auto taken = truth(node.a)) {
        return *taken ? node.b : node.c;
      }
      Bounds::Part& yes = bounds_.where(node.a, true, *part);
      Bounds::Part& no = bounds_.where(node.a, false, *part);
      const auto first = truthIn(bounds_.value(node.b, yes));
      const auto second = truthIn(bounds_.value(node.c, no));
      if (first == false || second == false || (first.has_value() && second.has_value())) {
        return node.a;
      }
      part = first.has_value() ? &no : &yes;
      return first.has_value() ? node.c : node.b;
    }
    case Fn::And:
    case Fn::Or:
      return truth(node.a).has_value() ? node.b : node.a;
    case Fn::Lt:
    case Fn::Le:
    case Fn::Eq:
      for (const NodeId id : {node.a, node.b}) {
        const Interval values = bounds_.value(id, *part);
        if (bounds_.isTruth(id) && arena_[id].kind != Kind::Const && !truthOf(values)) {
          return id;
        }
      }
      for (const NodeId id : {node.a, node.b}) {
        if (!bounds_.value(id, *part).isFinite()) {
          return id;
        }
      }
      return NoNode;
    default:
      return NoNode;
    }
  }

  /// Of a value that has no bound or may be a NaN, the first operand of which that is also true.
  [[nodiscard]] NodeId unboundedOperand(NodeId id, Bounds::Part*& part) {
    const Node& node = arena_[id];
    if (node.kind == Kind::Field || node.kind == Kind::Const ||
        bounds_.value(id, *part).isFinite()) {
      return NoNode;
    }
    if (node.kind == Kind::PW && node.fn == Fn::Select) {
      if (const auto taken = truthOf(bounds_.value(node.a, *part))) {
        return *taken ? node.b : node.c;
      }
      for (const bool side : {true, false}) {
        Bounds::Part& taken = bounds_.where(node.a, side, *part);
        const NodeId branch = side ? node.b : node.c;
        const Interval values = bounds_.value(branch, taken);
        if (!values.isNone() && !values.isFinite()) {
          part = &taken;
          return branch;
        }
      }
      return NoNode;
    }
    std::vector<NodeId> kids;
    arena_.children(id, kids);
    for (const NodeId kid : kids) {
      if (!bounds_.value(kid, *part).isFinite()) {
        return kid;
      }
    }
    return NoNode;
  }

  [[nodiscard]] std::string reasonOf(NodeId id, Bounds::Part& part) {
    const Node& node = arena_[id];
    const auto valueText = [&](NodeId value) {
      const Interval values = bounds_.value(value, part);
      const std::string what = quoted(value);
      return values == Interval::any() ? what + " may have any value"
                                       : what + " is " + values.text();
    };
    if (node.kind == Kind::Field) {
      return valueText(id);
    }
    if (node.kind == Kind::Lookup && !bounds_.grid(node.grid).known()) {
      return "the values of " + quoted(id) + " are not known";
    }
    std::vector<NodeId> kids;
    arena_.children(id, kids);
    kids.erase(
        std::ranges::remove_if(kids, [&](NodeId kid) { return arena_[kid].kind == Kind::Const; })
            .begin(),
        kids.end());
    kids.erase(std::ranges::unique(kids).begin(), kids.end());
    std::string operands;
    for (const NodeId kid : kids) {
      operands += (operands.empty() ? "" : ", ") + valueText(kid);
    }
    if (bounds_.isTruth(id) || kids.size() > 3) {
      return kids.empty() || kids.size() > 3 ? quoted(id) + " is open" : operands;
    }
    if (node.kind == Kind::PW && (node.fn == Fn::Div || node.fn == Fn::Rcp)) {
      const NodeId divisor = node.fn == Fn::Rcp ? node.a : node.b;
      if (bounds_.value(divisor, part).holds(0)) {
        return quoted(divisor) + " may be 0 in " + quoted(id);
      }
    }
    return valueText(id) + (operands.empty() ? "" : ", where " + operands);
  }

  const Program& program_;
  std::vector<NodeId> origins_;
  Program typed_;
  const Arena& arena_;
  const Domain& domain_;
  Bounds bounds_;
  ProofOptions options_;

  std::size_t check_{0};
  /// where a proof starts: the points that pass the checks before
  Bounds::Part* start_{nullptr};
  /// the conditions of the checks so far that are not proven, and those of them that a case may
  /// still fail (findInputs())
  std::vector<NodeId> unproven_;
  std::vector<NodeId> guards_;
  /// the inputs of the condition, by a node of each, and all that it and guards_ read
  std::vector<NodeId> inputs_;
  std::vector<NodeId> reached_;
  std::vector<std::optional<double>> computed_;
  /// what was found where a proof ended: a point where the condition fails, or a reason
  Proof left_;
  std::size_t epoch_{0};
  std::vector<std::size_t> seen_;
  std::vector<int> uses_;
};

} // namespace

std::size_t Proofs::count(Verdict verdict) const {
  return static_cast<std::size_t>(std::count_if(
      checks.begin(), checks.end(), [&](const Proof& proof) { return proof.verdict == verdict; }));
}

Proofs prove(const Program& program, const Domain& domain, const ProofOptions& options) {
  const SubnormalNumbers subnormal;
  return Prover(program, domain, options).run();
}

Program withoutProven(const Program& program, const Proofs& proofs) {
  std::vector<bool> keep;
  keep.reserve(proofs.checks.size());
  for (const Proof& proof : proofs.checks) {
    keep.push_back(proof.verdict != Verdict::Proven);
  }
  Program rest = program;
  rest.keepChecks(keep);
  return rest;
}

std::string expressionText(const Program& program, NodeId node, std::size_t most) {
  const ExpressionPrinter printer(program);
  constexpr int Deepest = 8;
  std::string text;
  for (int depth = Deepest; depth > 0; --depth) {
    text = printer.text(node, depth);
    if (text.size() <= most) {
      break;
    }
  }
  return text;
}

std::string pointText(const std::vector<std::pair<std::string, double>>& point) {
  std::string text;
  for (const auto& [name, value] : point) {
    text += (text.empty() ? "" : ", ") + name + " = " + numberText(value);
  }
  return text;
}

std::string verdictsText(std::size_t proven, std::size_t open, std::size_t fails) {
  std::string text;
  const auto add = [&](std::size_t count, const char* one, const char* several) {
    if (count > 0) {
      text += (text.empty() ? "" : ", ") + std::to_string(count) + (count == 1 ? one : several);
    }
  };
  add(proven, " holds", " hold");
  add(open, " is open", " are open");
  add(fails, " fails", " fail");
  return text;
}

} // namespace seissol::expr
