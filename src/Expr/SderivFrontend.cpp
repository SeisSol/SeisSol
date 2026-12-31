// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/SderivFrontend.h"

#include "Expr/Branches.h"
#include "Expr/Core.h"
#include "Expr/Interp.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Rewrite.h"
#include "Expr/SderivLibrary.h"
#include "Expr/SderivSyntax.h"
#include "Expr/SubnormalNumbers.h"
#include "Reader/Datafield/Grid.h"

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

using namespace sderiv;

// A module of a compilation: the qualifier of the names of its declarations (empty for the module
// compiled), the modules it imports, by the names it imports them as, and the directory of its
// file, which the files it names are relative to.
struct ModuleInfo {
  std::string qualifier;
  std::map<std::string, int> imports;
  std::string directory;
};

/// `name` of the module of the qualifier `qualifier`, as its definitions and types are registered.
std::string qualifiedBy(const std::string& qualifier, const std::string& name) {
  return qualifier.empty() ? name : qualifier + "." + name;
}

// ================================================================= datasets =
/// Checks the datasets `grids` of the modules `modules`: each name once in its module, and none of
/// a definition, whose qualified names are `defNames`; and that a grid can be what they say.
void checkGrids(const std::vector<GridDeclaration>& grids,
                const std::vector<ModuleInfo>& modules,
                const std::set<std::string>& defNames) {
  std::set<std::pair<int, std::string>> gridNames;

  for (const GridDeclaration& grid : grids) {
    if (!gridNames.emplace(grid.module, grid.name).second) {
      throw SderivError("dataset", "duplicate dataset `" + grid.name + "`", grid.position);
    }
    // one namespace for grids and definitions, as in the core format; a bare name of a grid is
    // none of an input either (Lowering)
    const auto& qualifier = modules[static_cast<std::size_t>(grid.module)].qualifier;
    if (defNames.count(qualifiedBy(qualifier, grid.name)) != 0) {
      throw SderivError(
          "dataset", "dataset `" + grid.name + "` has the name of a definition", grid.position);
    }
    const bool cells = grid.kind == "cells";
    if (!cells && !reader::datafield::parseInterpolation(grid.interpolation).has_value()) {
      throw SderivError("dataset",
                        "dataset `" + grid.name + "`: unknown interpolation \"" +
                            grid.interpolation + "\"",
                        grid.position);
    }
    if (!cells && !reader::datafield::parseBoundaryMode(grid.boundary).has_value()) {
      throw SderivError("dataset",
                        "dataset `" + grid.name + "`: unknown boundary \"" + grid.boundary +
                            "\"; it is \"clamp\" or \"fail\"",
                        grid.position);
    }
    if (grid.components.empty()) {
      throw SderivError(
          "dataset", "dataset `" + grid.name + "` declares no components", grid.position);
    }
    std::set<std::string> seen;
    for (const auto& component : grid.components) {
      if (!seen.insert(component).second) {
        throw SderivError("dataset",
                          "dataset `" + grid.name + "`: duplicate component \"" + component + "\"",
                          grid.position);
      }
    }
    // and all a grid has to be, the data of an inline one included
    try {
      static_cast<void>(reader::datafield::gridDescOf(grid.spec()));
    } catch (const std::invalid_argument& error) {
      throw SderivError("dataset", "dataset `" + grid.name + "`: " + error.what(), grid.position);
    }
  }
}

// ============================================================== lowering ====

// A value of the full language: a number, which is a node of the program, a record of named values,
// or an array of values (a matrix is an array of arrays). Records and arrays exist only here: the
// program has the numbers they hold, each its own, and an operation on them is one per number. The
// parts of one are never changed, and its copies share them: a loop over the elements of an array
// reads its name in every iteration.
struct Value {
  enum class Shape : std::uint8_t { Number, Record, Array };
  Shape shape{Shape::Number};
  NodeId node{NoNode};

  static Value number(NodeId node) {
    Value value;
    value.node = node;
    return value;
  }
  static Value record(std::vector<std::string> names, std::vector<Value> items) {
    Value value;
    value.shape = Shape::Record;
    value.parts_ =
        std::make_shared<const Parts>(Parts{.names = std::move(names), .items = std::move(items)});
    return value;
  }
  static Value array(std::vector<Value> items) {
    Value value;
    value.shape = Shape::Array;
    value.parts_ = std::make_shared<const Parts>(Parts{.names = {}, .items = std::move(items)});
    return value;
  }
  /// A value of the shape of `form`, a record or an array, of the parts `items`.
  static Value like(const Value& form, std::vector<Value> items) {
    return form.shape == Shape::Record ? record(form.names(), std::move(items))
                                       : array(std::move(items));
  }
  [[nodiscard]] bool isNumber() const { return shape == Shape::Number; }
  /// The names of the fields of a record, in their order.
  [[nodiscard]] const std::vector<std::string>& names() const { return parts_->names; }
  /// The fields of a record, or the elements of an array.
  [[nodiscard]] const std::vector<Value>& items() const { return parts_->items; }
  /// The field `name` of a record, or null.
  [[nodiscard]] const Value* field(const std::string& name) const {
    const auto& fields = names();
    const auto found = std::find(fields.begin(), fields.end(), name);
    return found == fields.end() ? nullptr : &items()[found - fields.begin()];
  }

  private:
  struct Parts {
    std::vector<std::string> names;
    std::vector<Value> items;
  };
  std::shared_ptr<const Parts> parts_;
};

/// `value` as briefly as it reads back.
std::string shortest(double value) {
  std::array<char, 32> text{};
  const auto result = std::to_chars(text.data(), text.data() + text.size(), value);
  return {text.data(), result.ptr};
}

/// What `value` is, for a message: "a number", "a record of rho, mu", "an array of 3".
std::string described(const Value& value) {
  switch (value.shape) {
  case Value::Shape::Number:
    return "a number";
  case Value::Shape::Record: {
    std::string text = "a record of ";
    for (const auto& name : value.names()) {
      text += (&name == &value.names().front() ? "" : ", ") + name;
    }
    return text;
  }
  case Value::Shape::Array:
    break;
  }
  return "an array of " + std::to_string(value.items().size());
}

// A type, as a value is checked against it (`e : t`): a number, a record of typed fields, an array
// of a length of a type, or a value of any form; whether its numbers are fixed when the program is
// loaded; and how a message names it.
struct Type {
  enum class Kind : std::uint8_t { Number, Record, Array, Any };
  Kind kind{Kind::Number};
  bool fixed{false};
  std::vector<std::string> names;
  /// the types of the fields of a record, or the element type of an array
  std::vector<Type> items;
  std::size_t length{0};
  std::string name{"number"};
};

/// The name of the part `i` of `value`, a record or an array of the name `name`: `s.v`, `s[0]`.
std::string partName(const Value& value, const std::string& name, std::size_t i) {
  return value.shape == Value::Shape::Record ? name + "." + value.names()[i]
                                             : name + "[" + std::to_string(i) + "]";
}

/// The names of the leaves of a value, a state of the program each: `s`, `s[0]`, `s.v`, `s[1].v`.
void leafNames(const Value& value, const std::string& name, std::vector<std::string>& out) {
  if (value.isNumber()) {
    out.push_back(name);
    return;
  }
  for (std::size_t i = 0; i < value.items().size(); ++i) {
    leafNames(value.items()[i], partName(value, name, i), out);
  }
}

/// The numbers of a value, in the order of leafNames().
void leavesOf(const Value& value, std::vector<NodeId>& out) {
  if (value.isNumber()) {
    out.push_back(value.node);
    return;
  }
  for (const auto& item : value.items()) {
    leavesOf(item, out);
  }
}

/// How many levels of records and arrays `value` has: none of a number.
std::size_t depthOf(const Value& value) {
  if (value.isNumber()) {
    return 0;
  }
  std::size_t depth = 0;
  for (const auto& item : value.items()) {
    depth = std::max(depth, depthOf(item));
  }
  return depth + 1;
}

/// `form` with every number of it that meets a record or an array in `value` in its form, each of
/// the numbers the same; or nothing, where none does.
std::optional<Value> spread(const Value& form, const Value& value) {
  if (form.isNumber()) {
    if (value.isNumber()) {
      return std::nullopt;
    }
    std::vector<Value> items;
    items.reserve(value.items().size());
    for (const auto& item : value.items()) {
      items.push_back(spread(form, item).value_or(form));
    }
    return Value::like(value, std::move(items));
  }
  if (form.shape != value.shape) {
    return std::nullopt;
  }
  std::vector<Value> items = form.items();
  bool any = false;
  for (std::size_t i = 0; i < items.size(); ++i) {
    const Value* part = form.shape == Value::Shape::Record ? value.field(form.names()[i])
                        : i < value.items().size()         ? &value.items()[i]
                                                           : nullptr;
    if (part == nullptr) {
      continue;
    }
    if (auto item = spread(items[i], *part)) {
      items[i] = std::move(*item);
      any = true;
    }
  }
  return any ? std::optional(Value::like(form, std::move(items))) : std::nullopt;
}

// The intrinsics of arrays, of their numbers of arguments. Unlike a builtin, a definition may take
// the name of one, which it then hides: `sum` and `norm` are names a script may well have.
const std::map<std::string, std::size_t> Intrinsics = {{"sum", 1},
                                                       {"dot", 2},
                                                       {"norm", 1},
                                                       {"cross", 2},
                                                       {"matmul", 2},
                                                       {"transpose", 1},
                                                       {"trace", 1},
                                                       {"det", 1},
                                                       {"eye", 1},
                                                       {"len", 1},
                                                       {"range", 1}};

/// Whether a call of `name` is a function of the language: a builtin, a conversion, an intrinsic
/// of arrays, a comparison it swaps, `lnot`, `percentile` or `median`.
bool isCalledFunction(const std::string& name) {
  return isFunction(name) || Intrinsics.count(name) != 0 || SwappedComparisons.count(name) != 0 ||
         name == "lnot" || name == "percentile" || name == "median";
}

/// The most elements `range(n)` makes, and the largest matrix of `eye(n)`: arrays are unrolled.
constexpr std::size_t MostRange = std::size_t{1} << 16U;
constexpr std::size_t MostEye = 64;

/// How many levels of records and arrays the value a loop carries has at most.
constexpr std::size_t MostNested = 64;

// A number that the check of a block guards is a node of its own, until the program is complete:
// the check counts where that node is used (checkedProgram()). It holds the number, the condition
// and the check, by its condition in the source, as an operation no script has.
bool isGuarded(const Node& node) { return node.kind == Kind::PW && node.fn == Fn::Fma; }

// A state of the program, a number: one that the module declares, or a number of it, or one that an
// expression keeps.
struct StateLeaf {
  std::string name;
  double initial{0.0};
  /// its next value
  NodeId next{NoNode};
  ValueType type{ValueType::Real};
  int position{0};
};

/// The definitions that definitions read, by their nodes.
using Reads = std::unordered_map<SurfaceId, std::vector<SurfaceId>>;

/// The definitions `starts` and those they read, directly or through others, each after those it
/// reads itself; without recursion, as a chain of definitions may be long. One that reads itself so
/// is an error, which `cyclic` throws, given the definitions from it on to the one that reads it.
std::vector<SurfaceId>
    dependencyOrder(const std::vector<SurfaceId>& starts,
                    const Reads& reads,
                    const std::function<void(const std::vector<SurfaceId>&)>& cyclic) {
  enum class Mark : std::uint8_t { Open, Done };
  std::unordered_map<SurfaceId, Mark> marks;
  std::vector<SurfaceId> order;
  for (const SurfaceId start : starts) {
    if (!marks.emplace(start, Mark::Open).second) {
      continue;
    }
    std::vector<std::pair<SurfaceId, std::size_t>> stack{{start, 0}};
    while (!stack.empty()) {
      auto& [id, next] = stack.back();
      const auto& read = reads.at(id);
      if (next == read.size()) {
        marks[id] = Mark::Done;
        order.push_back(id);
        stack.pop_back();
        continue;
      }
      const SurfaceId child = read[next++];
      const auto [mark, isNew] = marks.emplace(child, Mark::Open);
      if (isNew) {
        stack.emplace_back(child, 0);
      } else if (mark->second == Mark::Open) {
        std::vector<SurfaceId> cycle;
        for (const auto& [open, _] : stack) {
          if (open == child || !cycle.empty()) {
            cycle.push_back(open);
          }
        }
        cyclic(cycle);
      }
    }
  }
  return order;
}

class Lowering {
  public:
  Lowering(const SurfaceArena& surface,
           const ParsedProgram& parsed,
           const std::vector<ModuleInfo>& modules,
           Program& program)
      : surface_(surface), parsed_(parsed), modules_(modules), program_(program) {
    for (const SurfaceId id : parsed_.defs) {
      defs_[surface_[id].text] = id;
    }
    for (const auto& state : parsed_.states) {
      states_.insert(state.name);
    }
    builtinTypes_ = recordTypes();
    declareDatasets();
  }

  /// The number `id` is, `what` for a message: an output, a next value, a condition.
  NodeId lower(SurfaceId id, const std::string& what) {
    return numberOf(surface_[id], lowerValue(id), what);
  }

  /// Evaluates the initial values of the states, numbers or records or arrays of numbers the
  /// program fixes; they give the shapes of the states.
  void initializeStates() {
    for (const auto& state : parsed_.states) {
      const SurfaceNode& at = surface_[state.initial];
      stateShapes_.emplace(state.name,
                           initialOf(at,
                                     lowerValue(state.initial),
                                     "the initial value of the state `" + state.name + "`"));
    }
  }

  /// Makes the datasets that the module compiled declares grids of the program, in their order,
  /// also those nothing samples, as in the core format.
  void addDatasets() {
    for (std::size_t g = 0; g < parsed_.grids.size(); ++g) {
      if (parsed_.grids[g].module == 0) {
        static_cast<void>(gridOf(g));
      }
    }
  }

  /// Keeps `names` for what the module declares, and the names of the datasets and their
  /// components: no state of an expression has one of them.
  void reserveNames(const std::vector<std::string>& names) {
    names_.insert(names.begin(), names.end());
    for (std::size_t g = 0; g < parsed_.grids.size(); ++g) {
      names_.insert(datasets_[g].name);
      for (const auto& component : parsed_.grids[g].components) {
        names_.insert(datasets_[g].name + "." + component);
      }
    }
  }

  /// The states of the expressions evaluated that `roots` read, directly or through the next values
  /// of others, in the order in which they are evaluated. One that nothing reads is no part of the
  /// program.
  [[nodiscard]] std::vector<StateLeaf> statesRead(std::vector<NodeId> roots) {
    const auto& arena = program_.arena();
    std::unordered_map<int, std::size_t> ofChannel;
    for (std::size_t i = 0; i < kept_.size(); ++i) {
      ofChannel.emplace(arena.findChannel(kept_[i].name), i);
    }
    std::vector<bool>& read = read_;
    read.assign(kept_.size(), false);
    std::unordered_set<NodeId> seen;
    while (!roots.empty()) {
      const NodeId id = roots.back();
      roots.pop_back();
      if (!seen.insert(id).second) {
        continue;
      }
      const auto children = arena.children(id);
      roots.insert(roots.end(), children.begin(), children.end());
      if (arena[id].kind != Kind::Field) {
        continue;
      }
      const auto state = ofChannel.find(arena[id].ch);
      if (state != ofChannel.end() && !read[state->second]) {
        read[state->second] = true;
        roots.push_back(kept_[state->second].next);
      }
    }
    std::vector<StateLeaf> states;
    for (std::size_t i = 0; i < kept_.size(); ++i) {
      if (read[i]) {
        states.push_back(kept_[i]);
      }
    }
    return states;
  }

  /// The initial value of the state `name` (initializeStates()).
  [[nodiscard]] const Value& initialOfState(const std::string& name) const {
    return stateShapes_.at(name);
  }

  /// The numbers of `value`, which the program fixes, in the order of leafNames().
  [[nodiscard]] std::vector<double> fixedNumbersOf(const Value& value) {
    std::vector<NodeId> leaves;
    leavesOf(value, leaves);
    std::vector<double> numbers;
    numbers.reserve(leaves.size());
    for (const NodeId leaf : leaves) {
      numbers.push_back(fixedValueOf(leaf).value());
    }
    return numbers;
  }

  /// Resolves the types the module declares, so that one that names no type is an error also where
  /// nothing uses it, and those of its inputs, which the parameters of the functions among its
  /// outputs are.
  void resolveTypes() {
    for (const auto& declaration : parsed_.types) {
      checkDeclared(declaration);
    }
    for (const auto& input : parsed_.inputs) {
      inputs_.emplace(input.name,
                      typeOfInput(input.type, input.position, "the input `" + input.name + "`"));
    }
    for (const SurfaceId id : parsed_.exports) {
      const SurfaceNode& function = surface_[id];
      auto& types = parameters_[id];
      std::set<std::string> names;
      for (std::size_t i = 0; i < function.params.size(); ++i) {
        const std::string what =
            "the parameter `" + function.params[i] + "` of the output `" + function.text + "`";
        types.push_back(typeOfInput(function.paramTypes[i], function.position, what));
        for (const auto& name : namesOfInput(function.params[i], types.back())) {
          if (!names.insert(name).second) {
            failAt(function.position, what + " is the input `" + name + "`, and so is another one");
          }
        }
      }
    }
  }

  /// The inputs of the program, those of the module in their order, where they are declared: of a
  /// record those of the names of its fields. The functions among the outputs share those of a
  /// name.
  [[nodiscard]] std::vector<std::pair<std::string, int>> inputNames() const {
    std::vector<std::pair<std::string, int>> inputs;
    for (const auto& input : parsed_.inputs) {
      for (const auto& name : namesOfInput(input.name, inputs_.at(input.name))) {
        inputs.emplace_back(name, input.position);
      }
    }
    std::set<std::string> shared;
    for (const SurfaceId id : parsed_.exports) {
      const auto& params = surface_[id].params;
      for (std::size_t i = 0; i < params.size(); ++i) {
        for (const auto& name : namesOfInput(params[i], parameters_.at(id)[i])) {
          if (shared.insert(name).second) {
            inputs.emplace_back(name, surface_[id].position);
          }
        }
      }
    }
    return inputs;
  }

  /// Finds what every name is that the modules read, in all their definitions, whether anything
  /// reads those or not, and in `expressions`, the others of the module compiled, each with what
  /// the names of its states start with. A name that is nothing is an error, and so is a definition
  /// that reads itself, directly or through others.
  void resolveNames(const std::vector<std::pair<SurfaceId, std::string>>& expressions) {
    // in the order of the source, so that the first error is the one reported
    std::vector<SurfaceId> roots = parsed_.defs;
    for (const SurfaceId id : parsed_.defs) {
      labels_[id] = surface_[id].text;
    }
    for (const auto& [id, label] : expressions) {
      roots.push_back(id);
      rootLabels_[id] = label;
    }
    // the lengths in the types the modules declare
    std::unordered_set<SurfaceId> lengths;
    for (const auto& declaration : parsed_.types) {
      for (const auto& [length, own] : partsOf(declaration.type).lengths) {
        if (own) {
          roots.push_back(length);
          lengths.insert(length);
        }
      }
    }
    std::stable_sort(roots.begin(), roots.end(), [&](SurfaceId a, SurfaceId b) {
      return surface_[a].position < surface_[b].position;
    });
    for (const SurfaceId root : roots) {
      reads_[root] = definitionsRead(root, lengths.count(root) != 0);
    }
    if (!undeclared_.empty()) {
      failUndeclared();
    }
    static_cast<void>(
        dependencyOrder(parsed_.defs, reads_, [&](const auto& cycle) { failCyclic(cycle); }));
  }

  /// The value `id`, an expression of the module, is: a number, a record or an array.
  Value lowerValue(SurfaceId id) {
    const Path path(*this, rootLabels_.at(id));
    return lower(id, nullptr);
  }

  /// The value of the definition `id`, an output, as one of its type where it gives one: of a
  /// function, its value for the inputs that its parameters are.
  Value lowerOutput(SurfaceId id) {
    const SurfaceNode& definition = surface_[id];
    if (definition.params.empty()) {
      const bool read = lowered_.count(id) != 0 || failed_.count(id) != 0;
      return read ? definitionOfModule(id) : valueOfDefinition(id, nullptr);
    }
    Scope inner = scopeOfOutput(id);
    const Path path(*this, labels_, id);
    return definition.stateful ? definitionValue(definition, &inner)
                               : valueOfFunction(id, nullptr, inner);
  }

  /// The interval of the calls of the program (Program::callInterval()): the one the module
  /// declares, `every h`, or the one that the heads of all its outputs give, `out def f(x) every h
  /// = e`; or none. The functions that are made for an interval, `state def f(x, h : fixed) every h
  /// = e`, are called in a program of that, where the program has a state of theirs
  /// (statesRead(), which comes before).
  [[nodiscard]] std::optional<double> resolveInterval() {
    std::optional<double> interval;
    // what gives it, for a message
    std::string by;
    if (parsed_.every >= 0) {
      interval = intervalOf(parsed_.every, nullptr);
      by = "the module";
    }
    // the first output without one, where it stands and what it is
    std::optional<std::pair<int, std::string>> without;
    for (const auto& [kind, index] : parsed_.outputOrder) {
      SurfaceId every = -1;
      std::string output = "this output";
      int position = 0;
      std::optional<Scope> scope;
      if (kind == OutputKind::Named) {
        const NamedValue& named = parsed_.named[index];
        every = named.every;
        output = "the output `" + named.name + "`";
        position = named.position;
      } else if (kind == OutputKind::Definition) {
        const SurfaceId id = parsed_.exports[index];
        every = surface_[id].every;
        output = "the output `" + surface_[id].text + "`";
        position = surface_[id].position;
        scope.emplace(scopeOfOutput(id));
      } else {
        position = surface_[parsed_.spreads[index]].position;
      }
      if (every < 0) {
        if (!without.has_value()) {
          without.emplace(position, output);
        }
        continue;
      }
      const double own = intervalOf(every, scope.has_value() ? &*scope : nullptr);
      if (!interval.has_value()) {
        interval = own;
        by = output;
      } else if (*interval != own) {
        fail(surface_[every],
             output + " is called every " + shortest(own) + ", and " + by + " every " +
                 shortest(*interval) +
                 "; the outputs of a module are one program, which has one interval");
      }
    }
    if (interval.has_value() && parsed_.every < 0 && without.has_value()) {
      failAt(without->first,
             without->second + " gives no interval, and " + by + " is called every " +
                 shortest(*interval) +
                 "; the outputs of a module are one program, which has one: `every " +
                 shortest(*interval) + "`, a declaration of the module, gives it for all of them");
    }

    // in the order of the source, and a call before those in the function it calls
    std::stable_sort(rated_.begin(), rated_.end(), [](const Rated& a, const Rated& b) {
      return a.first != b.first ? a.first < b.first : a.last > b.last;
    });
    for (const Rated& call : rated_) {
      const auto begin = read_.begin() + static_cast<std::ptrdiff_t>(call.first);
      const auto end = read_.begin() + static_cast<std::ptrdiff_t>(call.last);
      if (interval == call.interval || std::find(begin, end, true) == end) {
        continue;
      }
      const std::string every = shortest(call.interval);
      throw SderivError(
          "resolve",
          "`" + surface_[call.node].text + "` is made for calls every " + every +
              (interval.has_value()
                   ? ", and " + by + " is called every " + shortest(*interval)
                   : ", and the module gives no interval: `every " + every +
                         "`, a declaration of it, or in the heads of its outputs, `out state def "
                         "f(...) every " +
                         every + " = ...`"),
          surface_[call.node].position,
          call.around);
    }
    return interval;
  }

  /// The numbers of the value of the expression `id`, which has the shape of `shape`, in the order
  /// of leafNames(); `what` it is, for a message.
  std::vector<NodeId> leavesOfShape(SurfaceId id, const Value& shape, const std::string& what) {
    std::vector<NodeId> leaves;
    leavesOf(shaped(surface_[id], lowerValue(id), shape, what, "initial value"), leaves);
    return leaves;
  }

  /// Evaluates the definitions without parameters that `roots` read, expressions given to
  /// resolveNames() or definitions, directly or through others: each once, and after those it
  /// reads. So none is evaluated again where it is read once more, which would be exponential in
  /// the depth of a chain of shared definitions, and none inside another: the length of a chain of
  /// definitions takes no stack. What is wrong with the value of one is an error where it is read:
  /// a branch of an `if` that the program does not take reads none.
  void prepare(const std::vector<SurfaceId>& roots) {
    std::vector<SurfaceId> starts;
    for (const SurfaceId root : roots) {
      const auto& read = reads_.at(root);
      starts.insert(starts.end(), read.begin(), read.end());
    }
    for (const SurfaceId id : dependencyOrder(starts, reads_, [](const auto& /*cycle*/) {})) {
      if (surface_[id].params.empty()) {
        prepareOne(id);
      }
    }
  }

  private:
  /// The type `id` of an input, a number or a record of numbers; `what` it is, for a message, at
  /// `position`.
  [[nodiscard]] Type typeOfInput(TypeId id, int position, const std::string& what) {
    if (id == NoType) {
      return {};
    }
    const int at = surface_.type(id).position;
    if (surface_.type(id).kind == TypeExpression::Kind::Function) {
      failAt(at, what + " is an input, a value of the point, and no function");
    }
    // an array is an error, whatever its length, which no definition gives yet
    Type type = typeOf(id, nullptr, false);
    if (type.fixed) {
      failAt(at, what + " is an input, a value of the point, and none that is fixed");
    }
    const bool numbers = type.kind == Type::Kind::Record &&
                         std::all_of(type.items.begin(), type.items.end(), [](const Type& field) {
                           return field.kind == Type::Kind::Number;
                         });
    if (type.kind != Type::Kind::Number && !numbers) {
      failAt(position, what + " is a number or a record of numbers, not a `" + type.name + "`");
    }
    return type;
  }

  /// The inputs of the program that `name` of the type `type` is, one of the module: the number of
  /// its name, or those of the names of its fields.
  [[nodiscard]] static std::vector<std::string> namesOfInput(const std::string& name,
                                                             const Type& type) {
    return type.kind == Type::Kind::Number ? std::vector<std::string>{name} : type.names;
  }

  /// A block: its definitions by their names, those its value and its checks read, directly or
  /// through others, in the order they are evaluated in, and the conditions of its checks.
  struct Block {
    std::unordered_map<std::string, SurfaceId> definitions;
    std::vector<SurfaceId> order;
    std::vector<SurfaceId> conditions;
  };

  /// The values of the calls of definitions with parameters, by the definition and its arguments:
  /// their form and their numbers. The value of a call depends on nothing else, but for a
  /// definition of a block on the scope of the block.
  using Calls = std::map<std::tuple<SurfaceId, std::string, std::vector<NodeId>>, Value>;

  /// No dataset.
  static constexpr std::size_t NoDataset = std::numeric_limits<std::size_t>::max();

  /// A component of a dataset, by their indices; or none, where the dataset has none of the name.
  struct Component {
    std::size_t dataset{NoDataset};
    std::int32_t component{-1};
  };

  /// What a call reaches: a definition, a component of a dataset or all of them, or a function of
  /// the language.
  struct Callee {
    enum class Kind : std::uint8_t { Definition, Component, Dataset, Language, Nothing };
    Kind kind{Kind::Nothing};
    SurfaceId definition{-1};
    Component component;
  };

  struct Scope;

  /// A function given for a parameter that takes one: what it is, and the parameters it went
  /// through, each of which checks by its signature what the function is called with and gives.
  struct Given {
    Callee callee;
    /// of a definition of a block, the scope of that
    Scope* block{nullptr};
    /// tells it from every other one, where the value of a call depends on it
    std::string key;
    struct Step {
      /// the signature of the parameter, and the scope of that, which has the lengths in it
      TypeId signature{NoType};
      Scope* scope{nullptr};
      /// the argument, a name of the function, and what it is given for, for a message
      SurfaceNode at;
      std::string use;
    };
    std::vector<Step> steps;
  };

  /// The values of names where an expression stands, from the innermost on: of the parameters of a
  /// call, of the name of a comprehension or the names of a loop, or of the definitions of a block.
  struct Scope {
    explicit Scope(Scope* outer, std::map<std::string, Value> values = {})
        : outer(outer), values(std::move(values)) {}

    Scope* outer;
    std::map<std::string, Value> values;
    /// of a call, the functions given for parameters that take one
    std::map<std::string, Given> functions;
    /// of a block, itself, a number no other scope has, the values of the calls of its
    /// definitions, and what is wrong with the value of a definition, an error where that is read
    const Block* block{nullptr};
    std::size_t serial{0};
    Calls calls;
    std::map<std::string, std::exception_ptr> errors;
  };

  /// The scope from `scope` outwards that has the name `name`, or null.
  static Scope* scopeOf(Scope* scope, const std::string& name) {
    for (; scope != nullptr; scope = scope->outer) {
      if (scope->values.count(name) != 0 || scope->functions.count(name) != 0 ||
          (scope->block != nullptr && scope->block->definitions.count(name) != 0)) {
        return scope;
      }
    }
    return nullptr;
  }

  /// The scope of the value of the output `id`: its parameters, which are the inputs of the module.
  Scope scopeOfOutput(SurfaceId id) {
    const SurfaceNode& definition = surface_[id];
    Scope scope(nullptr);
    for (std::size_t i = 0; i < definition.params.size(); ++i) {
      const std::string& name = definition.params[i];
      scope.values.emplace(name, inputValue(name, parameters_.at(id)[i]));
    }
    return scope;
  }

  /// The interval of calls that the expression `id` after `every` is in `scope`: a positive number
  /// that the program fixes.
  double intervalOf(SurfaceId id, Scope* scope) {
    const SurfaceNode& node = surface_[id];
    const std::string what = "the interval of the calls";
    const Value value = lower(id, scope);
    const auto fixed = fixedValueOf(numberOf(node, value, what));
    if (!fixed.has_value()) {
      fail(node, what + " is a number the program fixes, not " + unfixed(value));
    }
    if (!(*fixed > 0 && std::isfinite(*fixed))) {
      fail(node, what + " is a positive number, not " + shortest(*fixed));
    }
    return *fixed;
  }

  /// What a name means where no block, parameter or comprehension binds it. The declarations of the
  /// module compiled are of one namespace, and come before what the language has: `in pi` is an
  /// input, not the constant, as in the core format.
  enum class Meaning : std::uint8_t {
    Input,
    State,
    Definition,
    Constant,
    Module,
    Dataset,
    Function,
    Nothing
  };

  /// The definition that `text` names in the module `module`: one of its own, or as `b.f` the
  /// definition f of the module it imports as b; or none (-1).
  [[nodiscard]] SurfaceId definitionNamed(int module, const std::string& text) const {
    const auto found = defs_.find(qualifiedName(module, text));
    return found == defs_.end() ? -1 : found->second;
  }

  /// `text` of the module `module` as its definitions and types are registered: with the qualifier
  /// of the module, or, as `b.f`, with that of the module it imports as b.
  [[nodiscard]] std::string qualifiedName(int module, const std::string& text) const {
    const ModuleInfo& info = modules_[static_cast<std::size_t>(module)];
    if (const auto dot = text.find('.'); dot != std::string::npos) {
      const auto imported = info.imports.find(text.substr(0, dot));
      if (imported != info.imports.end()) {
        return modules_[static_cast<std::size_t>(imported->second)].qualifier + text.substr(dot);
      }
    }
    return qualifiedBy(info.qualifier, text);
  }

  /// Whether `name` is the name a node of the module `module` imports a module as.
  [[nodiscard]] bool importsAs(int module, const std::string& name) const {
    return modules_[static_cast<std::size_t>(module)].imports.count(name) != 0;
  }

  /// The dataset that `text` names in the module `module`: one of its own, or as `b.m` the dataset
  /// m of the module it imports as b; or none.
  [[nodiscard]] std::size_t datasetNamed(int module, const std::string& text) const {
    std::string name = text;
    if (const auto dot = text.find('.'); dot != std::string::npos) {
      const auto& imports = modules_[static_cast<std::size_t>(module)].imports;
      if (const auto imported = imports.find(text.substr(0, dot)); imported != imports.end()) {
        module = imported->second;
        name = text.substr(dot + 1);
      }
    }
    const auto found = datasetNames_.find({module, name});
    return found == datasetNames_.end() ? NoDataset : found->second;
  }

  /// The component that `text` names in the module `module`: `m.c`, or `b.m.c`, of a dataset of
  /// the module it imports as b; none, but the dataset, where that has no such component.
  [[nodiscard]] Component componentNamed(int module, const std::string& text) const {
    // an escaped name may have a dot itself
    const auto last = text.rfind('.');
    Component without;
    for (auto dot = last; dot != std::string::npos && dot != 0; dot = text.rfind('.', dot - 1)) {
      const std::size_t dataset = datasetNamed(module, text.substr(0, dot));
      if (dataset == NoDataset) {
        continue;
      }
      const auto& components = parsed_.grids[dataset].components;
      const auto component = std::find(components.begin(), components.end(), text.substr(dot + 1));
      if (component != components.end()) {
        return {.dataset = dataset,
                .component = static_cast<std::int32_t>(component - components.begin())};
      }
      if (dot == last) {
        without.dataset = dataset;
      }
    }
    return without;
  }

  /// What the name of the Name `node` means, which nothing binds. A library reads its definitions
  /// and the constants only.
  [[nodiscard]] Meaning meaningOf(const SurfaceNode& node) const {
    const std::string& name = node.text;
    const bool library = node.module != 0;
    if (!library && inputs_.count(name) != 0) {
      return Meaning::Input;
    }
    if (!library && states_.count(name) != 0) {
      return Meaning::State;
    }
    if (definitionNamed(node.module, name) >= 0) {
      return Meaning::Definition;
    }
    if (Constants.count(name) != 0) {
      return Meaning::Constant;
    }
    if (importsAs(node.module, name)) {
      return Meaning::Module;
    }
    if (datasetNamed(node.module, name) != NoDataset) {
      return Meaning::Dataset;
    }
    return isFunction(name) ? Meaning::Function : Meaning::Nothing;
  }

  /// What a call of the name of `node` reaches, which nothing binds. A definition without
  /// parameters is read where its name is, and a call of the name is the function of the language,
  /// as in the core format, where a program may have a definition `max` and call `max(a, b)`.
  [[nodiscard]] Callee calleeOf(const SurfaceNode& node) const {
    if (const auto component = componentNamed(node.module, node.text); component.component >= 0) {
      return {.kind = Callee::Kind::Component, .definition = -1, .component = component};
    }
    const SurfaceId definition = definitionNamed(node.module, node.text);
    if (definition >= 0 && (!surface_[definition].params.empty() || !isCalledFunction(node.text))) {
      return {.kind = Callee::Kind::Definition, .definition = definition, .component = {}};
    }
    if (const auto dataset = datasetNamed(node.module, node.text); dataset != NoDataset) {
      return {.kind = Callee::Kind::Dataset,
              .definition = -1,
              .component = {.dataset = dataset, .component = -1}};
    }
    return {.kind = isCalledFunction(node.text) ? Callee::Kind::Language : Callee::Kind::Nothing,
            .definition = -1,
            .component = {}};
  }

  /// What binds names where an expression stands, from the innermost on: the parameters of a
  /// definition, the name of a comprehension or the names of a loop, or the definitions of a block.
  struct Names {
    std::shared_ptr<const Names> outer;
    std::vector<std::string> values;
    /// the block whose definitions they are, or none, and the one of them the expression is in, or
    /// the block itself for its value
    SurfaceId block{-1};
    SurfaceId within{-1};
    /// the definition whose parameters the first of the values are, or none
    SurfaceId function{-1};
  };
  using NamesPointer = std::shared_ptr<const Names>;

  /// What a name is bound to where an expression stands: to nothing (`scope` is null), to a value,
  /// to the definition `definition` of a block, or to a parameter that takes a function of the
  /// signature `signature`.
  struct Bound {
    const Names* scope{nullptr};
    SurfaceId definition{-1};
    TypeId signature{NoType};
  };

  /// The signature of the parameter `i` of the definition `id`, where it takes a function, or none.
  [[nodiscard]] TypeId signatureOf(SurfaceId id, std::size_t i) const {
    if (id < 0 || i >= surface_[id].paramTypes.size()) {
      return NoType;
    }
    const TypeId type = surface_[id].paramTypes[i];
    const bool function =
        type != NoType && surface_.type(type).kind == TypeExpression::Kind::Function;
    return function ? type : NoType;
  }

  [[nodiscard]] Bound bound(const NamesPointer& names, const std::string& name) const {
    for (const Names* scope = names.get(); scope != nullptr; scope = scope->outer.get()) {
      if (scope->block >= 0) {
        const auto& definitions = blocks_.at(scope->block).definitions;
        if (const auto found = definitions.find(name); found != definitions.end()) {
          return {.scope = scope, .definition = found->second, .signature = NoType};
        }
      } else if (const auto found = std::find(scope->values.begin(), scope->values.end(), name);
                 found != scope->values.end()) {
        const auto i = static_cast<std::size_t>(found - scope->values.begin());
        return {.scope = scope, .definition = -1, .signature = signatureOf(scope->function, i)};
      }
    }
    return {};
  }

  /// The names in the lengths of the type `type`, of a parameter, that are nothing else where it
  /// stands, `names`: `number[n]` binds n to the length of the argument.
  [[nodiscard]] std::vector<std::string> lengthsBound(TypeId type,
                                                      const NamesPointer& names) const {
    std::vector<std::string> lengths;
    for (const auto& [length, own] : partsOf(type).lengths) {
      const SurfaceNode& node = surface_[length];
      if (own && node.kind == SurfaceKind::Name && bound(names, node.text).scope == nullptr &&
          meaningOf(node) == Meaning::Nothing) {
        lengths.push_back(node.text);
      }
    }
    return lengths;
  }

  /// What the states in a part of an expression are named after: a definition, a call of which
  /// gives the name of one with parameters, or a field of a record.
  struct Frame {
    /// the definition with parameters whose value it is, or none
    SurfaceId function{-1};
    /// what holds states, or may, in the order of the source: a state, a call of a function that
    /// keeps one, or, as `frame`, a definition without parameters or a field, each with its name
    struct Item {
      std::string name;
      SurfaceId node{-1};
      int frame{-1};
      bool field{false};
    };
    std::vector<Item> items;
    /// the first state in it, or the first call that keeps one, or none
    SurfaceId state{-1};
  };

  /// The definitions of the modules that `root` reads directly, the definitions of the blocks in it
  /// included: a definition, an expression, or, as `length`, that of an array in a type. A name it
  /// reads that is nothing is an error, or, where it may be an input, noted in `undeclared_`. In
  /// the order of the source, and without recursion. Fills `blocks_` and `blockReads_` for its
  /// blocks, and `labels_` for its states.
  std::vector<SurfaceId> definitionsRead(SurfaceId root, bool length) {
    std::vector<SurfaceId> found;
    std::vector<SurfaceId> blocks;
    std::vector<Frame> frames;
    const auto newFrame = [&](SurfaceId function) {
      frames.push_back(Frame{.function = function, .items = {}, .state = -1});
      return static_cast<int>(frames.size()) - 1;
    };
    // the expressions to walk, with the names they read, the frame they are in, and whether they
    // are of a length in a type
    struct Part {
      SurfaceId id{-1};
      NamesPointer names;
      int frame{-1};
      bool length{false};
    };
    std::vector<Part> stack;
    // the names of a type are checked, and its lengths are expressions: of the scope it stands in,
    // or, in a type it names, of the module
    const auto pushType = [&](TypeId type, const NamesPointer& names, int frame) {
      if (type == NoType) {
        return;
      }
      const auto lengths = partsOf(type).lengths;
      for (auto length = lengths.rbegin(); length != lengths.rend(); ++length) {
        stack.push_back({.id = length->first,
                         .names = length->second ? names : nullptr,
                         .frame = frame,
                         .length = true});
      }
    };
    // the types and the value of a definition, where its parameters are bound, and the lengths the
    // types of those bind; one without any is in the frame `frame`
    const auto pushDefinition = [&](SurfaceId id, const NamesPointer& names, int frame) {
      const SurfaceNode& definition = surface_[id];
      // the interval of its calls, which has no state that counts
      const auto pushInterval = [&](const NamesPointer& read) {
        if (definition.every >= 0) {
          stack.push_back({.id = definition.every, .names = read, .frame = newFrame(-1)});
        }
      };
      if (definition.params.empty()) {
        stack.push_back({.id = definition.a, .names = names, .frame = frame});
        pushInterval(names);
        pushType(definition.type, names, frame);
        return;
      }
      Names own{
          .outer = names, .values = definition.params, .block = -1, .within = -1, .function = id};
      const auto params = std::make_shared<const Names>(own);
      for (std::size_t i = 0; i < definition.params.size(); ++i) {
        if (definition.paramTypes[i] != NoType && signatureOf(id, i) == NoType) {
          for (auto& length : lengthsBound(definition.paramTypes[i], params)) {
            own.values.push_back(std::move(length));
          }
        }
      }
      const NamesPointer inner = std::make_shared<const Names>(std::move(own));
      const int ownFrame = newFrame(id);
      stack.push_back({.id = definition.a, .names = inner, .frame = ownFrame});
      pushInterval(inner);
      pushType(definition.type, inner, ownFrame);
      for (std::size_t i = definition.params.size(); i-- > 0;) {
        // a length that stands in a signature alone is one of every call of the function
        const TypeId type = definition.paramTypes[i];
        pushType(type,
                 signatureOf(id, i) == NoType
                     ? inner
                     : std::make_shared<const Names>(
                           Names{.outer = inner, .values = lengthsBound(type, inner)}),
                 ownFrame);
      }
    };
    if (surface_[root].kind == SurfaceKind::Def) {
      pushDefinition(root, nullptr, surface_[root].params.empty() ? newFrame(-1) : -1);
    } else {
      stack.push_back({.id = root, .names = nullptr, .frame = newFrame(-1), .length = length});
    }
    while (!stack.empty()) {
      const Part part = stack.back();
      stack.pop_back();
      const SurfaceId id = part.id;
      const NamesPointer& names = part.names;
      const int frame = part.frame;
      const SurfaceNode& node = surface_[id];
      const auto push = [&](SurfaceId each, const NamesPointer& read) {
        stack.push_back({.id = each, .names = read, .frame = frame, .length = part.length});
      };
      // the parts of a node are walked in the order of the source, so the last is pushed first
      const auto pushAll = [&](const std::vector<SurfaceId>& parts) {
        for (auto each = parts.rbegin(); each != parts.rend(); ++each) {
          push(*each, names);
        }
      };
      // a call of the definition `definition` keeps a state of its own where that keeps one
      const auto noteCall = [&](SurfaceId definition) {
        if (surface_[definition].stateful) {
          frames[static_cast<std::size_t>(frame)].items.push_back(
              {.name = unqualified(surface_[definition]), .node = id});
        }
      };
      switch (node.kind) {
      case SurfaceKind::Num:
      case SurfaceKind::Def:
        break;
      case SurfaceKind::Ascription:
        pushType(node.type, names, frame);
        push(node.a, names);
        break;
      case SurfaceKind::Unary:
        push(node.a, names);
        break;
      case SurfaceKind::Binary:
      case SurfaceKind::Index:
        pushAll({node.a, node.b});
        break;
      case SurfaceKind::State:
        // the name of the state is one of its next value alone
        frames[static_cast<std::size_t>(frame)].items.push_back({.name = node.text, .node = id});
        push(node.args.front(),
             std::make_shared<const Names>(Names{.outer = names, .values = {node.text}}));
        push(node.a, names);
        break;
      case SurfaceKind::Record: {
        std::vector<int> fields;
        for (std::size_t i = 0; i < node.args.size(); ++i) {
          fields.push_back(newFrame(-1));
          frames[static_cast<std::size_t>(frame)].items.push_back({.name = node.params[i],
                                                                   .node = node.args[i],
                                                                   .frame = fields.back(),
                                                                   .field = true});
        }
        for (std::size_t i = node.args.size(); i-- > 0;) {
          stack.push_back({.id = node.args[i], .names = names, .frame = fields[i]});
        }
        break;
      }
      case SurfaceKind::Array:
      case SurfaceKind::Conditional:
        pushAll(node.args);
        break;
      case SurfaceKind::Block: {
        blocks.push_back(id);
        const auto definitions = surface_.definitionsOf(id);
        Block& block = blocks_[id];
        blockReads_[id];
        for (const SurfaceId definition : definitions) {
          block.definitions.emplace(surface_[definition].text, definition);
          blockReads_[definition];
        }
        std::vector<int> own;
        for (const SurfaceId definition : definitions) {
          own.push_back(-1);
          if (surface_[definition].params.empty()) {
            own.back() = newFrame(-1);
            frames[static_cast<std::size_t>(frame)].items.push_back(
                {.name = surface_[definition].text, .node = definition, .frame = own.back()});
          }
        }
        // the value stands last, and is pushed first; before it the conditions of the checks
        const auto inside = std::make_shared<const Names>(
            Names{.outer = names, .values = {}, .block = id, .within = id});
        push(node.a, inside);
        block.conditions.assign(node.args.begin() + static_cast<std::ptrdiff_t>(own.size()),
                                node.args.end());
        for (std::size_t i = block.conditions.size(); i-- > 0;) {
          const SurfaceId condition = block.conditions[i];
          checks_.emplace(condition, node.params[i]);
          const int frameOfCheck = newFrame(-1);
          frames[static_cast<std::size_t>(frame)].items.push_back(
              {.name = "check", .node = condition, .frame = frameOfCheck, .field = true});
          stack.push_back(
              {.id = condition, .names = inside, .frame = frameOfCheck, .length = part.length});
        }
        for (std::size_t i = definitions.size(); i-- > 0;) {
          pushDefinition(definitions[i],
                         std::make_shared<const Names>(Names{
                             .outer = names, .values = {}, .block = id, .within = definitions[i]}),
                         own[i]);
        }
        break;
      }
      case SurfaceKind::Comprehension:
        push(node.b, names);
        push(node.a, std::make_shared<const Names>(Names{.outer = names, .values = {node.text}}));
        break;
      case SurfaceKind::Fold:
        // the value and the index are names of the next value alone
        push(node.args.front(),
             std::make_shared<const Names>(
                 Names{.outer = names, .values = {node.text, node.params.front()}}));
        pushAll({node.a, node.b});
        break;
      case SurfaceKind::Name:
        if (const Bound name = bound(names, node.text); name.scope == nullptr) {
          if (const SurfaceId definition = checkName(node, part.length); definition >= 0) {
            found.push_back(definition);
          }
        } else if (name.definition >= 0) {
          checkRead(node, name.definition);
          blockReads_[name.scope->within].push_back(name.definition);
        } else if (name.signature != NoType) {
          fail(node,
               "`" + node.text + "` is a function here, `" + spelled(name.signature) +
                   "`: it is called, or given for a parameter that takes one");
        }
        break;
      case SurfaceKind::Field: {
        const auto name = dotted(id);
        if (name.has_value() &&
            bound(names, name->text.substr(0, name->text.find('.'))).scope == nullptr) {
          // `d.c`, a value per cell of the mesh, also of a module imported as lib, `lib.d.c`
          if (const auto component = componentNamed(node.module, name->text);
              component.dataset != NoDataset) {
            checkComponent(node, name->text, component, false);
            cellValues_.emplace(id, component);
            break;
          }
          // `lib.v`, a value of the module
          if (const SurfaceNode& base = surface_[node.a];
              base.kind == SurfaceKind::Name && importsAs(base.module, base.text)) {
            found.push_back(checkImported(node, base));
            break;
          }
        }
        push(node.a, names);
        break;
      }
      case SurfaceKind::Call: {
        // `m.rho(x, y, z)` where m is a value and no dataset or module
        const std::string prefix = node.text.substr(0, node.text.find('.'));
        if (prefix != node.text && bound(names, prefix).scope != nullptr) {
          failCallOfField(node, prefix, bound(names, prefix).signature != NoType);
        }
        SurfaceId definition = -1;
        if (const Bound name = bound(names, node.text); name.scope == nullptr) {
          definition = checkCall(node);
          if (definition >= 0) {
            found.push_back(definition);
          }
        } else if (name.definition >= 0 && !surface_[name.definition].params.empty()) {
          definition = name.definition;
          checkArguments(node, definition);
          blockReads_[name.scope->within].push_back(definition);
        } else if (name.signature != NoType) {
          checkByPosition(node);
          if (const std::size_t takes = takenBy(name.signature); takes != node.args.size()) {
            failCount(node, takes, node.args.size());
          }
        } else if (!isCalledFunction(node.text)) {
          fail(node,
               "`" + node.text + "` is a value here, and no function" +
                   (name.scope->function < 0 || name.definition >= 0
                        ? ""
                        : "; a parameter that takes a function has a signature, as `" + node.text +
                              " : (number) -> number`"));
        } else {
          checkByPosition(node);
        }
        if (definition >= 0) {
          noteCall(definition);
        }
        // the arguments, and the functions among them, for the parameters that take one
        std::vector<SurfaceId> values;
        for (std::size_t i = 0; i < node.args.size(); ++i) {
          const std::size_t param = definition < 0 ? 0 : parameterOf(node, surface_[definition], i);
          if (signatureOf(definition, param) == NoType) {
            values.push_back(node.args[i]);
            continue;
          }
          const Bound function = checkGiven(node.args[i], names, definition, param);
          if (function.definition >= 0) {
            (function.scope == nullptr ? found : blockReads_[function.scope->within])
                .push_back(function.definition);
          }
        }
        pushAll(values);
        break;
      }
      }
    }
    for (const SurfaceId id : blocks) {
      orderBlock(id);
    }
    nameStates(frames);
    return found;
  }

  /// The name of the definition `definition` in its module.
  [[nodiscard]] std::string unqualified(const SurfaceNode& definition) const {
    const auto& qualifier = modules_[static_cast<std::size_t>(definition.module)].qualifier;
    return qualifier.empty() ? definition.text : definition.text.substr(qualifier.size() + 1);
  }

  /// Names what holds states in `frames`, those of one expression, each after those around it: by
  /// its name, and where a frame has several of one name, by `~2` and so on from the second on, in
  /// the order of the source. What holds none counts for nothing, so that it may come and go
  /// without another name for a state. And checks that a function says so if it keeps a state, and
  /// only then.
  void nameStates(std::vector<Frame>& frames) {
    for (auto frame = frames.rbegin(); frame != frames.rend(); ++frame) {
      std::map<std::string, int> count;
      for (const auto& item : frame->items) {
        const SurfaceId state =
            item.frame < 0 ? item.node : frames[static_cast<std::size_t>(item.frame)].state;
        if (state < 0) {
          continue;
        }
        if (frame->state < 0) {
          frame->state = state;
        }
        const int n = ++count[item.name];
        (item.field ? fieldLabels_ : labels_)[item.node] =
            item.name + (n == 1 ? "" : "~" + std::to_string(n));
      }
    }
    for (const auto& frame : frames) {
      if (frame.function < 0) {
        continue;
      }
      const SurfaceNode& function = surface_[frame.function];
      if (function.stateful && frame.state < 0) {
        fail(function, "`" + function.text + "` keeps no state, and is no `state def`");
      }
      if (!function.stateful && frame.state >= 0) {
        const SurfaceNode& state = surface_[frame.state];
        const bool output =
            std::find(parsed_.exports.begin(), parsed_.exports.end(), frame.function) !=
            parsed_.exports.end();
        fail(state,
             (state.kind == SurfaceKind::State ? "the state `" : "the call of `") + state.text +
                 "` makes `" + unqualified(function) +
                 "` a function that keeps a state per call, which it says: `" +
                 (output ? "out " : "") + "state def " + unqualified(function) + "(" +
                 function.params.front() + (function.params.size() == 1 ? "" : ", ...") +
                 ") = ...`");
      }
    }
  }

  /// Fails for the definitions `cycle`, each of which reads the next one, and the last the first.
  [[noreturn]] void failCyclic(const std::vector<SurfaceId>& cycle) const {
    std::string through;
    for (std::size_t i = 1; i < cycle.size(); ++i) {
      through += (i == 1 ? ", through `" : ", `") + surface_[cycle[i]].text + "`";
    }
    fail(surface_[cycle.front()],
         "`" + surface_[cycle.front()].text + "` is defined in terms of itself" + through);
  }

  /// The order in which the definitions of the block `id` are evaluated: those its value reads,
  /// directly or through others, as they stand, but each after those it reads itself. One that
  /// reads itself is an error, also where nothing reads it.
  void orderBlock(SurfaceId id) {
    const auto definitions = surface_.definitionsOf(id);
    static_cast<void>(
        dependencyOrder(definitions, blockReads_, [&](const auto& cycle) { failCyclic(cycle); }));
    const auto needed = dependencyOrder(blockReads_.at(id), blockReads_, [](const auto&) {});
    const std::unordered_set<SurfaceId> read(needed.begin(), needed.end());
    std::vector<SurfaceId> starts;
    std::copy_if(definitions.begin(),
                 definitions.end(),
                 std::back_inserter(starts),
                 [&](SurfaceId definition) { return read.count(definition) != 0; });
    blocks_.at(id).order = dependencyOrder(starts, blockReads_, [](const auto&) {});
  }

  /// The type a module declares that `expression`, a name, stands for: one of its module or of one
  /// that module imports; or null, for one of SeisSol. A name of none is an error.
  [[nodiscard]] const TypeDeclaration* declaredType(const TypeExpression& expression) const {
    const std::string qualified = qualifiedName(expression.module, expression.name);
    for (const auto& declaration : parsed_.types) {
      if (declaration.name == qualified) {
        return &declaration;
      }
    }
    if (builtinTypes_.count(expression.name) == 0) {
      std::string known;
      for (const auto& [name, fields] : builtinTypes_) {
        known += (known.empty() ? "" : ", ") + name;
      }
      failAt(expression.position,
             "unknown type `" + expression.name +
                 "`; a type is number, one a module declares with `type`, or one of SeisSol" +
                 (known.empty() ? std::string() : " (" + known + ")"));
    }
    return nullptr;
  }

  /// What is in a type: the lengths of its arrays and of those of the types it names, in the order
  /// of the source, each with whether it stands in the type itself; and the types that modules
  /// declare it names, directly or through others.
  struct TypeParts {
    std::vector<std::pair<SurfaceId, bool>> lengths;
    std::set<const TypeDeclaration*> named;
  };

  /// The parts of the type `id`, whose names are those of types: any other is an error.
  [[nodiscard]] TypeParts partsOf(TypeId id) const {
    TypeParts parts;
    std::vector<std::pair<TypeId, bool>> stack{{id, true}};
    while (!stack.empty()) {
      const auto [next, own] = stack.back();
      stack.pop_back();
      const TypeExpression& expression = surface_.type(next);
      if (expression.kind == TypeExpression::Kind::Name) {
        const TypeDeclaration* declaration = declaredType(expression);
        if (declaration != nullptr && parts.named.insert(declaration).second) {
          stack.emplace_back(declaration->type, false);
        }
      }
      if (expression.kind == TypeExpression::Kind::Array) {
        parts.lengths.emplace_back(expression.length, own);
      }
      for (auto item = expression.items.rbegin(); item != expression.items.rend(); ++item) {
        stack.emplace_back(*item, own);
      }
    }
    return parts;
  }

  /// Checks the type `declaration`: that it names types that are, and not itself.
  void checkDeclared(const TypeDeclaration& declaration) const {
    if (partsOf(declaration.type).named.count(&declaration) != 0) {
      failAt(declaration.position,
             "the type `" + declaration.name + "` is defined in terms of itself");
    }
  }

  /// Checks the Name `node`, which nothing binds, in a length of a type (`length`) or not; the
  /// definition it reads, if it is one.
  SurfaceId checkName(const SurfaceNode& node, bool length) {
    const std::string& name = node.text;
    switch (meaningOf(node)) {
    case Meaning::Input:
    case Meaning::State:
    case Meaning::Constant:
      return -1;
    case Meaning::Definition: {
      const SurfaceId id = definitionNamed(node.module, name);
      checkRead(node, id);
      return id;
    }
    case Meaning::Module:
      fail(node, "`" + name + "` is a module; its definitions are read as " + name + ".name");
    case Meaning::Dataset:
      failDataset(node, name, datasetNamed(node.module, name));
    case Meaning::Function:
      fail(node, "`" + name + "` is a function and must be called");
    case Meaning::Nothing:
      break;
    }
    if (length) {
      fail(node,
           "`" + name +
               "` is not declared; a length that the argument gives is its name alone, `number[" +
               name + "]`, in the type of a parameter");
    }
    if (node.module != 0) {
      fail(node,
           "a definition of a library reads its parameters, the definitions of its module and "
           "constants, and `" +
               name + "` is none of them");
    }
    undeclared_.push_back(&node);
    return -1;
  }

  /// Fails for `node`, which reads the dataset `dataset` of the name `name` as a value.
  [[noreturn]] void
      failDataset(const SurfaceNode& node, const std::string& name, std::size_t dataset) const {
    if (parsed_.grids[dataset].kind == "cells") {
      fail(node,
           "`" + name +
               "` is a dataset of a value per cell of the mesh; a component of it is read as " +
               name + ".c");
    }
    fail(node,
         "`" + name + "` is a dataset; a component of it is sampled as " + name +
             ".c(x, y, z), all of them as " + name + "(x, y, z)");
  }

  /// Fails for the names that are nothing and may be inputs the module does not declare.
  [[noreturn]] void failUndeclared() const {
    std::vector<std::string> names;
    for (const SurfaceNode* node : undeclared_) {
      if (std::find(names.begin(), names.end(), node->text) == names.end()) {
        names.push_back(node->text);
      }
    }
    std::string list;
    for (const auto& name : names) {
      list += (list.empty() ? "" : ", ") + name;
    }
    const bool functions = std::any_of(parsed_.exports.begin(),
                                       parsed_.exports.end(),
                                       [&](SurfaceId id) { return !surface_[id].params.empty(); });
    fail(*undeclared_.front(),
         "`" + names.front() + "` is not declared; " +
             (functions ? "the inputs of this module are the parameters of its outputs, which a "
                          "definition reads as parameters of its own"
                        : "a module declares its inputs, as `in " + list + "`"));
  }

  /// Fails for `node`, which gives a function `arguments` arguments, and not the `expected` it
  /// takes.
  [[noreturn]] void
      failCount(const SurfaceNode& node, std::size_t expected, std::size_t arguments) const {
    fail(node,
         "`" + node.text + "` expects " + std::to_string(expected) + " argument" +
             (expected == 1 ? "" : "s") + ", got " + std::to_string(arguments));
  }

  /// Fails for the Call `node` of `prefix.c`, where `prefix` is a value, or a function
  /// (`function`).
  [[noreturn]] void
      failCallOfField(const SurfaceNode& node, const std::string& prefix, bool function) const {
    fail(node,
         "`" + prefix + "` is a " + (function ? "function" : "value") + " here, so `" + node.text +
             "` is no function" +
             (function ? "; a field of its value is `" + prefix + "(...)" +
                             node.text.substr(prefix.size()) + "`"
                       : ""));
  }

  /// Checks that the definition `id`, which `node` reads without a call, has no parameters.
  void checkRead(const SurfaceNode& node, SurfaceId id) const {
    if (!surface_[id].params.empty()) {
      failCount(node, surface_[id].params.size(), 0);
    }
  }

  /// The parameter of `definition` that the argument `i` of the Call `node` is for, which
  /// checkArguments() has checked.
  [[nodiscard]] static std::size_t
      parameterOf(const SurfaceNode& node, const SurfaceNode& definition, std::size_t i) {
    const std::size_t byPosition = node.args.size() - node.params.size();
    if (i < byPosition) {
      return i;
    }
    const auto& params = definition.params;
    return static_cast<std::size_t>(
        std::find(params.begin(), params.end(), node.params[i - byPosition]) - params.begin());
  }

  /// How many values a function of the signature `signature` takes.
  [[nodiscard]] std::size_t takenBy(TypeId signature) const {
    return surface_.type(signature).items.size() - 1;
  }

  /// The signature `id` as a message gives it: `(number[n], number) -> number[n]`.
  [[nodiscard]] std::string spelled(TypeId id) {
    const auto& items = surface_.type(id).items;
    std::string text = "(";
    for (std::size_t i = 0; i + 1 < items.size(); ++i) {
      text += (i == 0 ? "" : ", ") + typeOf(items[i], nullptr, false).name;
    }
    return text + ") -> " + typeOf(items.back(), nullptr, false).name;
  }

  /// The name `id` is, `f` or `lib.f`, as a Name of all of it where its first part stands; or
  /// nothing, where it is none.
  [[nodiscard]] std::optional<SurfaceNode> dotted(SurfaceId id) const {
    std::string fields;
    const SurfaceNode* node = &surface_[id];
    while (node->kind == SurfaceKind::Field) {
      fields.insert(0, "." + node->text);
      node = &surface_[node->a];
    }
    if (node->kind != SurfaceKind::Name) {
      return std::nullopt;
    }
    SurfaceNode name = *node;
    name.text += fields;
    return name;
  }

  /// How many arguments the function `name` of the language takes, at least and at most.
  [[nodiscard]] static std::pair<std::size_t, std::size_t> argumentsOf(const std::string& name) {
    constexpr std::size_t Any = std::numeric_limits<std::size_t>::max();
    if (name == "min" || name == "max" || name == "median") {
      return {1, Any};
    }
    if (name == "percentile") {
      return {2, Any};
    }
    std::size_t count = SwappedComparisons.count(name) != 0 ? 2 : 1;
    if (const auto intrinsic = Intrinsics.find(name); intrinsic != Intrinsics.end()) {
      count = intrinsic->second;
    } else if (const auto builtin = Builtins.find(name); builtin != Builtins.end()) {
      count = static_cast<std::size_t>(arity(builtin->second));
    }
    return {count, count};
  }

  /// Whether the type `id` is one of a value the program fixes.
  [[nodiscard]] bool isFixedType(TypeId id) const {
    return id != NoType && surface_.type(id).kind == TypeExpression::Kind::Fixed;
  }

  /// Checks the argument `id` for the parameter `param` of the definition `taker`, which takes a
  /// function: that it is the name of one that takes as many values, that takes no function itself
  /// and keeps no state. What the name is bound to where it stands, `names`, and the definition it
  /// is, if it is one, also of a module.
  [[nodiscard]] Bound
      checkGiven(SurfaceId id, const NamesPointer& names, SurfaceId taker, std::size_t param) {
    const TypeId signature = signatureOf(taker, param);
    const std::string takes = "the parameter `" + surface_[taker].params[param] + "` of `" +
                              surface_[taker].text + "` takes a function, `" + spelled(signature) +
                              "`";
    const auto name = dotted(id);
    if (!name.has_value()) {
      fail(surface_[id], takes + ", which is given by its name");
    }
    const auto noFunction = [&]() { fail(*name, takes + ", and `" + name->text + "` is none"); };
    const std::size_t count = takenBy(signature);
    // the function takes `least` to `most` values, those fixed of which `isFixed` tells
    const auto fits = [&](std::size_t least, std::size_t most, const auto& isFixed) {
      if (count < least || count > most) {
        fail(*name,
             takes + ", and `" + name->text + "` takes " + (least == most ? "" : "at least ") +
                 std::to_string(count < least ? least : most) + " argument" +
                 (least == 1 ? "" : "s"));
      }
      for (std::size_t i = 0; i < count; ++i) {
        if (isFixed(i) && !isFixedType(surface_.type(signature).items[i])) {
          fail(*name,
               takes + ", and the argument " + std::to_string(i + 1) + " of `" + name->text +
                   "` is a value the program fixes, which the signature does not say");
        }
      }
    };
    const auto fitsDefinition = [&](SurfaceId definition) {
      const SurfaceNode& function = surface_[definition];
      if (function.params.empty()) {
        noFunction();
      }
      if (function.stateful) {
        fail(*name,
             takes + " without a state, and `" + name->text +
                 "` keeps one per call: a definition that calls its argument twice would have two "
                 "of them. Give the first value of the state and a function of its step instead");
      }
      for (std::size_t i = 0; i < function.params.size(); ++i) {
        if (signatureOf(definition, i) != NoType) {
          fail(*name, takes + " of values, and `" + name->text + "` takes a function itself");
        }
      }
      fits(function.params.size(), function.params.size(), [&](std::size_t i) {
        return isFixedType(function.paramTypes[i]);
      });
    };
    const auto fitsLanguage = [&]() {
      const auto [least, most] = argumentsOf(name->text);
      fits(least, most, [](std::size_t) { return false; });
    };
    const std::string prefix = name->text.substr(0, name->text.find('.'));
    if (prefix != name->text && bound(names, prefix).scope != nullptr) {
      noFunction();
    }
    if (const Bound known = bound(names, name->text); known.scope != nullptr) {
      if (known.signature != NoType) {
        const auto& own = surface_.type(known.signature).items;
        fits(own.size() - 1, own.size() - 1, [&](std::size_t i) { return isFixedType(own[i]); });
        return {};
      }
      if (known.definition >= 0 && !surface_[known.definition].params.empty()) {
        fitsDefinition(known.definition);
        return known;
      }
      if (!isCalledFunction(name->text)) {
        noFunction();
      }
      fitsLanguage();
      return {};
    }
    const Callee callee = calleeOf(*name);
    switch (callee.kind) {
    case Callee::Kind::Definition:
      fitsDefinition(callee.definition);
      return {.scope = nullptr, .definition = callee.definition, .signature = NoType};
    case Callee::Kind::Component:
    case Callee::Kind::Dataset:
      if (parsed_.grids[callee.component.dataset].kind == "cells") {
        noFunction();
      }
      fits(1, static_cast<std::size_t>(MaxLookupDimension), [](std::size_t) { return false; });
      return {};
    case Callee::Kind::Language:
      fitsLanguage();
      return {};
    case Callee::Kind::Nothing:
      break;
    }
    noFunction();
    return {};
  }

  /// Checks that the Call `node` gives the definition `id` an argument for every parameter, by
  /// position or by name, and no other.
  void checkArguments(const SurfaceNode& node, SurfaceId id) const {
    const SurfaceNode& definition = surface_[id];
    const auto& params = definition.params;
    const std::size_t byPosition = node.args.size() - node.params.size();
    if (byPosition > params.size() || (node.params.empty() && byPosition != params.size())) {
      failCount(node, params.size(), node.args.size());
    }
    for (const auto& name : node.params) {
      const auto place = std::find(params.begin(), params.end(), name);
      if (place == params.end()) {
        std::string list;
        for (const auto& param : params) {
          list += (list.empty() ? "" : ", ") + param;
        }
        fail(node,
             "`" + node.text + "` has no parameter `" + name + "`; it has " +
                 (list.empty() ? "none" : list));
      }
      if (static_cast<std::size_t>(place - params.begin()) < byPosition) {
        fail(node, "the parameter `" + name + "` of `" + node.text + "` is given twice");
      }
    }
    for (std::size_t i = byPosition; i < params.size(); ++i) {
      if (std::find(node.params.begin(), node.params.end(), params[i]) == node.params.end()) {
        fail(node,
             "the call of `" + node.text + "` does not give its parameter `" + params[i] + "`");
      }
    }
  }

  /// Checks that the Call `node`, of no definition, gives no argument by name.
  void checkByPosition(const SurfaceNode& node) const {
    if (!node.params.empty()) {
      fail(node,
           "`" + node.text + "` takes its arguments by position, and none by a name, as `" +
               node.params.front() + "`");
    }
  }

  /// The value of a module that the Field `node` of the name `base` of the module reads.
  [[nodiscard]] SurfaceId checkImported(const SurfaceNode& node, const SurfaceNode& base) const {
    const std::string name = base.text + "." + node.text;
    const SurfaceId id = definitionNamed(node.module, name);
    if (id < 0) {
      if (const auto dataset = datasetNamed(node.module, name); dataset != NoDataset) {
        failDataset(node, name, dataset);
      }
      fail(node, "the module `" + base.text + "` has no definition `" + node.text + "`");
    }
    checkRead(node, id);
    return id;
  }

  /// Checks that the dataset of `component` has it, which `node` reads as `sample`, with
  /// coordinates or without.
  void checkComponent(const SurfaceNode& node,
                      const std::string& sample,
                      const Component& component,
                      bool coordinates) const {
    const GridDeclaration& dataset = parsed_.grids[component.dataset];
    const std::string name = sample.substr(0, sample.rfind('.'));
    if (component.component < 0) {
      std::string list;
      for (const auto& each : dataset.components) {
        list += (list.empty() ? "" : ", ") + each;
      }
      fail(node,
           "the dataset `" + name + "` has no component `" + sample.substr(name.size() + 1) +
               "`; it has " + list);
    }
    if (dataset.kind == "cells" && coordinates) {
      fail(node,
           "the dataset `" + name +
               "` holds a value per cell of the mesh, read without coordinates, as " + sample);
    }
    if (dataset.kind != "cells" && !coordinates) {
      fail(node,
           "`" + sample + "` is a component of a dataset, sampled with coordinates: " + sample +
               "(x, y, z)");
    }
  }

  /// Checks what the Call `node` calls, whose name nothing binds; the definition, if it is one.
  [[nodiscard]] SurfaceId checkCall(const SurfaceNode& node) const {
    const Callee callee = calleeOf(node);
    switch (callee.kind) {
    case Callee::Kind::Definition:
      checkArguments(node, callee.definition);
      return callee.definition;
    case Callee::Kind::Component:
      checkComponent(node, node.text, callee.component, true);
      checkByPosition(node);
      return -1;
    case Callee::Kind::Dataset:
      checkByPosition(node);
      if (parsed_.grids[callee.component.dataset].kind == "cells") {
        fail(node,
             "the dataset `" + node.text +
                 "` holds a value per cell of the mesh, read without coordinates, a component as " +
                 node.text + ".c");
      }
      return -1;
    case Callee::Kind::Language:
      checkByPosition(node);
      return -1;
    case Callee::Kind::Nothing:
      break;
    }
    const auto dot = node.text.rfind('.');
    if (dot == std::string::npos) {
      fail(node, "unknown function `" + node.text + "`");
    }
    if (const auto component = componentNamed(node.module, node.text);
        component.dataset != NoDataset) {
      checkComponent(node, node.text, component, true); // which it has not
    }
    const std::string prefix = node.text.substr(0, dot);
    if (importsAs(node.module, prefix)) {
      fail(node,
           "the module `" + prefix + "` has no definition `" + node.text.substr(dot + 1) + "`");
    }
    fail(node, "`" + prefix + "` is no dataset, so `" + node.text + "` samples nothing");
  }

  [[noreturn]] void fail(const SurfaceNode& node, const std::string& message) const {
    failAt(node.position, message);
  }

  [[nodiscard]] static bool isComparisonOrLogic(const std::string& op) {
    return op == "<" || op == "<=" || op == ">" || op == ">=" || op == "==" || op == "!=" ||
           op == "and" || op == "or";
  }

  /// What `of` gives for `node`, kept in `known`: for each node once, and for its operands
  /// `operandsOf` before it, which `of` finds in `known`. Without recursion, as nodes may be
  /// chained as long as a module likes, and share their operands at every link.
  template <typename T, typename OperandsOf, typename Of>
  T foundOnce(std::unordered_map<NodeId, T>& known,
              NodeId node,
              const OperandsOf& operandsOf,
              const Of& of) const {
    std::vector<NodeId> stack{node};
    while (!stack.empty()) {
      const NodeId next = stack.back();
      const std::size_t before = stack.size();
      if (known.count(next) == 0) {
        const Node& n = program_.arena()[next];
        for (const NodeId operand : operandsOf(n)) {
          if (operand != NoNode && known.count(operand) == 0) {
            stack.push_back(operand);
          }
        }
        if (stack.size() != before) {
          continue;
        }
        known.emplace(next, of(n));
      }
      stack.pop_back();
    }
    return known.at(node);
  }

  public:
  /// Whether `node` is a truth value, 1 or 0: a comparison, a logical operation, or a choice
  /// between such.
  [[nodiscard]] bool isTruthValue(NodeId node) {
    const auto chosen = [](const Node& n) -> std::array<NodeId, 2> {
      if (isGuarded(n)) {
        return {n.a, NoNode};
      }
      return n.kind == Kind::PW && n.fn == Fn::Select ? std::array<NodeId, 2>{n.b, n.c}
                                                      : std::array<NodeId, 2>{NoNode, NoNode};
    };
    return foundOnce(truthValues_, node, chosen, [&](const Node& n) {
      if (n.kind == Kind::Const) {
        return n.value == 0.0 || n.value == 1.0;
      }
      if (n.kind != Kind::PW) {
        return false;
      }
      switch (n.fn) {
      case Fn::Lt:
      case Fn::Le:
      case Fn::Eq:
      case Fn::And:
      case Fn::Or:
        return true;
      case Fn::Select:
        return truthValues_.at(n.b) && truthValues_.at(n.c);
      case Fn::Fma: // isGuarded()
        return truthValues_.at(n.a);
      default:
        return false;
      }
    });
  }

  private:
  /// A comparison of `a` and `b`, as lt, le and eq: `a > b` is `b < a`, `a != b` is not `a == b`.
  /// `a and b` and `a or b` are what land and lor give, where `b` decides only: `b` as a truth
  /// value where `a` is true, else 0; 1 where `a` is true, else `b` as a truth value -- a select,
  /// so that a value `b` alone reads is used only where it decides.
  Value comparisonOrLogic(const SurfaceNode& at, Value a, Value b) {
    auto& arena = program_.arena();
    const std::string what = "`" + at.text + "`";
    const auto& op = at.text;
    if (op == "<" || op == "<=" || op == ">" || op == ">=") {
      const Fn fn = op == "<" || op == ">" ? Fn::Lt : Fn::Le;
      const bool swapped = op == ">" || op == ">=";
      return pointwise(at, what, fn, {swapped ? b : a, swapped ? a : b});
    }
    if (op == "==" || op == "!=") {
      return leafwise(at, what, {a, b}, [&](const std::vector<NodeId>& n) {
        const NodeId equal = arena.pw(Fn::Eq, n[0], n[1]);
        return op == "==" ? equal : arena.pw(Fn::Eq, equal, arena.konst(0.0));
      });
    }
    // b as a truth value: 1 where it is true (a NaN too), else 0
    const auto truth = [&](NodeId node) {
      return isTruthValue(node) ? node : arena.pw(Fn::Or, node, arena.konst(0.0));
    };
    return leafwise(at, what, {a, b}, [&](const std::vector<NodeId>& n) {
      return op == "and" ? choice(n[0], truth(n[1]), arena.konst(0.0))
                         : choice(n[0], arena.konst(1.0), truth(n[1]));
    });
  }

  /// `a` where `condition` is true, else `b`: the one of them, where the program fixes the
  /// condition, and else a select. A NaN is true, as in the select.
  NodeId choice(NodeId condition, NodeId a, NodeId b) {
    const auto fixed = fixedValueOf(condition);
    if (fixed.has_value()) {
      return *fixed != 0.0 ? a : b;
    }
    return program_.arena().pw(Fn::Select, condition, a, b);
  }

  /// What `a and b` or `a or b`, the Binary `node`, is by its first operand `a` alone: 0 where that
  /// is false, 1 where it is true, and the program fixes it. The second is no part of the program
  /// then, as the branch an `if` does not take.
  [[nodiscard]] std::optional<Value> decided(const SurfaceNode& node, const Value& a) {
    if ((node.text != "and" && node.text != "or") || !a.isNumber()) {
      return std::nullopt;
    }
    const auto fixed = fixedValueOf(a.node);
    if (!fixed.has_value() || (*fixed != 0.0) != (node.text == "or")) {
      return std::nullopt;
    }
    return Value::number(program_.arena().konst(node.text == "or" ? 1.0 : 0.0));
  }

  static Fn binaryFn(const std::string& op) {
    if (op == "+") {
      return Fn::Add;
    }
    if (op == "-") {
      return Fn::Sub;
    }
    if (op == "*") {
      return Fn::Mul;
    }
    if (op == "/") {
      return Fn::Div;
    }
    return Fn::Pow;
  }

  /// The datasets by their modules and names, and the names they have in the program: that of one
  /// that the module compiled declares, and with the qualifier of its module that of another,
  /// which nothing of the module compiled has.
  void declareDatasets() {
    std::set<std::string> taken = states_;
    for (const auto& input : parsed_.inputs) {
      taken.insert(input.name);
    }
    for (std::size_t g = 0; g < parsed_.grids.size(); ++g) {
      const GridDeclaration& grid = parsed_.grids[g];
      datasetNames_.emplace(std::pair(grid.module, grid.name), g);
      if (grid.module == 0) {
        taken.insert(grid.name);
      }
      datasets_.push_back({.name = grid.name, .grid = NoGrid});
    }
    for (std::size_t g = 0; g < parsed_.grids.size(); ++g) {
      const GridDeclaration& grid = parsed_.grids[g];
      if (grid.module == 0) {
        continue;
      }
      const std::string qualified =
          qualifiedBy(modules_[static_cast<std::size_t>(grid.module)].qualifier, grid.name);
      datasets_[g].name = qualified;
      for (int n = 2; !taken.insert(datasets_[g].name).second; ++n) {
        datasets_[g].name = qualified + "~" + std::to_string(n);
      }
    }
  }

  /// The grid of the program that the dataset `dataset` is: one of a module that is imported from
  /// its first sample on, so that the program has those it reads only.
  GridId gridOf(std::size_t dataset) {
    auto& [name, id] = datasets_[dataset];
    if (id != NoGrid) {
      return id;
    }
    const GridDeclaration& grid = parsed_.grids[dataset];
    // Grid.h is the contract; the surface vocabularies map onto it here.
    // `components` deliberately does NOT reach the desc: Grid.h declines to
    // carry a component-name table, because Kind::Lookup already holds a
    // resolved integer and a second name-resolution path is the defect class
    // this frontend exists to remove. The names stay in the declaration.
    //
    // GridDesc::boundary and GridDesc::timeAxis come from the form with attributes; the short
    // form clamps and has no time axis.
    auto spec = grid.spec();
    // relative to the directory of the file of the module, as easi and the parameter file have it
    if (spec.kind != "inline") {
      std::filesystem::path path(grid.file);
      const auto& directory = modules_[static_cast<std::size_t>(grid.module)].directory;
      if (path.is_relative() && !directory.empty()) {
        path = (std::filesystem::path(directory) / path).lexically_normal();
      }
      spec.path = path.string();
    }
    auto desc = reader::datafield::gridDescOf(spec);
    if (!reader::datafield::sampledAtCoordinates(desc.kind)) {
      // its input channels are named after it, `d.c`: two names of one file are two datasets
      desc.name = name;
    }
    // internGrid dedupes, so two outputs naming the same grid share a GridId
    // and the backend loads the file once. The names are what the core format prints, those of the
    // module compiled where it has the same grid
    const std::size_t before = program_.grids().size();
    id = program_.internGrid(desc);
    if (grid.module == 0 || program_.grids().size() != before) {
      program_.nameGrid(id, GridNames{.name = name, .components = grid.components});
    }
    return id;
  }

  /// The coordinates `args` of a sample of the dataset `dataset` that `node` takes: as many as the
  /// IR allows, and its time axis among them.
  [[nodiscard]] std::vector<NodeId> coordinatesOf(const SurfaceNode& node,
                                                  std::size_t dataset,
                                                  const std::vector<Value>& args) const {
    if (args.empty() || args.size() > static_cast<std::size_t>(MaxLookupDimension)) {
      fail(node,
           "`" + node.text + "`: sampled with " + std::to_string(args.size()) +
               " coordinates, the IR allows 1.." + std::to_string(MaxLookupDimension));
    }
    const auto& timeAxis = parsed_.grids[dataset].timeAxis;
    if (timeAxis.has_value() && static_cast<std::size_t>(*timeAxis) >= args.size()) {
      fail(node,
           "`" + node.text + "`: sampled with " + std::to_string(args.size()) +
               " coordinates, but axis " + std::to_string(*timeAxis) + " is the time");
    }
    std::vector<NodeId> coords;
    coords.reserve(args.size());
    for (std::size_t i = 0; i < args.size(); ++i) {
      // a function given for a parameter is sampled where its name is, without the arguments
      const SurfaceNode& at = i < node.args.size() ? surface_[node.args[i]] : node;
      coords.push_back(numberOf(at, args[i], "a coordinate of a sample"));
    }
    return coords;
  }

  /// The component `component` of a dataset at the coordinates `args`.
  [[nodiscard]] Value sampleOf(const SurfaceNode& node,
                               const Component& component,
                               const std::vector<Value>& args) {
    const auto coords = coordinatesOf(node, component.dataset, args);
    return Value::number(
        program_.arena().lookup(gridOf(component.dataset), component.component, coords));
  }

  /// The number `value` is, of `at`; `what` is it, for a message.
  NodeId numberOf(const SurfaceNode& at, const Value& value, const std::string& what) const {
    if (!value.isNumber()) {
      fail(at, what + " is a number, not " + described(value));
    }
    return value.node;
  }

  /// `op` of the numbers of `args`, leaf by leaf: a number with every number of a record or an
  /// array, records field by field (those of the same names, in the order of the first), arrays
  /// element by element (those of the same length). `what` names the operation for a message.
  Value leafwise(const SurfaceNode& at,
                 const std::string& what,
                 const std::vector<Value>& args,
                 const std::function<NodeId(const std::vector<NodeId>&)>& op) {
    const Value* form = nullptr;
    for (const auto& arg : args) {
      if (!arg.isNumber()) {
        form = &arg;
        break;
      }
    }
    if (form == nullptr) {
      std::vector<NodeId> nodes;
      nodes.reserve(args.size());
      for (const auto& arg : args) {
        nodes.push_back(arg.node);
      }
      return Value::number(op(nodes));
    }
    std::vector<Value> items;
    items.reserve(form->items().size());
    for (std::size_t i = 0; i < form->items().size(); ++i) {
      std::vector<Value> parts;
      parts.reserve(args.size());
      for (const auto& arg : args) {
        if (arg.isNumber()) {
          parts.push_back(arg);
          continue;
        }
        const Value* part = nullptr;
        if (arg.shape == form->shape && arg.items().size() == form->items().size()) {
          part = arg.shape == Value::Shape::Array ? &arg.items()[i] : arg.field(form->names()[i]);
        }
        if (part == nullptr) {
          fail(at,
               "the operands of " + what + " do not fit: " + described(*form) + " and " +
                   described(arg));
        }
        parts.push_back(*part);
      }
      items.push_back(leafwise(at, what, parts, op));
    }
    return Value::like(*form, std::move(items));
  }

  /// The operation `fn` of `args`, leaf by leaf.
  Value pointwise(const SurfaceNode& at, const std::string& what, Fn fn, std::vector<Value> args) {
    return leafwise(at, what, args, [&](const std::vector<NodeId>& n) {
      auto& arena = program_.arena();
      return n.size() == 1   ? arena.pw(fn, n[0])
             : n.size() == 2 ? arena.pw(fn, n[0], n[1])
                             : arena.pw(fn, n[0], n[1], n[2]);
    });
  }

  /// The value of `node`, in binary64, where the program fixes it: a number, or what the exact and
  /// the IEEE operations, the comparisons and the choices make of such. Or nothing, where it
  /// depends on the point, or on a math library (isElementary()), as the form of a program must
  /// not, or where a check of the point guards it.
  [[nodiscard]] std::optional<double> fixedValueOf(NodeId node) {
    const auto operands = [&](const Node& n) {
      std::vector<NodeId> nodes;
      if ((n.kind == Kind::PW && !isElementary(n.fn) && !isGuarded(n)) ||
          n.kind == Kind::Percentile) {
        nodes = {n.a, n.b, n.c};
        if (n.kind == Kind::Percentile) {
          const NodeId* values = program_.arena().args(n);
          nodes = {n.a};
          nodes.insert(nodes.end(), values, values + n.argCount);
        }
        nodes.erase(std::remove(nodes.begin(), nodes.end(), NoNode), nodes.end());
      }
      return nodes;
    };
    return foundOnce(fixedValues_, node, operands, [&](const Node& n) -> std::optional<double> {
      if (n.kind == Kind::Const) {
        return n.value;
      }
      std::vector<double> values;
      for (const NodeId operand : operands(n)) {
        const auto value = fixedValues_.at(operand);
        if (!value.has_value()) {
          return std::nullopt;
        }
        values.push_back(*value);
      }
      if (values.empty()) {
        return std::nullopt;
      }
      return n.kind == Kind::Percentile
                 ? percentileOf(values.front(), values.data() + 1, values.size() - 1)
                 : applyPw(n.fn, values.data());
    });
  }

  /// Whether the program fixes every number of `value`.
  [[nodiscard]] bool isFixed(const Value& value) {
    std::vector<NodeId> leaves;
    leavesOf(value, leaves);
    return std::all_of(
        leaves.begin(), leaves.end(), [&](NodeId leaf) { return fixedValueOf(leaf).has_value(); });
  }

  /// What `value` is, which the program does not fix, for a message: a value of the point, or else
  /// what an elementary function or a conversion gives.
  [[nodiscard]] std::string unfixed(const Value& value) {
    std::string what = "a converted one";
    std::vector<NodeId> stack;
    leavesOf(value, stack);
    for (NodeId leaf : stack) {
      bool guarded = false;
      while (isGuarded(program_.arena()[leaf])) {
        leaf = program_.arena()[leaf].a;
        guarded = true;
      }
      if (guarded && fixedValueOf(leaf).has_value()) {
        return "one that a check of the point guards";
      }
    }
    std::unordered_set<NodeId> seen(stack.begin(), stack.end());
    while (!stack.empty()) {
      const NodeId id = stack.back();
      stack.pop_back();
      const Node& node = program_.arena()[id];
      if (node.kind == Kind::Field || node.kind == Kind::Lookup) {
        return "one of the point";
      }
      if (node.kind == Kind::PW && isElementary(node.fn)) {
        what = std::string("one of `") + name(node.fn) +
               "`, whose last bits depend on the math library";
      }
      for (const NodeId operand : program_.arena().children(id)) {
        if (seen.insert(operand).second) {
          stack.push_back(operand);
        }
      }
    }
    return what;
  }

  /// The whole number from `least` to `limit` - 1 that `value` of `at` is, which the program
  /// fixes; `what` is it, for a message.
  std::size_t wholeNumberOf(const SurfaceNode& at,
                            const Value& value,
                            std::size_t least,
                            std::size_t limit,
                            const std::string& what) {
    const auto fixed = fixedValueOf(numberOf(at, value, what));
    if (!fixed.has_value()) {
      fail(at, what + " is a whole number the program fixes, not " + unfixed(value));
    }
    if (!(*fixed >= static_cast<double>(least) && *fixed < static_cast<double>(limit)) ||
        std::floor(*fixed) != *fixed) {
      fail(at,
           what + " is a whole number from " + std::to_string(least) + " to " +
               std::to_string(limit - 1) + ", not " + shortest(*fixed));
    }
    return static_cast<std::size_t>(*fixed);
  }

  /// The numbers of the vector `value`, an array of numbers; `what` takes it.
  std::vector<NodeId>
      vectorOf(const SurfaceNode& at, const std::string& what, const Value& value) const {
    std::vector<NodeId> numbers;
    if (value.shape == Value::Shape::Array) {
      for (const auto& item : value.items()) {
        if (!item.isNumber()) {
          numbers.clear();
          break;
        }
        numbers.push_back(item.node);
      }
    }
    if (numbers.empty()) {
      fail(at, what + " takes a vector, an array of numbers, not " + described(value));
    }
    return numbers;
  }

  /// The rows of the matrix `value`, an array of vectors of one length; `what` takes it.
  std::vector<std::vector<NodeId>>
      matrixOf(const SurfaceNode& at, const std::string& what, const Value& value) const {
    const auto refused = [&]() {
      fail(at,
           what + " takes a matrix, an array of arrays of numbers of one length, not " +
               described(value));
    };
    if (value.shape != Value::Shape::Array) {
      refused();
    }
    std::vector<std::vector<NodeId>> rows;
    for (const auto& item : value.items()) {
      if (item.shape != Value::Shape::Array) {
        refused();
      }
      rows.push_back(vectorOf(at, what, item));
      if (rows.back().size() != rows.front().size()) {
        refused();
      }
    }
    return rows;
  }

  static Value vectorValue(const std::vector<NodeId>& numbers) {
    std::vector<Value> items;
    items.reserve(numbers.size());
    for (const NodeId number : numbers) {
      items.push_back(Value::number(number));
    }
    return Value::array(std::move(items));
  }

  static Value matrixValue(const std::vector<std::vector<NodeId>>& rows) {
    std::vector<Value> items;
    items.reserve(rows.size());
    for (const auto& row : rows) {
      items.push_back(vectorValue(row));
    }
    return Value::array(std::move(items));
  }

  /// a[0] b[0] + a[1] b[1] + ..., summed in that order.
  NodeId dotOf(const std::vector<NodeId>& a, const std::vector<NodeId>& b) {
    auto& arena = program_.arena();
    NodeId sum = arena.pw(Fn::Mul, a[0], b[0]);
    for (std::size_t i = 1; i < a.size(); ++i) {
      sum = arena.pw(Fn::Add, sum, arena.pw(Fn::Mul, a[i], b[i]));
    }
    return sum;
  }

  /// The elements of the array `array` folded by `fn` from the first on, leaf by leaf.
  Value folded(const SurfaceNode& at, const std::string& what, const Value& array, Fn fn) {
    if (array.shape != Value::Shape::Array) {
      fail(at, what + " takes an array, not " + described(array));
    }
    Value acc = array.items().front();
    for (std::size_t i = 1; i < array.items().size(); ++i) {
      acc = pointwise(at, what, fn, {acc, array.items()[i]});
    }
    return acc;
  }

  /// matmul(a, b): of matrices, or of a matrix and a vector, a vector on the left a row and on
  /// the right a column; each element a dot product.
  Value matmulOf(const SurfaceNode& at, const std::string& what, const Value& a, const Value& b) {
    // a matrix or a vector on either side: a vector on the left is a row, on the right a column
    const auto isMatrix = [](const Value& value) {
      return value.shape == Value::Shape::Array && !value.items().empty() &&
             value.items().front().shape == Value::Shape::Array;
    };
    const bool leftMatrix = isMatrix(a);
    const bool rightMatrix = isMatrix(b);
    if (!leftMatrix && !rightMatrix) {
      fail(at, what + " of two vectors: their product is dot(a, b)");
    }
    const auto left = leftMatrix ? matrixOf(at, what, a)
                                 : std::vector<std::vector<NodeId>>{vectorOf(at, what, a)};
    std::vector<std::vector<NodeId>> right;
    if (rightMatrix) {
      right = matrixOf(at, what, b);
    } else {
      for (const NodeId element : vectorOf(at, what, b)) {
        right.push_back({element});
      }
    }
    if (left.front().size() != right.size()) {
      fail(at,
           what + " of a " + std::to_string(left.size()) + " by " +
               std::to_string(left.front().size()) + " and a " + std::to_string(right.size()) +
               " by " + std::to_string(right.front().size()) + " operand");
    }
    std::vector<std::vector<NodeId>> product(left.size());
    for (std::size_t i = 0; i < left.size(); ++i) {
      for (std::size_t j = 0; j < right.front().size(); ++j) {
        std::vector<NodeId> column;
        for (const auto& row : right) {
          column.push_back(row[j]);
        }
        product[i].push_back(dotOf(left[i], column));
      }
    }
    if (!rightMatrix) {
      std::vector<NodeId> vector;
      for (const auto& row : product) {
        vector.push_back(row.front());
      }
      return vectorValue(vector);
    }
    return leftMatrix ? matrixValue(product) : vectorValue(product.front());
  }

  /// percentile(p, values...) and median(values...), the percentile 50: of numbers, or of the
  /// elements of one array of numbers (Kind::Percentile).
  Value percentileValue(const SurfaceNode& node,
                        const std::string& what,
                        const std::vector<Value>& args) {
    auto& arena = program_.arena();
    const bool median = node.text == "median";
    const std::size_t first = median ? 0 : 1;
    const std::string takes =
        what + " takes " + (median ? "" : "the percentile and ") + "numbers, or one array of them";
    if (args.size() <= first) {
      fail(node, takes);
    }
    if (!median && !args[0].isNumber()) {
      fail(node, "the percentile of " + what + " is a number, not " + described(args[0]));
    }
    const NodeId p = median ? arena.konst(50.0) : args[0].node;
    const bool array = args.size() == first + 1 && args[first].shape == Value::Shape::Array;
    const std::vector<Value> values(array ? args[first].items().begin() : args.begin() + first,
                                    array ? args[first].items().end() : args.end());
    std::vector<NodeId> nodes;
    for (const auto& value : values) {
      if (!value.isNumber()) {
        fail(node, takes + ", not " + (array ? described(args[first]) : described(value)));
      }
      nodes.push_back(value.node);
    }
    if (nodes.empty() || nodes.size() > static_cast<std::size_t>(MaxPercentileValues)) {
      fail(node,
           what + " takes 1 to " + std::to_string(MaxPercentileValues) + " values, not " +
               std::to_string(nodes.size()));
    }
    return Value::number(arena.percentile(p, nodes));
  }

  /// The intrinsic of arrays `node` calls (Intrinsics), of the values `args`.
  Value intrinsic(const SurfaceNode& node, const std::vector<Value>& args) {
    auto& arena = program_.arena();
    const std::string& name = node.text;
    const std::string what = "`" + name + "`";
    if (name == "sum") {
      return folded(node, what, args[0], Fn::Add);
    }
    if (name == "len") {
      if (args[0].shape != Value::Shape::Array) {
        fail(node, what + " takes an array, not " + described(args[0]));
      }
      return Value::number(arena.konst(static_cast<double>(args[0].items().size())));
    }
    if (name == "range" || name == "eye") {
      const std::size_t n = wholeNumberOf(
          node, args[0], 1, (name == "range" ? MostRange : MostEye) + 1, "the argument of " + what);
      if (name == "range") {
        std::vector<Value> items;
        for (std::size_t i = 0; i < n; ++i) {
          items.push_back(Value::number(arena.konst(static_cast<double>(i))));
        }
        return Value::array(std::move(items));
      }
      std::vector<std::vector<NodeId>> rows(n, std::vector<NodeId>(n, arena.konst(0.0)));
      for (std::size_t i = 0; i < n; ++i) {
        rows[i][i] = arena.konst(1.0);
      }
      return matrixValue(rows);
    }
    if (name == "dot" || name == "cross") {
      const auto a = vectorOf(node, what, args[0]);
      const auto b = vectorOf(node, what, args[1]);
      if (a.size() != b.size() || (name == "cross" && a.size() != 3)) {
        fail(node,
             what + " takes two vectors of " + (name == "cross" ? "3" : "one length") + ", not " +
                 described(args[0]) + " and " + described(args[1]));
      }
      if (name == "dot") {
        return Value::number(dotOf(a, b));
      }
      const auto term = [&](std::size_t i, std::size_t j) {
        return arena.pw(Fn::Sub, arena.pw(Fn::Mul, a[i], b[j]), arena.pw(Fn::Mul, a[j], b[i]));
      };
      return vectorValue({term(1, 2), term(2, 0), term(0, 1)});
    }
    if (name == "norm") {
      const auto a = vectorOf(node, what, args[0]);
      return Value::number(arena.pw(Fn::Sqrt, dotOf(a, a)));
    }
    if (name == "matmul") {
      return matmulOf(node, what, args[0], args[1]);
    }
    // the intrinsics of a matrix
    const auto rows = matrixOf(node, what, args[0]);
    if (name == "transpose") {
      std::vector<std::vector<NodeId>> transposed(rows.front().size());
      for (const auto& row : rows) {
        for (std::size_t j = 0; j < row.size(); ++j) {
          transposed[j].push_back(row[j]);
        }
      }
      return matrixValue(transposed);
    }
    if (rows.size() != rows.front().size()) {
      fail(node,
           what + " takes a square matrix, not " + std::to_string(rows.size()) + " by " +
               std::to_string(rows.front().size()));
    }
    if (name == "trace") {
      NodeId sum = rows[0][0];
      for (std::size_t i = 1; i < rows.size(); ++i) {
        sum = arena.pw(Fn::Add, sum, rows[i][i]);
      }
      return Value::number(sum);
    }
    // det: of 1 by 1 to 3 by 3, by the first row
    const auto mul = [&](NodeId a, NodeId b) { return arena.pw(Fn::Mul, a, b); };
    const auto sub = [&](NodeId a, NodeId b) { return arena.pw(Fn::Sub, a, b); };
    const auto& m = rows;
    switch (rows.size()) {
    case 1:
      return Value::number(m[0][0]);
    case 2:
      return Value::number(sub(mul(m[0][0], m[1][1]), mul(m[0][1], m[1][0])));
    case 3: {
      const NodeId minor0 = sub(mul(m[1][1], m[2][2]), mul(m[1][2], m[2][1]));
      const NodeId minor1 = sub(mul(m[1][0], m[2][2]), mul(m[1][2], m[2][0]));
      const NodeId minor2 = sub(mul(m[1][0], m[2][1]), mul(m[1][1], m[2][0]));
      return Value::number(
          arena.pw(Fn::Add, sub(mul(m[0][0], minor0), mul(m[0][1], minor1)), mul(m[0][2], minor2)));
    }
    default:
      fail(node,
           what + " takes a matrix of 1 by 1 to 3 by 3, not " + std::to_string(rows.size()) +
               " by " + std::to_string(rows.size()));
    }
  }

  /// The numbers of a value, in its order, and its form ("n", "{rho:n}", "[n,n]"): what a call
  /// of a definition depends on.
  static void keyOf(const Value& value, std::vector<NodeId>& leaves, std::string& form) {
    switch (value.shape) {
    case Value::Shape::Number:
      leaves.push_back(value.node);
      form += 'n';
      return;
    case Value::Shape::Record:
      form += '{';
      for (std::size_t i = 0; i < value.items().size(); ++i) {
        form += value.names()[i] + ':';
        keyOf(value.items()[i], leaves, form);
        form += ',';
      }
      form += '}';
      return;
    case Value::Shape::Array:
      form += '[';
      for (const auto& item : value.items()) {
        keyOf(item, leaves, form);
        form += ',';
      }
      form += ']';
      return;
    }
  }

  /// The form of the values of `type`, with the lengths in it: "{rho:n,}", "[3:n]".
  static void keyOf(const Type& type, std::string& form) {
    form += type.fixed ? "=" : "";
    switch (type.kind) {
    case Type::Kind::Number:
      form += 'n';
      return;
    case Type::Kind::Any:
      form += '*';
      return;
    case Type::Kind::Array:
      // the length that every call binds has its name, in that of the type
      form += '[' + (type.length == 0 ? type.name : std::to_string(type.length)) + ':';
      keyOf(type.items.front(), form);
      form += ']';
      return;
    case Type::Kind::Record:
      form += '{';
      for (std::size_t i = 0; i < type.names.size(); ++i) {
        form += type.names[i] + ':';
        keyOf(type.items[i], form);
        form += ',';
      }
      form += '}';
      return;
    }
  }

  /// Fails at `position`, in the evaluation of a call, or of none (callAround()).
  [[noreturn]] void failAt(int position, const std::string& message) const {
    throw SderivError("resolve", message, position, callAround(position));
  }

  /// The innermost call of the module compiled whose value is evaluated, not the one at `position`
  /// itself: so what a message says of a function names where it is called, and of one of a module
  /// that is imported what leads there.
  [[nodiscard]] SderivError::Call callAround(int position) const {
    for (auto site = sites_.rbegin(); site != sites_.rend(); ++site) {
      if (site->function != nullptr && site->node->module == 0 &&
          site->node->position != position) {
        return {.function = *site->function, .position = site->node->position};
      }
    }
    return {};
  }

  /// The positions of the calls of the module compiled whose values are evaluated, the innermost
  /// first.
  [[nodiscard]] std::vector<int> callsAround() const {
    std::vector<int> positions;
    for (auto site = sites_.rbegin(); site != sites_.rend(); ++site) {
      if (site->function != nullptr && site->node->module == 0) {
        positions.push_back(site->node->position);
      }
    }
    return positions;
  }

  /// The type `id`, the names of types replaced by what they stand for, and the lengths of arrays
  /// by their values in `scope` -- those of a type that a module declares outside of any -- or, not
  /// `measured`, or where nothing has bound one yet, by 0.
  [[nodiscard]] Type typeOf(TypeId id, Scope* scope, bool measured = true) {
    const TypeExpression& expression = surface_.type(id);
    Type type;
    switch (expression.kind) {
    case TypeExpression::Kind::Number:
      return type;
    case TypeExpression::Kind::Fixed:
      if (expression.items.empty()) {
        type.kind = Type::Kind::Any;
        type.name = "fixed";
      } else {
        type = typeOf(expression.items.front(), scope, measured);
        type.name = "fixed " + type.name;
      }
      type.fixed = true;
      return type;
    case TypeExpression::Kind::Record: {
      type.kind = Type::Kind::Record;
      type.names = expression.fields;
      type.name = "{";
      for (std::size_t i = 0; i < expression.fields.size(); ++i) {
        type.items.push_back(typeOf(expression.items[i], scope, measured));
        type.name += (i == 0 ? "" : ", ") + expression.fields[i];
      }
      type.name += "}";
      return type;
    }
    case TypeExpression::Kind::Array: {
      type.kind = Type::Kind::Array;
      type.items.push_back(typeOf(expression.items.front(), scope, measured));
      const auto [length, spelled] = lengthOf(expression.length, scope, measured);
      type.length = length;
      // the lengths from the outermost on, as in the source: number[3][4] is 3 arrays of 4
      const Type& item = type.items.front();
      const auto bracket = item.kind == Type::Kind::Array ? item.name.find('[') : std::string::npos;
      type.name = item.name.substr(0, bracket) + "[" + spelled + "]" +
                  (bracket == std::string::npos ? "" : item.name.substr(bracket));
      return type;
    }
    case TypeExpression::Kind::Name:
    case TypeExpression::Kind::Function: // of a parameter alone, whose arguments are none of these
      break;
    }
    if (const TypeDeclaration* declaration = declaredType(expression); declaration != nullptr) {
      type = typeOf(declaration->type, nullptr, measured);
      type.name = declaration->name;
      return type;
    }
    type.kind = Type::Kind::Record;
    type.names = builtinTypes_.at(expression.name);
    type.items.assign(type.names.size(), Type{});
    type.name = expression.name;
    return type;
  }

  /// The length `id` of an array in a type, as typeOf() takes it, and how a message gives it: `3`,
  /// or `n = 3`.
  [[nodiscard]] std::pair<std::size_t, std::string>
      lengthOf(SurfaceId id, Scope* scope, bool measured) {
    const SurfaceNode& node = surface_[id];
    if (node.kind == SurfaceKind::Num) {
      const auto length = static_cast<std::size_t>(node.number);
      return {length, std::to_string(length)};
    }
    const std::string name = node.kind == SurfaceKind::Name ? node.text : std::string();
    if (!measured) {
      return {0, name.empty() ? "..." : name};
    }
    if (isUnbound(node, scope)) {
      return {0, name};
    }
    const std::size_t length =
        wholeNumberOf(node, lower(id, scope), 1, MostRange + 1, "the length of an array");
    return {length, (name.empty() ? "" : name + " = ") + std::to_string(length)};
  }

  /// Whether the length `node` of an array is a name that is nothing in `scope`: one that the
  /// arguments bind (lengthsBound()).
  [[nodiscard]] bool isUnbound(const SurfaceNode& node, Scope* scope) const {
    return node.kind == SurfaceKind::Name && scopeOf(scope, node.text) == nullptr &&
           meaningOf(node) == Meaning::Nothing;
  }

  /// Binds the lengths in the type `id` that are names of nothing else in `scope` to those of
  /// `value`. Each is bound by the first array of that length, and conformed() compares the others,
  /// and refuses a value that has no array where the type has one.
  void bindLengths(TypeId id, const Value& value, Scope& scope) {
    if (id == NoType) {
      return;
    }
    const TypeExpression& type = surface_.type(id);
    if (type.kind == TypeExpression::Kind::Fixed && !type.items.empty()) {
      bindLengths(type.items.front(), value, scope);
    }
    if (type.kind == TypeExpression::Kind::Array && value.shape == Value::Shape::Array) {
      if (const SurfaceNode& length = surface_[type.length]; isUnbound(length, &scope)) {
        const auto count = static_cast<double>(value.items().size());
        scope.values.emplace(length.text, Value::number(program_.arena().konst(count)));
      }
      bindLengths(type.items.front(), value.items().front(), scope);
    }
    if (type.kind == TypeExpression::Kind::Record && value.shape == Value::Shape::Record) {
      for (std::size_t i = 0; i < type.fields.size(); ++i) {
        if (const Value* field = value.field(type.fields[i]); field != nullptr) {
          bindLengths(type.items[i], *field, scope);
        }
      }
    }
  }

  /// `value`, of `at`, as a value of `type`: checked, and of the fields of the type, in its order;
  /// a record may have more, which the value leaves out. `what` it is, for a message.
  Value conformed(const SurfaceNode& at,
                  const Value& value,
                  const Type& type,
                  const std::string& what) {
    const auto refuse = [&](const std::string& why) {
      fail(at, what + " is no `" + type.name + "`: " + why);
    };
    if (type.fixed && !isFixed(value)) {
      fail(at, what + " is a value the program fixes, not " + unfixed(value));
    }
    switch (type.kind) {
    case Type::Kind::Any:
      return value;
    case Type::Kind::Number:
      if (!value.isNumber()) {
        refuse("it is " + described(value));
      }
      return value;
    case Type::Kind::Array: {
      if (value.shape != Value::Shape::Array || value.items().size() != type.length) {
        refuse("it is " + described(value));
      }
      std::vector<Value> items;
      items.reserve(value.items().size());
      for (std::size_t i = 0; i < value.items().size(); ++i) {
        items.push_back(conformed(at,
                                  value.items()[i],
                                  type.items.front(),
                                  what + ", element " + std::to_string(i) + ","));
      }
      return Value::array(std::move(items));
    }
    case Type::Kind::Record:
      break;
    }
    if (value.shape != Value::Shape::Record) {
      refuse("it is " + described(value));
    }
    std::vector<Value> items;
    items.reserve(type.names.size());
    for (std::size_t i = 0; i < type.names.size(); ++i) {
      const Value* field = value.field(type.names[i]);
      if (field == nullptr) {
        refuse("it has no field `" + type.names[i] + "`");
      }
      items.push_back(
          conformed(at, *field, type.items[i], what + ", field " + type.names[i] + ","));
    }
    return Value::record(type.names, std::move(items));
  }

  /// The value of the input `name` of the module, of the type `type`: a number of the point, or a
  /// record of such, the inputs of the names of its fields.
  Value inputValue(const std::string& name, const Type& type) {
    if (type.kind == Type::Kind::Number) {
      return Value::number(program_.arena().field(name));
    }
    std::vector<Value> items;
    for (const auto& field : type.names) {
      items.push_back(Value::number(program_.arena().field(field)));
    }
    return Value::record(type.names, std::move(items));
  }

  /// `value`, of `at`, as a value of `type` in `scope` where that is one; `what` and `name` say
  /// what it is.
  [[gnu::noinline]] Value conformed(const SurfaceNode& at,
                                    Value value,
                                    TypeId type,
                                    Scope* scope,
                                    const char* what,
                                    const std::string& name = "") {
    return type == NoType ? value : conformed(at, value, typeOf(type, scope), what + name);
  }

  /// The value of the definition `definition` in `scope`, which has its parameters, as a value of
  /// its type where it gives one.
  Value definitionValue(const SurfaceNode& definition, Scope* scope) {
    return conformed(definition,
                     lower(definition.a, scope),
                     definition.type,
                     scope,
                     "the value of ",
                     definition.text);
  }

  /// The value of the definition `id` without parameters in `scope`, its states named after it.
  Value valueOfDefinition(SurfaceId id, Scope* scope) {
    const Path path(*this, labels_, id);
    return definitionValue(surface_[id], scope);
  }

  /// Evaluates the definition `id` of a module, which has no parameters, if it is not yet.
  void prepareOne(SurfaceId id) {
    if (lowered_.count(id) != 0 || failed_.count(id) != 0) {
      return;
    }
    const std::size_t before = kept_.size();
    try {
      lowered_.emplace(id, valueOfDefinition(id, nullptr));
    } catch (const SderivError&) {
      failed_.emplace(id, std::current_exception());
      forgetStates(before);
    }
  }

  /// The value of the definition `id` of a module, which has no parameters (prepare()).
  [[nodiscard]] const Value& definitionOfModule(SurfaceId id) const {
    if (const auto error = failed_.find(id); error != failed_.end()) {
      std::rethrow_exception(error->second);
    }
    return lowered_.at(id);
  }

  /// `value`, of `at`, in the shape `shape`, that of a first value, which is `first`: a number for
  /// a number, arrays of its lengths, and records of its fields, in its order. `what` it is, for a
  /// message.
  Value shaped(const SurfaceNode& at,
               const Value& value,
               const Value& shape,
               const std::string& what,
               const char* first) const {
    const auto misfit = [&]() {
      fail(at, what + " has the shape of its " + first + ", and " + described(value) + " has not");
    };
    if (value.shape != shape.shape) {
      misfit();
    }
    if (value.isNumber()) {
      return value;
    }
    if (value.items().size() != shape.items().size()) {
      misfit();
    }
    std::vector<Value> items;
    items.reserve(shape.items().size());
    for (std::size_t i = 0; i < shape.items().size(); ++i) {
      const Value* part =
          shape.shape == Value::Shape::Record ? value.field(shape.names()[i]) : &value.items()[i];
      if (part == nullptr) {
        misfit();
      }
      items.push_back(shaped(at, *part, shape.items()[i], what, first));
    }
    return Value::like(shape, std::move(items));
  }

  /// `value`, of `at`, as an initial value, whose numbers the program fixes. `what` it is, for a
  /// message.
  Value initialOf(const SurfaceNode& at, Value value, const std::string& what) {
    if (!isFixed(value)) {
      fail(at, what + " is a number the program fixes, not " + unfixed(value));
    }
    return value;
  }

  /// The value of the state `name` of the shape `shape`: its value of the previous call, a state of
  /// the program per number.
  Value stateValue(const Value& shape, const std::string& name) {
    if (shape.isNumber()) {
      return Value::number(program_.arena().field(name));
    }
    std::vector<Value> items;
    items.reserve(shape.items().size());
    for (std::size_t i = 0; i < shape.items().size(); ++i) {
      items.push_back(stateValue(shape.items()[i], partName(shape, name, i)));
    }
    return Value::like(shape, std::move(items));
  }

  /// How deep the evaluation nests at most, in an expression and through the definitions with
  /// parameters it calls, as the value of a call is evaluated where the call stands: far beyond
  /// what a module needs, and far from the end of a stack of 8 MB.
  static constexpr int MostDepth = 4096;

  /// A level of the evaluation: too deep a nesting is an error rather than the end of the stack.
  class Level {
public:
    Level(Lowering& lowering, const SurfaceNode& node) : depth_(lowering.depth_) {
      if (depth_ == MostDepth) {
        lowering.failTooDeep(node);
      }
      ++depth_;
    }
    ~Level() { --depth_; }
    Level(const Level&) = delete;
    Level(Level&&) = delete;
    Level& operator=(const Level&) = delete;
    Level& operator=(Level&&) = delete;

private:
    int& depth_;
  };

  /// What the names of the states evaluated while it lives start with: the names of the
  /// definitions, the fields and the calls on the way to them, and the elements of the arrays they
  /// are one of.
  class Path {
public:
    Path(Lowering& lowering, const std::string& label)
        : path_(lowering.path_), length_(path_.size()) {
      if (!label.empty()) {
        path_ += (path_.empty() ? "" : ".") + label;
      }
    }
    /// The label of `id` in `labels`, if it has one: what holds no state has none.
    Path(Lowering& lowering, const std::unordered_map<SurfaceId, std::string>& labels, SurfaceId id)
        : path_(lowering.path_), length_(path_.size()) {
      if (const auto label = labels.find(id); label != labels.end()) {
        path_ += (path_.empty() ? "" : ".") + label->second;
      }
    }
    Path(Lowering& lowering, std::size_t element) : path_(lowering.path_), length_(path_.size()) {
      path_ += "[" + std::to_string(element) + "]";
    }
    ~Path() { path_.resize(length_); }
    Path(const Path&) = delete;
    Path(Path&&) = delete;
    Path& operator=(const Path&) = delete;
    Path& operator=(Path&&) = delete;

private:
    std::string& path_;
    std::size_t length_;
  };

  /// The part of the program that a call, a loop or the like (SiteOf) makes: what it is, where it
  /// stands, the call of the module compiled that it is in, if in any, its nodes, from `begin` to
  /// before `end`, and how many operations of the program are among them.
  struct Share {
    std::string what;
    int position{-1};
    SderivError::Call call;
    NodeId begin{0};
    NodeId end{0};
    std::size_t operations{0};
  };

  /// Where a value is evaluated, while it lives, whose operations may be many: the call `node` of
  /// the function `function`, after its arguments, or, without one, a loop, a comprehension or a
  /// product of matrices.
  struct SiteOf {
    const SurfaceNode* node;
    const std::string* function;
  };
  class Site {
public:
    Site(Lowering& lowering, const SurfaceNode& node, const std::string* function)
        : lowering_(lowering), begin_(static_cast<NodeId>(lowering.program_.arena().size())) {
      lowering_.sites_.push_back({.node = &node, .function = function});
    }
    ~Site() {
      const auto end = static_cast<NodeId>(lowering_.program_.arena().size());
      if (static_cast<std::size_t>(end - begin_) >= UnusualOperations / 2) {
        lowering_.noteShare(begin_, end);
      }
      lowering_.sites_.pop_back();
    }
    Site(const Site&) = delete;
    Site(Site&&) = delete;
    Site& operator=(const Site&) = delete;
    Site& operator=(Site&&) = delete;

private:
    Lowering& lowering_;
    NodeId begin_;
  };

  /// Notes the nodes from `begin` to before `end` as those of the innermost site.
  void noteShare(NodeId begin, NodeId end) {
    const auto& [node, function] = sites_.back();
    std::string what = "the comprehension";
    if (function != nullptr) {
      what = "the call of `" + *function + "`";
    } else if (node->kind == SurfaceKind::Fold) {
      what = "the loop";
    } else if (node->kind == SurfaceKind::Binary) {
      what = "the product";
    }
    shares_.push_back({.what = std::move(what),
                       .position = node->position,
                       .call = callAround(node->position),
                       .begin = begin,
                       .end = end});
  }

  /// While it lives, what is evaluated is in a branch that the point chooses (failInBranch()).
  class Branch {
public:
    explicit Branch(Lowering& lowering, bool chosen) : branch_(lowering.branch_), before_(branch_) {
      branch_ = branch_ || chosen;
    }
    ~Branch() { branch_ = before_; }
    Branch(const Branch&) = delete;
    Branch(Branch&&) = delete;
    Branch& operator=(const Branch&) = delete;
    Branch& operator=(Branch&&) = delete;

private:
    bool& branch_;
    bool before_;
  };

  /// Fails for `node`, `what`, which keeps a state, where it is in a branch that the point chooses:
  /// it reads as one that is updated where the branch is taken, but a state is updated in every
  /// call.
  void failInBranch(const SurfaceNode& node, const std::string& what) const {
    if (branch_) {
      fail(node,
           what +
               " is in a branch that depends on the point, of an `if` or behind an `and` or "
               "`or`, and a state is updated in every call all the same: give it a `def` before, "
               "or put the `if` into the next value of the state");
    }
  }

  [[noreturn, gnu::noinline]] void failTooDeep(const SurfaceNode& node) const {
    fail(node,
         "the expression is nested deeper than " + std::to_string(MostDepth) +
             " levels, those of the definitions it calls included");
  }

  /// The value of the expression `id` in `scope`, or, where that is null, outside of any block,
  /// definition with parameters and comprehension. The kinds of expressions have functions of their
  /// own, which are not inlined, so that a level of the recursion takes the stack of its kind only.
  Value lower(SurfaceId id, Scope* scope) {
    const SurfaceNode& node = surface_[id];
    const Level level(*this, node);
    switch (node.kind) {
    case SurfaceKind::Num:
      return Value::number(program_.arena().konst(node.number));
    case SurfaceKind::Name:
      return valueOfName(node, scope);
    case SurfaceKind::Unary:
      return valueOfUnary(node, scope);
    case SurfaceKind::Binary:
      return valueOfBinary(id, scope);
    case SurfaceKind::Conditional:
      return valueOfConditional(node, scope);
    case SurfaceKind::Block:
      return valueOfBlock(id, scope);
    case SurfaceKind::Ascription:
      return conformed(node, lower(node.a, scope), node.type, scope, "the value");
    case SurfaceKind::Comprehension:
      return valueOfComprehension(node, scope);
    case SurfaceKind::Fold:
      return valueOfFold(node, scope);
    case SurfaceKind::State:
      return valueOfState(id, scope);
    case SurfaceKind::Record:
      return valueOfRecord(node, scope);
    case SurfaceKind::Array:
      return Value::array(valuesOf(node.args, scope));
    case SurfaceKind::Field:
      return valueOfField(id, scope);
    case SurfaceKind::Index:
      return valueOfIndex(node, scope);
    case SurfaceKind::Call:
      return valueOfCall(id, scope);
    case SurfaceKind::Def:
      break;
    }
    fail(node, "cannot lower this node");
  }

  /// The values of the expressions `ids` in `scope`, evaluated in their order, which the order of
  /// the arguments of a call in C++ would leave to the compiler.
  [[gnu::noinline]] std::vector<Value> valuesOf(const std::vector<SurfaceId>& ids, Scope* scope) {
    std::vector<Value> values;
    values.reserve(ids.size());
    for (const SurfaceId id : ids) {
      values.push_back(lower(id, scope));
    }
    return values;
  }

  [[gnu::noinline]] Value valueOfName(const SurfaceNode& node, Scope* scope) {
    if (const Scope* binding = scopeOf(scope, node.text); binding != nullptr) {
      if (const auto error = binding->errors.find(node.text); error != binding->errors.end()) {
        std::rethrow_exception(error->second);
      }
      return binding->values.at(node.text);
    }
    switch (meaningOf(node)) {
    case Meaning::Input:
      return inputValue(node.text, inputs_.at(node.text));
    case Meaning::State: {
      // the value of the previous call, also in the next value of the state: that makes the
      // update of all states a parallel assignment
      const auto shape = stateShapes_.find(node.text);
      if (shape == stateShapes_.end()) {
        fail(node, "the initial value of a state reads no state");
      }
      return stateValue(shape->second, node.text);
    }
    case Meaning::Definition:
      return definitionOfModule(definitionNamed(node.module, node.text));
    case Meaning::Constant:
      return Value::number(program_.arena().konst(Constants.at(node.text)));
    case Meaning::Module:
    case Meaning::Dataset:
    case Meaning::Function:
    case Meaning::Nothing:
      break; // which resolveNames() has refused
    }
    fail(node, "`" + node.text + "` is no value");
  }

  [[gnu::noinline]] Value valueOfUnary(const SurfaceNode& node, Scope* scope) {
    Value a = lower(node.a, scope);
    // `not a` is eq(a, 0), as lnot
    if (node.text == "not") {
      return pointwise(
          node, "`not`", Fn::Eq, {std::move(a), Value::number(program_.arena().konst(0.0))});
    }
    return pointwise(node, "`-`", Fn::Neg, {std::move(a)});
  }

  [[gnu::noinline]] Value valueOfBinary(SurfaceId id, Scope* scope) {
    // A sum of many terms is a long chain of binary nodes along their left operands, as the
    // parser builds it; it is walked without recursion, from its first term on.
    std::vector<SurfaceId> spine{id};
    while (surface_[surface_[spine.back()].a].kind == SurfaceKind::Binary) {
      spine.push_back(surface_[spine.back()].a);
    }
    Value value = lower(surface_[spine.back()].a, scope);
    for (auto link = spine.rbegin(); link != spine.rend(); ++link) {
      const SurfaceNode& binary = surface_[*link];
      if (auto known = decided(binary, value); known.has_value()) {
        value = std::move(*known);
        continue;
      }
      // the second operand of `and` and `or` counts where the first does not decide
      const Branch branch(*this, (binary.text == "and" || binary.text == "or") && !isFixed(value));
      value = operated(binary, std::move(value), lower(binary.b, scope));
    }
    return value;
  }

  /// The operation of the Binary `node` of the values `a` and `b`.
  [[gnu::noinline]] Value operated(const SurfaceNode& node, Value a, Value b) {
    if (node.text == "@") {
      const Site site(*this, node, nullptr);
      return matmulOf(node, "`@`", a, b);
    }
    if (isComparisonOrLogic(node.text)) {
      return comparisonOrLogic(node, std::move(a), std::move(b));
    }
    return pointwise(node,
                     "`" + std::string(node.text == "pow" ? "**" : node.text) + "`",
                     binaryFn(node.text),
                     {std::move(a), std::move(b)});
  }

  [[gnu::noinline]] Value valueOfConditional(const SurfaceNode& node, Scope* scope) {
    const Value condition = lower(node.args[0], scope);
    if (condition.isNumber()) {
      if (const auto fixed = fixedValueOf(condition.node); fixed.has_value()) {
        // the branch the condition takes, a NaN being true as in a select; the other is no part of
        // the program
        return lower(node.args[*fixed != 0.0 ? 1 : 2], scope);
      }
    }
    const Branch branch(*this, !isFixed(condition));
    const Value a = lower(node.args[1], scope);
    const Value b = lower(node.args[2], scope);
    return leafwise(node, "`if`", {condition, a, b}, [&](const std::vector<NodeId>& n) {
      return choice(n[0], n[1], n[2]);
    });
  }

  [[gnu::noinline]] Value valueOfRecord(const SurfaceNode& node, Scope* scope) {
    std::vector<Value> items;
    items.reserve(node.args.size());
    for (const SurfaceId field : node.args) {
      const Path path(*this, fieldLabels_, field);
      items.push_back(lower(field, scope));
    }
    return Value::record(node.params, std::move(items));
  }

  [[gnu::noinline]] Value valueOfBlock(SurfaceId id, Scope* scope) {
    const Block& block = blocks_.at(id);
    Scope inner(scope);
    inner.block = &block;
    inner.serial = ++blocksEvaluated_;
    for (const SurfaceId each : block.order) {
      const SurfaceNode& definition = surface_[each];
      if (!definition.params.empty()) {
        continue;
      }
      // what is wrong with it is an error where it is read, as in prepare()
      const std::size_t before = kept_.size();
      try {
        inner.values.emplace(definition.text, valueOfDefinition(each, &inner));
      } catch (const SderivError&) {
        inner.errors.emplace(definition.text, std::current_exception());
        forgetStates(before);
      }
    }
    const auto conditions = conditionsOf(block, inner);
    return guarded(lower(surface_[id].a, &inner), conditions);
  }

  /// The conditions of the checks of `block`, evaluated in `scope`, that depend on the point, each
  /// with where it is. One that the program fixes is decided here, as the form of the program is:
  /// it holds, or the block is an error.
  [[gnu::noinline]] std::vector<std::pair<NodeId, SurfaceId>> conditionsOf(const Block& block,
                                                                           Scope& scope) {
    std::vector<std::pair<NodeId, SurfaceId>> conditions;
    for (const SurfaceId id : block.conditions) {
      const Path path(*this, fieldLabels_, id);
      const NodeId condition =
          numberOf(surface_[id], lower(id, &scope), "the condition of a check");
      const auto fixed = fixedValueOf(condition);
      if (!fixed.has_value()) {
        conditions.emplace_back(condition, id);
        checkCalls_.try_emplace({condition, id}, callsAround());
      } else if (*fixed == 0.0) {
        failCheck(id);
      }
    }
    return conditions;
  }

  /// Fails for the check of the condition `id`, which the program fixes and which does not hold: at
  /// the call that it is in, whose arguments do not meet it.
  [[noreturn]] void failCheck(SurfaceId id) const {
    const std::string& message = checks_.at(id);
    const auto call = std::find_if(
        sites_.rbegin(), sites_.rend(), [](const auto& site) { return site.function != nullptr; });
    if (call == sites_.rend()) {
      fail(surface_[id], "the check fails: " + message);
    }
    fail(*call->node, "the call of `" + *call->function + "` does not meet its check: " + message);
  }

  /// `value`, every number of it under the `conditions`, which count where it is used.
  Value guarded(const Value& value, const std::vector<std::pair<NodeId, SurfaceId>>& conditions) {
    if (conditions.empty()) {
      return value;
    }
    guards_ = true;
    if (value.isNumber()) {
      auto& arena = program_.arena();
      NodeId number = value.node;
      for (const auto& [condition, id] : conditions) {
        number = arena.pw(Fn::Fma, number, condition, arena.konst(static_cast<double>(id)));
      }
      return Value::number(number);
    }
    std::vector<Value> items;
    items.reserve(value.items().size());
    for (const auto& item : value.items()) {
      items.push_back(guarded(item, conditions));
    }
    return Value::like(value, std::move(items));
  }

  [[gnu::noinline]] Value valueOfComprehension(const SurfaceNode& node, Scope* scope) {
    // [e for v in a]: e with v bound to every element of a
    const Value array = lower(node.b, scope);
    if (array.shape != Value::Shape::Array) {
      fail(node, "a comprehension runs over an array, not " + described(array));
    }
    const Site site(*this, node, nullptr);
    std::vector<Value> items;
    items.reserve(array.items().size());
    for (const auto& element : array.items()) {
      const Path path(*this, items.size());
      Scope inner(scope, {{node.text, element}});
      items.push_back(lower(node.a, &inner));
    }
    return Value::array(std::move(items));
  }

  /// `fold s = c for k in a next e`: e with k bound to every element of a in turn, and s to c at
  /// first, and then to the e before. The value is the last e.
  [[gnu::noinline]] Value valueOfFold(const SurfaceNode& node, Scope* scope) {
    Value first = lower(node.a, scope);
    const Value array = lower(node.b, scope);
    if (array.shape != Value::Shape::Array) {
      fail(node, "a loop runs over an array, not " + described(array));
    }
    const Site site(*this, node, nullptr);
    // s has one shape, that of its first value: a number of it that meets a record or an array in e
    // stands for every number there, and the loop starts anew with it. Before, the iterations left
    // show what else is wider, as each may widen another number; one that fails may not with the
    // shape that the loop then has
    const std::size_t before = kept_.size();
    while (true) {
      Value value = first;
      bool wider = false;
      for (std::size_t k = 0; k < array.items().size(); ++k) {
        const Path path(*this, k);
        try {
          const Value next = foldStep(node, scope, value, array.items()[k]);
          if (auto form = spread(first, next); form.has_value()) {
            first = checkedForm(node, std::move(*form));
            wider = true;
          }
          value = shaped(node, next, first, "the next value of `" + node.text + "`", "first value");
        } catch (const SderivError&) {
          if (!wider) {
            throw;
          }
          break;
        }
      }
      if (!wider) {
        return value;
      }
      forgetStates(before);
    }
  }

  /// The next value of the loop `node` in `scope`, whose value is `value`, of the element
  /// `element`.
  Value foldStep(const SurfaceNode& node, Scope* scope, const Value& value, const Value& element) {
    Scope inner(scope, {{node.text, value}, {node.params.front(), element}});
    return lower(node.args.front(), &inner);
  }

  /// `state s = c next e`: e with s bound to the value of the call before, a state of the program
  /// per number, of which c is the first value.
  [[gnu::noinline]] Value valueOfState(SurfaceId id, Scope* scope) {
    const SurfaceNode& node = surface_[id];
    failInBranch(node, "the state `" + node.text + "`");
    const std::string what = "value of the state `" + node.text + "`";
    Value first = initialOf(surface_[node.a], lower(node.a, scope), "the first " + what);
    // as in a loop, a number of c that meets a record or an array in e stands for every number
    // there
    const std::size_t before = kept_.size();
    while (true) {
      const Value state = keepState(id, first);
      const Value next = nextOf(node, scope, state);
      if (auto wider = spread(first, next); wider.has_value()) {
        first = checkedForm(node, std::move(*wider));
        forgetStates(before);
        continue;
      }
      const Value value = shaped(node, next, first, "the next " + what, "first value");
      std::vector<NodeId> leaves;
      leavesOf(value, leaves);
      for (std::size_t i = 0; i < leaves.size(); ++i) {
        kept_[before + i].next = leaves[i];
      }
      return value;
    }
  }

  /// The next value of the state `node` in `scope`, whose value of the call before is `state`.
  Value nextOf(const SurfaceNode& node, Scope* scope, const Value& state) {
    Scope inner(scope, {{node.text, state}});
    return lower(node.args.front(), &inner);
  }

  /// The value of the call before of the state `id`, of the form and the first numbers of `first`:
  /// states of the program, which join `kept_`, their next values still to come.
  Value keepState(SurfaceId id, const Value& first) {
    const SurfaceNode& node = surface_[id];
    const Path path(*this, labels_, id);
    // a name of its own, also where an escaped name looks like that of another state
    std::vector<std::string> names;
    std::string name = path_;
    for (int n = 2;; ++n) {
      names.clear();
      leafNames(first, name, names);
      if (std::none_of(names.begin(), names.end(), [&](const auto& leaf) {
            return names_.count(leaf) != 0;
          })) {
        break;
      }
      name = path_ + "~" + std::to_string(n);
    }
    const auto numbers = fixedNumbersOf(first);
    for (std::size_t i = 0; i < names.size(); ++i) {
      names_.insert(names[i]);
      kept_.push_back(StateLeaf{.name = names[i],
                                .initial = numbers[i],
                                .next = NoNode,
                                .type = node.precision,
                                .position = node.position});
    }
    return stateValue(first, name);
  }

  /// Forgets the states kept from the state `before` on, whose expressions are evaluated anew or
  /// not at all.
  void forgetStates(std::size_t before) {
    for (std::size_t i = before; i < kept_.size(); ++i) {
      names_.erase(kept_[i].name);
    }
    kept_.resize(before);
    std::erase_if(rated_, [&](const Rated& call) { return call.first >= before; });
  }

  /// `form`, the form of the value `node` carries on, unless that has none: where its next value
  /// holds the value itself as a part, every step gives a larger one.
  [[nodiscard]] Value checkedForm(const SurfaceNode& node, Value form) const {
    std::vector<NodeId> leaves;
    leavesOf(form, leaves);
    if (leaves.size() > MostRange || depthOf(form) > MostNested) {
      fail(node,
           "the next value of `" + node.text + "` holds `" + node.text + "` itself as a part");
    }
    return form;
  }

  [[gnu::noinline]] Value valueOfField(SurfaceId id, Scope* scope) {
    const SurfaceNode& node = surface_[id];
    const SurfaceNode& base = surface_[node.a];
    // `d.c` of data on the mesh: the value of the cell of the point, an input channel the consumer
    // binds per cell (and the program has after all others, addCellChannels())
    if (const auto cell = cellValues_.find(id); cell != cellValues_.end()) {
      const auto& [dataset, component] = cell->second;
      static_cast<void>(gridOf(dataset));
      const auto& name = parsed_.grids[dataset].components[static_cast<std::size_t>(component)];
      return Value::number(program_.arena().field(datasets_[dataset].name + "." + name));
    }
    // `lib.v`: the value v of a module imported as lib
    if (base.kind == SurfaceKind::Name && scopeOf(scope, base.text) == nullptr &&
        importsAs(base.module, base.text)) {
      return definitionOfModule(definitionNamed(base.module, base.text + "." + node.text));
    }
    const Value record = lower(node.a, scope);
    if (record.shape != Value::Shape::Record) {
      fail(node, "`." + node.text + "` is a field of a record, not of " + described(record));
    }
    const Value* field = record.field(node.text);
    if (field == nullptr) {
      fail(node, described(record) + " has no field `" + node.text + "`");
    }
    return *field;
  }

  [[gnu::noinline]] Value valueOfIndex(const SurfaceNode& node, Scope* scope) {
    const Value array = lower(node.a, scope);
    if (array.shape != Value::Shape::Array) {
      fail(node, "an index selects an element of an array, not of " + described(array));
    }
    const std::size_t index =
        wholeNumberOf(node, lower(node.b, scope), 0, array.items().size(), "the index");
    return array.items()[index];
  }

  [[gnu::noinline]] Value valueOfCall(SurfaceId id, Scope* scope) {
    const SurfaceNode& node = surface_[id];
    // a definition with parameters of a block is evaluated in the scope of the block; where the
    // name is that of a value, the call is of the function of the language
    if (Scope* const binding = scopeOf(scope, node.text); binding != nullptr) {
      if (const auto given = binding->functions.find(node.text);
          given != binding->functions.end()) {
        const Given& function = given->second;
        auto args = valuesOf(node.args, scope);
        const Site site(*this,
                        node,
                        function.callee.kind == Callee::Kind::Definition
                            ? &surface_[function.callee.definition].text
                            : &node.text);
        return callOfGiven(node, function, function.steps.size(), std::move(args));
      }
      const SurfaceId local = functionOfBlock(*binding, node.text);
      return local >= 0 ? callOfDefinition(id, scope, local, binding)
                        : callOfLanguage(node, valuesOf(node.args, scope));
    }
    const Callee callee = calleeOf(node);
    switch (callee.kind) {
    case Callee::Kind::Definition:
      return callOfDefinition(id, scope, callee.definition, nullptr);
    case Callee::Kind::Component:
      return sampleOf(node, callee.component, valuesOf(node.args, scope));
    case Callee::Kind::Dataset:
      return callOfDataset(node, callee.component.dataset, valuesOf(node.args, scope));
    case Callee::Kind::Language:
    case Callee::Kind::Nothing:
      break;
    }
    return callOfLanguage(node, valuesOf(node.args, scope));
  }

  /// The definition with parameters `name` of the block that `scope` is of, or none (-1).
  [[nodiscard]] SurfaceId functionOfBlock(const Scope& scope, const std::string& name) const {
    const SurfaceId id = scope.block == nullptr ? -1 : scope.block->definitions.at(name);
    return id >= 0 && !surface_[id].params.empty() ? id : -1;
  }

  /// The function that the argument `name`, a name, gives in `scope` (checkGiven()).
  [[nodiscard]] Given functionOf(const SurfaceNode& name, Scope* scope) const {
    Given given;
    given.callee.kind = Callee::Kind::Language;
    given.key = name.text;
    if (Scope* const binding = scopeOf(scope, name.text); binding != nullptr) {
      if (const auto known = binding->functions.find(name.text);
          known != binding->functions.end()) {
        return known->second;
      }
      if (const SurfaceId local = functionOfBlock(*binding, name.text); local >= 0) {
        given.callee = {.kind = Callee::Kind::Definition, .definition = local, .component = {}};
        given.block = binding;
        given.key = "#" + std::to_string(local) + "@" + std::to_string(binding->serial);
      }
      return given;
    }
    given.callee = calleeOf(name);
    if (given.callee.kind == Callee::Kind::Definition) {
      given.key = "#" + std::to_string(given.callee.definition);
    } else if (given.callee.kind != Callee::Kind::Language) {
      given.key = "$" + std::to_string(given.callee.component.dataset) + "." +
                  std::to_string(given.callee.component.component);
    }
    return given;
  }

  /// The value of the function `given` of the arguments `args`, which `at` calls. The last `steps`
  /// of the parameters it went through check by their signatures, one inside the other, what it is
  /// called with and what it gives, each where the function is given for it.
  [[gnu::noinline]] Value callOfGiven(const SurfaceNode& at,
                                      const Given& given,
                                      std::size_t steps,
                                      std::vector<Value> args) {
    if (steps == 0) {
      return callOfGiven(at, given, std::move(args));
    }
    const Given::Step& step = given.steps[steps - 1];
    const auto& types = surface_.type(step.signature).items;
    // a length that stands in the signature alone is one of this call
    Scope lengths(step.scope);
    for (std::size_t i = 0; i < args.size(); ++i) {
      bindLengths(types[i], args[i], lengths);
    }
    for (std::size_t i = 0; i < args.size(); ++i) {
      args[i] = conformed(at,
                          args[i],
                          typeOf(types[i], &lengths),
                          "the argument " + std::to_string(i + 1) + " of " + at.text);
    }
    const Value value = callOfGiven(step.at, given, steps - 1, std::move(args));
    bindLengths(types.back(), value, lengths);
    return conformed(step.at,
                     value,
                     typeOf(types.back(), &lengths),
                     "the value of " + step.at.text + ", " + step.use + ",");
  }

  /// The value of the function `given` itself of the arguments `args`, for a message at `at`.
  [[gnu::noinline]] Value
      callOfGiven(const SurfaceNode& at, const Given& given, std::vector<Value> args) {
    switch (given.callee.kind) {
    case Callee::Kind::Definition: {
      const SurfaceNode& definition = surface_[given.callee.definition];
      Scope inner(given.block);
      for (std::size_t i = 0; i < args.size(); ++i) {
        inner.values.emplace(definition.params[i], std::move(args[i]));
      }
      conformArguments(at, definition, inner);
      return valueOfFunction(given.callee.definition, given.block, inner);
    }
    case Callee::Kind::Component:
      return sampleOf(at, given.callee.component, args);
    case Callee::Kind::Dataset:
      return callOfDataset(at, given.callee.component.dataset, args);
    case Callee::Kind::Language:
    case Callee::Kind::Nothing:
      break;
    }
    return callOfLanguage(at, args);
  }

  /// The value of the definition `id` with parameters, called by `call` in `scope`: one of the
  /// block of the scope `binding`, or, where that is null, of a module.
  [[gnu::noinline]] Value
      callOfDefinition(SurfaceId call, Scope* scope, SurfaceId id, Scope* binding) {
    const SurfaceNode& node = surface_[call];
    const SurfaceNode& definition = surface_[id];
    Scope inner(binding);
    bindArguments(node, scope, id, inner);
    conformArguments(node, definition, inner);
    const Site site(*this, node, &node.text);
    if (definition.stateful) {
      // every call has states of its own
      return valueOfStateful(call, definition, inner);
    }
    return valueOfFunction(id, binding, inner);
  }

  /// The value of the definition `id`, which keeps no state, with its parameters bound in `inner`:
  /// evaluated once for the same arguments. It is one of the block of the scope `binding`, or,
  /// where that is null, of a module.
  [[gnu::noinline]] Value valueOfFunction(SurfaceId id, Scope* binding, Scope& inner) {
    Calls& calls = binding == nullptr ? calls_ : binding->calls;
    auto key = keyOfCall(id, inner);
    if (const auto known = calls.find(key); known != calls.end()) {
      return known->second;
    }
    Value value = definitionValue(surface_[id], &inner);
    calls.emplace(std::move(key), value);
    return value;
  }

  /// The value of the call `call` of `definition`, which keeps a state, with its parameters bound
  /// in `inner`.
  [[gnu::noinline]] Value
      valueOfStateful(SurfaceId call, const SurfaceNode& definition, Scope& inner) {
    const SurfaceNode& node = surface_[call];
    failInBranch(node, "the call of `" + node.text + "`");
    const Path path(*this, labels_, call);
    const std::size_t first = kept_.size();
    Value value = definitionValue(definition, &inner);
    if (definition.every >= 0) {
      rated_.push_back({.node = call,
                        .interval = intervalOf(definition.every, &inner),
                        .first = first,
                        .last = kept_.size(),
                        .around = callAround(node.position)});
    }
    return value;
  }

  /// Binds the parameters of the definition `id` in `inner` to the arguments of the call `node` in
  /// `scope`, in the order of the source.
  [[gnu::noinline]] void
      bindArguments(const SurfaceNode& node, Scope* scope, SurfaceId id, Scope& inner) {
    const SurfaceNode& definition = surface_[id];
    for (std::size_t i = 0; i < node.args.size(); ++i) {
      const std::size_t param = parameterOf(node, definition, i);
      const std::string& name = definition.params[param];
      if (const TypeId signature = signatureOf(id, param); signature != NoType) {
        SurfaceNode function = dotted(node.args[i]).value();
        Given given = functionOf(function, scope);
        given.steps.push_back(
            {.signature = signature,
             .scope = &inner,
             .at = std::move(function),
             .use = "given for the parameter `" + name + "` of `" + definition.text + "`"});
        inner.functions.emplace(name, std::move(given));
      } else {
        inner.values.emplace(name, lower(node.args[i], scope));
      }
    }
  }

  /// The parameters of `definition`, which `inner` has, as values of their types, where they give
  /// one, for a call `at`, the lengths in which they bind; and the functions as those of their
  /// signatures.
  [[gnu::noinline]] void
      conformArguments(const SurfaceNode& at, const SurfaceNode& definition, Scope& inner) {
    const auto& params = definition.params;
    std::vector<std::size_t> typed;
    for (std::size_t i = 0; i < params.size(); ++i) {
      if (definition.paramTypes[i] != NoType && inner.functions.count(params[i]) == 0) {
        bindLengths(definition.paramTypes[i], inner.values.at(params[i]), inner);
        typed.push_back(i);
      }
    }
    // a length in a type may read any parameter, `w : number[n], n : fixed`: as it is given
    std::vector<Type> types;
    types.reserve(typed.size());
    for (const std::size_t i : typed) {
      types.push_back(typeOf(definition.paramTypes[i], &inner));
    }
    for (std::size_t k = 0; k < typed.size(); ++k) {
      const std::string& name = params[typed[k]];
      Value& argument = inner.values.at(name);
      argument = conformed(at, argument, types[k], "the argument " + name + " of " + at.text);
    }
    for (auto& [name, given] : inner.functions) {
      // the same signature again checks nothing more
      std::string signature = ":";
      for (const TypeId type : surface_.type(given.steps.back().signature).items) {
        keyOf(typeOf(type, &inner), signature);
      }
      if (given.key.size() < signature.size() ||
          given.key.compare(given.key.size() - signature.size(), signature.size(), signature) !=
              0) {
        given.key += signature;
      }
    }
  }

  /// What the value of a call of the definition `id` with the arguments `arguments` is kept by.
  [[gnu::noinline]] static Calls::key_type keyOfCall(SurfaceId id, const Scope& arguments) {
    std::vector<NodeId> leaves;
    std::string form;
    for (const auto& [name, argument] : arguments.values) {
      keyOf(argument, leaves, form);
      form += ';';
    }
    for (const auto& [name, function] : arguments.functions) {
      form += function.key + ';';
    }
    return {id, std::move(form), std::move(leaves)};
  }

  /// m(x, y, z): every component of the dataset m, a record of their names.
  [[gnu::noinline]] Value
      callOfDataset(const SurfaceNode& node, std::size_t dataset, const std::vector<Value>& args) {
    const auto& components = parsed_.grids[dataset].components;
    const auto coords = coordinatesOf(node, dataset, args);
    const GridId grid = gridOf(dataset);
    std::vector<Value> items;
    for (std::size_t c = 0; c < components.size(); ++c) {
      items.push_back(
          Value::number(program_.arena().lookup(grid, static_cast<std::int32_t>(c), coords)));
    }
    return Value::record(components, std::move(items));
  }

  /// The value of the function of the language that `node` calls, of `args`.
  [[gnu::noinline]] Value callOfLanguage(const SurfaceNode& node, const std::vector<Value>& args) {
    const auto arguments = [&](std::size_t wanted) {
      if (args.size() != wanted) {
        fail(node,
             "`" + node.text + "` takes " + std::to_string(wanted) + " argument" +
                 (wanted == 1 ? "" : "s") + ", got " + std::to_string(args.size()));
      }
    };
    const std::string what = "`" + node.text + "`";
    const Site site(*this, node, &node.text);

    // `lnot` has no operation of its own: it is eq(x, 0), true where x is false, as the
    // specification has it -- also for values other than 0 and 1, and for a NaN, which is true
    // and so not false.
    if (node.text == "lnot") {
      arguments(1);
      return pointwise(node, what, Fn::Eq, {args[0], Value::number(program_.arena().konst(0.0))});
    }

    // a > b is b < a. Rewritten here rather than given its own Fn, so every
    // consumer of the IR keeps one comparison shape to handle.
    if (const auto swapped = SwappedComparisons.find(node.text);
        swapped != SwappedComparisons.end()) {
      arguments(2);
      return pointwise(node, what, swapped->second, {args[1], args[0]});
    }

    // a conversion to another type: f64(x), f32(x), real(x)
    const auto conversion = Conversions.find(node.text);
    if (conversion != Conversions.end()) {
      arguments(1);
      return leafwise(node, what, args, [&](const std::vector<NodeId>& n) {
        return program_.arena().cast(conversion->second, n[0]);
      });
    }

    // the percentile p, or the median, of numbers or of the elements of one array
    if (node.text == "percentile" || node.text == "median") {
      return percentileValue(node, what, args);
    }

    if (const auto intrinsicArity = Intrinsics.find(node.text);
        intrinsicArity != Intrinsics.end()) {
      arguments(intrinsicArity->second);
      return intrinsic(node, args);
    }

    const auto builtin = Builtins.find(node.text);
    if (builtin == Builtins.end()) {
      fail(node, "unknown function `" + node.text + "`");
    }
    const Fn fn = builtin->second;

    // min and max are variadic in every language a model author is likely to
    // come from, so fold rather than reject; the IR op stays binary. Of one array, they are
    // its least and its largest element.
    if (fn == Fn::Min || fn == Fn::Max) {
      if (args.size() == 1) {
        return folded(node, what, args[0], fn);
      }
      if (args.size() > 2) {
        Value acc = args[0];
        for (std::size_t i = 1; i < args.size(); ++i) {
          acc = pointwise(node, what, fn, {acc, args[i]});
        }
        return acc;
      }
    }
    arguments(static_cast<std::size_t>(arity(fn)));
    return pointwise(node, what, fn, args);
  }

  const SurfaceArena& surface_;
  const ParsedProgram& parsed_;
  const std::vector<ModuleInfo>& modules_;
  Program& program_;
  /// the definitions of all modules, by their qualified names
  std::map<std::string, SurfaceId> defs_;
  std::set<std::string> states_;
  /// the datasets of all modules, by their modules and names there; of each its name in the
  /// program, and its grid, once there is one (gridOf()); and the components of data on the mesh
  /// that expressions read, by their nodes (definitionsRead())
  struct Dataset {
    std::string name;
    GridId grid{NoGrid};
  };
  std::map<std::pair<int, std::string>, std::size_t> datasetNames_;
  std::vector<Dataset> datasets_;
  std::unordered_map<SurfaceId, Component> cellValues_;
  /// the inputs of the module and their types, and the types of the parameters of its outputs,
  /// which are inputs, too (resolveTypes())
  std::map<std::string, Type> inputs_;
  std::unordered_map<SurfaceId, std::vector<Type>> parameters_;
  /// the initial value of every state, which gives its shape (initializeStates())
  std::map<std::string, Value> stateShapes_;
  /// the types SeisSol offers by name (recordTypes())
  std::map<std::string, std::vector<std::string>> builtinTypes_;
  /// the definitions every definition and every other expression reads (resolveNames())
  Reads reads_;
  /// the names that are nothing, which may be inputs the module does not declare
  std::vector<const SurfaceNode*> undeclared_;
  /// the value of every definition without parameters evaluated so far (prepare()), and what is
  /// wrong with those that have none
  std::unordered_map<SurfaceId, Value> lowered_;
  std::unordered_map<SurfaceId, std::exception_ptr> failed_;
  /// the values of the calls of the definitions of the modules so far, and how many blocks have
  /// been evaluated
  Calls calls_;
  std::size_t blocksEvaluated_{0};
  /// the blocks, by their nodes, and which definitions of its block every definition of one reads,
  /// and the value of the block, by the node of the block (definitionsRead())
  std::unordered_map<SurfaceId, Block> blocks_;
  Reads blockReads_;
  /// what the states of an expression are named after: a definition without parameters, a state or
  /// a call, by its node, the value of a field of a record, by that, where there is any state in it
  /// (nameStates()), and an expression of the module (resolveNames())
  std::unordered_map<SurfaceId, std::string> labels_;
  std::unordered_map<SurfaceId, std::string> fieldLabels_;
  std::unordered_map<SurfaceId, std::string> rootLabels_;
  /// the messages of the checks of the blocks, by their conditions, and whether one guards a number
  std::unordered_map<SurfaceId, std::string> checks_;
  bool guards_{false};
  /// the calls that lead to a check of a block (callsAround()), by the node of its condition there
  std::map<std::pair<NodeId, SurfaceId>, std::vector<int>> checkCalls_;
  /// the levels of the evaluation at present (Level), the names on the way to it (Path), and
  /// whether it is in a branch that the point chooses (Branch)
  int depth_{0};
  std::string path_;
  bool branch_{false};
  /// the calls and loops that are evaluated at present (Site), the innermost last, and those
  /// evaluated so far that have many nodes of the program
  std::vector<SiteOf> sites_;
  std::vector<Share> shares_;
  /// the states of the expressions so far, which of them the program reads (statesRead()), and the
  /// names that are taken
  std::vector<StateLeaf> kept_;
  std::vector<bool> read_;
  std::unordered_set<std::string> names_;
  /// the calls so far of functions that are made for an interval of calls, `state def f(x, h :
  /// fixed) every h`: the interval, the states of `kept_` that are of the call, from `first` to
  /// before `last`, and the call of the module compiled that leads there (callAround())
  struct Rated {
    SurfaceId node{-1};
    double interval{0.0};
    std::size_t first{0};
    std::size_t last{0};
    SderivError::Call around;
  };
  std::vector<Rated> rated_;
  /// whether a node is a truth value, and the value a node has where the program fixes it, of the
  /// nodes asked for so far and those below them
  std::unordered_map<NodeId, bool> truthValues_;
  std::unordered_map<NodeId, std::optional<double>> fixedValues_;

  public:
  /// What most operations of the program are of: the innermost call or loop that has at least half
  /// of them, or, where none has, the one that has the most; none, where they all have few.
  [[nodiscard]] std::optional<Share> largestShare() const {
    auto operations = nodesRead(program_);
    operations.erase(std::remove_if(operations.begin(),
                                    operations.end(),
                                    [&](NodeId id) {
                                      const Node& node = program_.arena()[id];
                                      return node.kind == Kind::Const || node.kind == Kind::Field ||
                                             isGuarded(node);
                                    }),
                     operations.end());
    std::optional<Share> largest;
    for (Share share : shares_) {
      const auto first = std::lower_bound(operations.begin(), operations.end(), share.begin);
      const auto last = std::lower_bound(operations.begin(), operations.end(), share.end);
      share.operations = static_cast<std::size_t>(last - first);
      // one inside another one has no more than that; and is noted before it
      const bool half = 2 * share.operations >= operations.size();
      if (!largest.has_value() ||
          (2 * largest->operations < operations.size() && share.operations > largest->operations) ||
          (half && share.operations < largest->operations)) {
        largest = std::move(share);
      }
    }
    return largest;
  }

  /// Whether the check of a block guards a number (isGuarded()), and the message of the check of
  /// the condition `id`.
  [[nodiscard]] bool guards() const { return guards_; }
  [[nodiscard]] const std::string& messageOf(SurfaceId id) const { return checks_.at(id); }

  /// Where the check of the condition `id` is whose node is `condition`: its own position, then
  /// those of the calls of the module compiled that lead there, the innermost first.
  [[nodiscard]] std::vector<int> positionsOf(NodeId condition, SurfaceId id) const {
    std::vector<int> positions{surface_[id].position};
    if (const auto calls = checkCalls_.find({condition, id}); calls != checkCalls_.end()) {
      positions.insert(positions.end(), calls->second.begin(), calls->second.end());
    }
    return positions;
  }

  /// The node of the definition `name` without parameters, where another reads it.
  [[nodiscard]] std::optional<NodeId> definition(const std::string& name) const {
    const auto found = lowered_.find(defs_.at(name));
    if (found == lowered_.end() || !found->second.isNumber()) {
      return std::nullopt;
    }
    return found->second.node;
  }
};

} // namespace

namespace {

// The text of a module of a compilation: its file, and the offset of its first character among
// the positions of all modules -- the module compiled first, at 0, and then those it imports.
struct ModuleSource {
  std::string file;
  std::string text;
  int base{0};
};

/// The module of the position `position`.
const ModuleSource& moduleAt(const std::vector<ModuleSource>& sources, int position) {
  for (auto source = sources.rbegin(); source != sources.rend(); ++source) {
    if (position >= source->base) {
      return *source;
    }
  }
  return sources.front();
}

/// Checks that nothing else of the module `parsed`, of the index `module` and the qualifier
/// `qualifier`, has the name of one it imports.
void checkImportNames(const ParsedProgram& parsed,
                      int module,
                      const std::string& qualifier,
                      const SurfaceArena& surface) {
  std::set<std::string> taken;
  for (const SurfaceId id : parsed.defs) {
    taken.insert(surface[id].text);
  }
  for (const auto& grid : parsed.grids) {
    if (grid.module == module) {
      taken.insert(qualifiedBy(qualifier, grid.name));
    }
  }
  for (const auto& state : parsed.states) {
    taken.insert(state.name);
  }
  for (const auto& input : parsed.inputs) {
    taken.insert(input.name);
  }
  for (const auto& declaration : parsed.imports) {
    if (taken.count(qualifiedBy(qualifier, declaration.name)) != 0) {
      throw SderivError("import",
                        "the module is imported as `" + declaration.name +
                            "`, the name of an input, a definition, a state or a dataset",
                        declaration.position);
    }
  }
}

/// Loads the modules `parsed` imports, and those they import, into `surface`: every module once,
/// its definitions, types and datasets added to `parsed`, the former two under their qualified
/// names, and its imports and its directory recorded in `modules`. A module of the library is
/// `std:name`; a file is relative to the directory of the file importing it.
void loadImports(ParsedProgram& parsed,
                 SurfaceArena& surface,
                 std::vector<ModuleInfo>& modules,
                 std::vector<ModuleSource>& sources) {
  std::map<std::string, int> loaded;
  std::vector<std::string> loading;
  std::set<std::string> qualifiers;
  // the module `importer` imports by `declaration`, from the directory `directory`
  const std::function<int(int, const ImportDeclaration&, const std::string&)> load =
      [&](int importer, const ImportDeclaration& declaration, const std::string& directory) {
        if (modules[static_cast<std::size_t>(importer)].imports.count(declaration.name) != 0) {
          throw SderivError("import",
                            "the module is imported as `" + declaration.name + "` twice",
                            declaration.position);
        }
        std::string key;
        std::string file;
        std::string text;
        if (declaration.file) {
          std::filesystem::path path(declaration.path);
          if (path.is_relative() && !directory.empty()) {
            path = std::filesystem::path(directory) / path;
          }
          file = path.lexically_normal().string();
          key = file;
          std::ifstream stream(file, std::ios::binary);
          if (!stream) {
            throw SderivError(
                "import", "cannot read the module `" + file + "`", declaration.position);
          }
          text.assign(std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>());
        } else {
          const auto& library = libraryModules();
          const auto found = library.find(declaration.path);
          if (found == library.end()) {
            std::string names;
            for (const auto& [name, module] : library) {
              names += (names.empty() ? "" : ", ") + name;
            }
            throw SderivError("import",
                              "the library has no module `" + declaration.path + "`; it has " +
                                  names,
                              declaration.position);
          }
          key = "std:" + declaration.path;
          file = key;
          text = found->second;
        }
        // a module that imports one that imports it, directly or not
        if (std::find(loading.begin(), loading.end(), key) != loading.end()) {
          throw SderivError(
              "import", "the module `" + file + "` imports itself", declaration.position);
        }
        if (const auto known = loaded.find(key); known != loaded.end()) {
          return known->second;
        }
        // the qualifier of its names: the name it is imported as, unique among the modules and
        // the names of the module compiled that others may follow, `s.v` of a state, say
        std::string qualifier = declaration.name;
        for (int n = 2; !qualifiers.insert(qualifier).second; ++n) {
          qualifier = declaration.name + "~" + std::to_string(n);
        }
        const std::string own =
            declaration.file ? std::filesystem::path(file).parent_path().string() : std::string();
        const int index = static_cast<int>(modules.size());
        modules.push_back(ModuleInfo{.qualifier = qualifier, .imports = {}, .directory = own});
        loaded.emplace(key, index);
        const int base = sources.back().base + static_cast<int>(sources.back().text.size()) + 1;
        sources.push_back(ModuleSource{.file = file, .text = text, .base = base});
        loading.push_back(key);
        surface.setModule(index);
        ParsedProgram module = parseModule(text, base, surface, qualifier);
        surface.setModule(0);
        checkImportNames(module, index, qualifier, surface);
        for (const auto& nested : module.imports) {
          // first the module, which joins `modules` and may move them
          const int target = load(index, nested, own);
          modules[static_cast<std::size_t>(index)].imports.emplace(nested.name, target);
        }
        loading.pop_back();
        parsed.defs.insert(parsed.defs.end(), module.defs.begin(), module.defs.end());
        parsed.types.insert(parsed.types.end(), module.types.begin(), module.types.end());
        parsed.grids.insert(parsed.grids.end(), module.grids.begin(), module.grids.end());
        return index;
      };
  for (const auto& grid : parsed.grids) {
    qualifiers.insert(grid.name);
  }
  for (const auto& state : parsed.states) {
    qualifiers.insert(state.name);
  }
  modules.front().directory = std::filesystem::path(sources.front().file).parent_path().string();
  for (const auto& declaration : parsed.imports) {
    const int index = load(0, declaration, modules.front().directory);
    modules.front().imports.emplace(declaration.name, index);
  }
}

/// `program`, that of `lowering`, with the checks of blocks, those of the numbers they guard
/// (isGuarded()), which are the numbers themselves in it: each counts where the program uses such a
/// number, as a sample of a dataset that fails beyond its volume does (Branches.h). `at` gives the
/// line of a position.
Program checkedProgram(const Program& program,
                       Lowering& lowering,
                       const std::function<SourcePosition(int)>& at) {
  const Arena& arena = program.arena();
  const auto nodes = nodesRead(program);
  const bool converted =
      std::any_of(
          nodes.begin(), nodes.end(), [&](NodeId id) { return arena[id].kind == Kind::Cast; }) ||
      std::any_of(program.state().begin(), program.state().end(), [](const auto& state) {
        return state.type != ValueType::Real;
      });

  Program result;
  result.setComputeType(program.computeType());
  result.setCallInterval(program.callInterval());
  for (const auto& entry : program.meta()) {
    result.addMeta(entry);
  }
  const auto names = program.gridNames();
  for (std::size_t grid = 0; grid < program.grids().size(); ++grid) {
    result.nameGrid(result.internGrid(program.grids()[grid]), names[grid]);
  }
  for (const auto& input : program.inputs()) {
    result.addInput(input.name, input.type);
  }
  std::unordered_map<NodeId, NodeId> built;
  {
    const auto imported = importNodes(
        result, program, nodes, [&](NodeId id) { return isGuarded(arena[id]) ? arena[id].a : id; });
    for (std::size_t i = 0; i < nodes.size(); ++i) {
      built.emplace(nodes[i], imported[i]);
    }
  }
  for (std::size_t i = 0; i < program.outputs().size(); ++i) {
    const auto& output = program.outputs()[i];
    result.addOutput(output.name, output.type, built.at(program.roots()[i]));
  }
  for (const auto& state : program.state()) {
    result.addState(state.name, state.initial, built.at(state.root), state.type);
  }
  for (const auto& check : program.checks()) {
    result.addCheck(built.at(check.root), check.message);
  }
  for (const auto& source : program.sources()) {
    if (source.what != SourceOf::What::Node) {
      result.addSource(source);
    } else if (const auto node = built.find(source.node); node != built.end()) {
      result.addSource(SourceOf{.what = source.what,
                                .node = node->second,
                                .name = source.name,
                                .position = source.position});
    }
  }

  // the operands of an operation have one type, so a condition among them is a number of the
  // compute type, where the program has others: 1 or 0, as a small number may vanish in it
  auto& target = result.arena();
  const auto truth = [&](NodeId id) {
    NodeId condition = built.at(id);
    if (!converted) {
      return condition;
    }
    if (!lowering.isTruthValue(id)) {
      condition = target.pw(Fn::Or, condition, target.konst(0.0));
    }
    return target.cast(ValueType::Real, condition);
  };
  Reach reach(program, target, truth, ValueType::Real);
  std::set<std::pair<NodeId, SurfaceId>> known;
  for (const NodeId id : nodes) {
    const Node& node = arena[id];
    if (!isGuarded(node)) {
      continue;
    }
    const auto check = static_cast<SurfaceId>(arena[node.c].value);
    const NodeId root = reach.everywhere(id) ? built.at(node.b)
                                             : reach.masked(id, truth(node.b), target.konst(1.0));
    if (known.emplace(root, check).second) {
      result.addCheck(root, lowering.messageOf(check));
      for (const int position : lowering.positionsOf(node.b, check)) {
        result.addSource(SourceOf{.what = SourceOf::What::Node,
                                  .node = root,
                                  .name = std::string(),
                                  .position = at(position)});
      }
    }
  }
  return result;
}

/// Compiles the module `source` into `program`, with those it imports, which join `sources`.
void compileModules(const std::string& source,
                    const SderivOptions& options,
                    Program& program,
                    std::vector<ModuleSource>& sources) {
  SurfaceArena surface;
  ParsedProgram parsed = parseModule(source, 0, surface);
  // the modules it imports, whose definitions, types and datasets join its own
  std::vector<ModuleInfo> modules(1);
  loadImports(parsed, surface, modules, sources);

  if (parsed.outputOrder.empty()) {
    throw SderivError(
        "parse", "the module declares no outputs, as `out v = ...` or `out def f(x) = ...`", 0);
  }
  // the inputs are declared, or the parameters of the outputs
  for (const SurfaceId id : parsed.exports) {
    if (!surface[id].params.empty() && !parsed.inputs.empty()) {
      throw SderivError("parse",
                        "the module has the output `" + surface[id].text + "(" +
                            surface[id].params.front() +
                            (surface[id].params.size() == 1 ? "" : ", ...") +
                            ")`, so its inputs are the parameters of its outputs, and it declares "
                            "none with `in`",
                        parsed.inputs.front().position);
    }
  }

  // the lines of the modules, which give the positions of their declarations
  std::vector<LineTable> lineTables;
  lineTables.reserve(sources.size());
  for (const auto& module : sources) {
    lineTables.emplace_back(module.text);
  }

  // `meta`: the provenance first, as in the core format, so that a stale source is the error;
  // `meta line`, where a construct comes from, once the module is compiled. Of this module only,
  // where the program has those of other sources already.
  {
    Program provenance;
    std::vector<CorePosition> positions;
    for (const auto& declaration : parsed.meta) {
      if (declaration.entry.key != "line") {
        provenance.addMeta(declaration.entry);
        positions.push_back(lineTables.front().positionOf(
            static_cast<std::size_t>(std::max(declaration.position, 0)), options.file));
      }
    }
    checkProvenance(provenance, positions, source, options.file);
    for (const auto& entry : provenance.meta()) {
      program.addMeta(entry);
    }
  }

  std::set<std::string> defNames;
  for (const SurfaceId id : parsed.defs) {
    // validate() catches a duplicate OUTPUT name, but a duplicate plain `def`
    // would silently take the last one, because the symbol table is a map. That
    // is a shadowing bug the author cannot see, so it is caught here.
    if (!defNames.insert(surface[id].text).second) {
      throw SderivError(
          "parse", "duplicate definition `" + surface[id].text + "`", surface[id].position);
    }
  }
  checkGrids(parsed.grids, modules, defNames);

  // the types a module declares: each once, and none of the name of a type of SeisSol
  {
    const auto builtins = recordTypes();
    std::set<std::string> typeNames;
    for (const auto& declaration : parsed.types) {
      if (declaration.name == "number" || builtins.count(declaration.name) != 0) {
        throw SderivError("type",
                          "the type `" + declaration.name +
                              "` is one of SeisSol; a type of the module has another name",
                          declaration.position);
      }
      if (!typeNames.insert(declaration.name).second) {
        throw SderivError(
            "type", "duplicate type `" + declaration.name + "`", declaration.position);
      }
    }
  }

  // Every state has one next value; and a state name must not be anything else a name can resolve
  // to.
  std::set<std::string> stateNames;
  for (const auto& state : parsed.states) {
    if (!stateNames.insert(state.name).second) {
      throw SderivError("state", "duplicate state `" + state.name + "`", state.position);
    }
    for (const auto& grid : parsed.grids) {
      if (grid.module == 0 &&
          std::any_of(grid.components.begin(), grid.components.end(), [&](const auto& component) {
            return grid.name + "." + component == state.name;
          })) {
        throw SderivError("state",
                          "the state `" + state.name + "` has the name of a dataset component",
                          state.position);
      }
    }
  }
  for (const SurfaceId id : parsed.defs) {
    if (const auto& name = surface[id].text; stateNames.count(name) != 0) {
      throw SderivError("state",
                        "`" + name +
                            "` is a state and a definition; the next value of a state is `next " +
                            name + " = ...`, and an output of its name `out " + name + " = ...`",
                        surface[id].position);
    }
  }
  std::map<std::string, SurfaceId> nextValues;
  for (const auto& next : parsed.nexts) {
    if (stateNames.count(next.name) == 0) {
      throw SderivError("state",
                        "`next` gives the next value of a state, and `" + next.name + "` is none",
                        next.position);
    }
    if (!nextValues.emplace(next.name, next.value).second) {
      throw SderivError(
          "state", "the next value of the state `" + next.name + "` is given twice", next.position);
    }
  }
  for (const auto& state : parsed.states) {
    if (nextValues.count(state.name) == 0) {
      throw SderivError("state",
                        "the state `" + state.name +
                            "` is never updated; its next value is `next " + state.name + " = ...`",
                        state.position);
    }
  }

  // the inputs the module declares: each once, and of a name nothing else of it has (one namespace
  // of inputs, states, definitions and grids, as in the core format)
  {
    std::set<std::string> inputNames;
    for (const auto& input : parsed.inputs) {
      if (!inputNames.insert(input.name).second) {
        throw SderivError(
            "parse", "the input `" + input.name + "` is declared twice", input.position);
      }
      if (stateNames.count(input.name) != 0) {
        throw SderivError("parse", "`" + input.name + "` is an input and a state", input.position);
      }
      if (std::any_of(parsed.grids.begin(), parsed.grids.end(), [&](const auto& grid) {
            return grid.module == 0 && grid.name == input.name;
          })) {
        throw SderivError(
            "parse", "`" + input.name + "` is an input and a dataset", input.position);
      }
    }
    for (const SurfaceId id : parsed.defs) {
      // where the definition is: the input is declared rightly, at a boundary, say, whose ghost
      // state has the names of the state inside
      if (inputNames.count(surface[id].text) != 0) {
        throw SderivError("parse",
                          "`" + surface[id].text +
                              "` is an input and a definition; an output of the name of an input "
                              "is no definition: `out " +
                              surface[id].text + " = ...`",
                          surface[id].position);
      }
    }
  }

  // the names modules are imported as are no other names of the module
  checkImportNames(parsed, 0, "", surface);

  Lowering lowering(surface, parsed, modules, program);
  lowering.addDatasets();
  lowering.resolveTypes();

  // the inputs of the program, those of the fields of a record among them: each once, and none of
  // the name of a state, whose value a program reads by its name as well
  {
    std::set<std::string> names;
    for (const auto& [name, position] : lowering.inputNames()) {
      if (!names.insert(name).second) {
        throw SderivError("parse", "the input `" + name + "` is declared twice", position);
      }
      if (stateNames.count(name) != 0) {
        throw SderivError("parse", "`" + name + "` is an input and a state", position);
      }
    }
  }

  // the expressions of the module: the initial values of the states, and what it computes, the
  // outputs, the next values of the states and the conditions of the checks. The definitions they
  // read are evaluated first
  std::vector<SurfaceId> initials;
  std::vector<SurfaceId> computed;
  {
    // each with what the names of the states in it start with
    std::vector<std::pair<SurfaceId, std::string>> expressions;
    for (const auto& state : parsed.states) {
      expressions.emplace_back(state.initial, state.name);
      initials.push_back(state.initial);
    }
    const auto compute = [&](SurfaceId id, const std::string& label) {
      expressions.emplace_back(id, label);
      computed.push_back(id);
    };
    for (const SurfaceId spread : parsed.spreads) {
      compute(spread, "");
    }
    for (const auto& output : parsed.named) {
      compute(output.value, output.name);
      if (output.every >= 0) {
        compute(output.every, "every");
      }
    }
    if (parsed.every >= 0) {
      compute(parsed.every, "every");
    }
    for (const auto& next : parsed.nexts) {
      compute(next.value, next.name + ".next");
    }
    for (const auto& check : parsed.checks) {
      compute(check.first, "check");
    }
    lowering.resolveNames(expressions);
  }
  computed.insert(computed.end(), parsed.exports.begin(), parsed.exports.end());
  lowering.prepare(initials);
  lowering.initializeStates();
  // the names of the module, which no state of an expression takes: of the inputs, of the states it
  // declares, a state of the program per number, and of the channels of the data on the mesh
  {
    std::vector<std::string> names;
    for (const auto& [name, position] : lowering.inputNames()) {
      names.push_back(name);
    }
    for (const auto& state : parsed.states) {
      leafNames(lowering.initialOfState(state.name), state.name, names);
    }
    lowering.reserveNames(names);
  }
  lowering.prepare(computed);

  // the outputs, in the order of the source, and where they are, for their `meta line`
  std::vector<std::pair<std::string, NodeId>> roots;
  std::vector<int> rootPositions;
  std::set<std::string> outputNames;
  const auto addOutput = [&](const std::string& name, const Value& value, int position, int at) {
    if (!value.isNumber()) {
      throw SderivError(
          "resolve", "the output `" + name + "` is a number, not " + described(value), at);
    }
    if (!outputNames.insert(name).second) {
      throw SderivError("resolve", "the output `" + name + "` is given twice", position);
    }
    roots.emplace_back(name, value.node);
    rootPositions.push_back(position);
  };
  // a field of a record is an output of its name
  const auto addFields = [&](const Value& record, int position) {
    for (std::size_t i = 0; i < record.items().size(); ++i) {
      addOutput(record.names()[i], record.items()[i], position, position);
    }
  };
  for (const auto& [kind, index] : parsed.outputOrder) {
    switch (kind) {
    case OutputKind::Named: {
      // `out v = e`: an output, no definition
      const NamedValue& output = parsed.named[index];
      addOutput(output.name,
                lowering.lowerValue(output.value),
                output.position,
                surface[output.value].position);
      break;
    }
    case OutputKind::Definition: {
      // `out def v = e` and `out def f(x) = e`: a number is the output of its name
      const SurfaceId id = parsed.exports[index];
      const Value value = lowering.lowerOutput(id);
      if (value.shape == Value::Shape::Record) {
        addFields(value, surface[id].position);
      } else {
        addOutput(surface[id].text, value, surface[id].position, surface[id].position);
      }
      break;
    }
    case OutputKind::Spread: {
      // `out e`
      const SurfaceId id = parsed.spreads[index];
      const Value record = lowering.lowerValue(id);
      if (record.shape != Value::Shape::Record) {
        throw SderivError("resolve",
                          "`out` of an expression gives the fields of a record as outputs, and "
                          "this is " +
                              described(record) + "; `out v = e` gives one output",
                          surface[id].position);
      }
      addFields(record, surface[id].position);
      break;
    }
    }
  }

  // the next values of the states: a state of an array or a record is a state of the program per
  // number, `s[0]`, `s.v`, whose next value is the number of the next value of the same place
  std::vector<StateLeaf> stateLeaves;
  for (const auto& state : parsed.states) {
    const Value& initial = lowering.initialOfState(state.name);
    std::vector<std::string> names;
    leafNames(initial, state.name, names);
    const std::vector<double> numbers = lowering.fixedNumbersOf(initial);
    const auto nexts = lowering.leavesOfShape(
        nextValues.at(state.name), initial, "the next value of the state `" + state.name + "`");
    for (std::size_t i = 0; i < names.size(); ++i) {
      stateLeaves.push_back(StateLeaf{.name = names[i],
                                      .initial = numbers[i],
                                      .next = nexts[i],
                                      .type = state.type,
                                      .position = state.position});
    }
  }
  // and those of the checks
  std::vector<NodeId> checkRoots;
  for (const auto& check : parsed.checks) {
    checkRoots.push_back(lowering.lower(check.first, "the condition of a check"));
  }
  // and after those the module declares the states of the expressions, those that anything reads
  {
    std::vector<NodeId> read = checkRoots;
    for (const auto& [name, root] : roots) {
      read.push_back(root);
    }
    for (const auto& leaf : stateLeaves) {
      read.push_back(leaf.next);
    }
    const auto kept = lowering.statesRead(std::move(read));
    stateLeaves.insert(stateLeaves.end(), kept.begin(), kept.end());
  }
  program.setCallInterval(lowering.resolveInterval());

  // the inputs, those the module does not read too, as in the program of a core file
  for (const auto& [name, position] : lowering.inputNames()) {
    program.addInput(name, reader::scripting::DataType::F64);
  }
  for (const auto& [name, root] : roots) {
    program.addOutput(name, reader::scripting::DataType::F64, root);
  }
  for (const auto& leaf : stateLeaves) {
    program.addState(leaf.name, leaf.initial, leaf.next, leaf.type);
  }
  for (std::size_t i = 0; i < parsed.checks.size(); ++i) {
    program.addCheck(checkRoots[i], parsed.checks[i].second);
  }

  // where they come from (`meta line` of the core format): the definitions, the states, the
  // outputs and the conditions of the checks
  const auto at = [&](int offset) {
    const ModuleSource& module = moduleAt(sources, std::max(offset, 0));
    const CorePosition position =
        lineTables[static_cast<std::size_t>(&module - sources.data())].positionOf(
            static_cast<std::size_t>(std::max(offset, 0) - module.base),
            module.base == 0 ? options.file : module.file);
    return SourcePosition{.file = position.file, .line = position.line, .column = position.column};
  };
  // a `meta line` gives where a definition, a state or an output comes from in place of its
  // position in this file, which a generated file is not the source of: a definition of the name,
  // else a state, else an output, as the core format resolves it
  std::vector<SourceOf> lines;
  std::set<std::pair<SourceOf::What, std::string>> lined;
  for (const auto& declaration : parsed.meta) {
    const auto& values = declaration.entry.values;
    if (declaration.entry.key != "line") {
      continue;
    }
    if (values.size() != 4 || !values[0].quoted || !values[1].quoted || values[2].quoted ||
        values[3].quoted) {
      throw SderivError(
          "parse",
          "`meta line` names a definition, state or output, then the file, the line "
          "and the column it comes from: `meta line = \"t4\", \"model.sderiv\", 12, 9`",
          declaration.position);
    }
    const std::string& name = values[0].text;
    const SourcePosition position{.file = values[1].text,
                                  .line = std::stoi(values[2].text),
                                  .column = std::stoi(values[3].text)};
    if (defNames.count(name) != 0) {
      // of a definition the program does not read, nothing
      if (const auto node = lowering.definition(name); node.has_value()) {
        lines.push_back(SourceOf{.what = SourceOf::What::Node,
                                 .node = *node,
                                 .name = std::string(),
                                 .position = position});
      }
      lined.emplace(SourceOf::What::Node, name);
    } else if (std::any_of(stateLeaves.begin(), stateLeaves.end(), [&](const auto& leaf) {
                 return leaf.name == name;
               })) {
      lines.push_back(SourceOf{
          .what = SourceOf::What::State, .node = NoNode, .name = name, .position = position});
      lined.emplace(SourceOf::What::State, name);
    } else if (std::any_of(roots.begin(), roots.end(), [&](const auto& root) {
                 return root.first == name;
               })) {
      lines.push_back(SourceOf{
          .what = SourceOf::What::Output, .node = NoNode, .name = name, .position = position});
      lined.emplace(SourceOf::What::Output, name);
    } else {
      throw SderivError("parse",
                        "`meta line` names `" + name +
                            "`, which is no definition, state or output of the module",
                        declaration.position);
    }
  }
  for (const SurfaceId id : parsed.defs) {
    if (!surface[id].params.empty() || lined.count({SourceOf::What::Node, surface[id].text}) != 0) {
      continue;
    }
    if (const auto node = lowering.definition(surface[id].text); node.has_value()) {
      program.addSource(SourceOf{.what = SourceOf::What::Node,
                                 .node = *node,
                                 .name = std::string(),
                                 .position = at(surface[id].position)});
    }
  }
  for (std::size_t i = 0; i < roots.size(); ++i) {
    if (lined.count({SourceOf::What::Output, roots[i].first}) == 0) {
      program.addSource(SourceOf{.what = SourceOf::What::Output,
                                 .node = NoNode,
                                 .name = roots[i].first,
                                 .position = at(rootPositions[i])});
    }
  }
  for (const auto& leaf : stateLeaves) {
    if (lined.count({SourceOf::What::State, leaf.name}) == 0) {
      program.addSource(SourceOf{.what = SourceOf::What::State,
                                 .node = NoNode,
                                 .name = leaf.name,
                                 .position = at(leaf.position)});
    }
  }
  for (auto& line : lines) {
    program.addSource(std::move(line));
  }
  for (std::size_t i = 0; i < parsed.checks.size(); ++i) {
    program.addSource(SourceOf{.what = SourceOf::What::Node,
                               .node = checkRoots[i],
                               .name = std::string(),
                               .position = at(surface[parsed.checks[i].first].position)});
  }
  // a program that is unusually large, and what most of it is of, whose nodes are those before the
  // checks of the blocks join it
  const bool large = options.warn && program.arena().size() >= UnusualOperations;
  const auto largest = large ? lowering.largestShare() : std::nullopt;
  if (lowering.guards()) {
    program = checkedProgram(program, lowering, at);
  }
  const std::size_t operations = large ? operationsOf(program) : 0;
  if (auto warning = sizeWarning(operations); !warning.empty()) {
    if (largest.has_value()) {
      warning += "; " +
                 (largest->operations == operations ? "all" : std::to_string(largest->operations)) +
                 " of them are of " + largest->what + " at " + at(largest->position).text();
      if (const auto& [function, position] = largest->call; position >= 0) {
        warning += " (in the call of `" + function + "` at " + at(position).text() + ")";
      }
    }
    options.warn(warning);
  }
}

} // namespace

namespace {

/// Compiles the module `source` into `program`. An error is at its line and column, in `source` or
/// in a module it imports, and says in which call of `source`.
void compileSource(const std::string& source, const SderivOptions& options, Program& program) {
  std::vector<ModuleSource> sources{ModuleSource{.file = options.file, .text = source, .base = 0}};
  try {
    compileModules(source, options, program, sources);
  } catch (const CoreError&) {
    throw;
  } catch (const SderivError& error) {
    if (error.position() < 0) {
      throw;
    }
    const auto located = [&](int position) {
      const ModuleSource& module = moduleAt(sources, position);
      return positionOf(module.text, static_cast<std::size_t>(position - module.base), module.file);
    };
    std::string what = error.what();
    if (error.call().position >= 0) {
      const CorePosition at = located(error.call().position);
      what += " (in the call of `" + error.call().function + "` at " +
              SourcePosition{.file = at.file, .line = at.line, .column = at.column}.text() + ")";
    }
    throw CoreError(located(error.position()), what);
  }
}

/// The input channels of the data on the mesh of `program`, `d.c`, after all its other inputs, in
/// the order of the datasets and their components: the order a core file gives them, where its
/// declarations make them.
void addCellChannels(Program& program) {
  for (const auto& desc : program.grids()) {
    if (reader::datafield::sampledAtCoordinates(desc.kind)) {
      continue;
    }
    for (const auto& component : desc.componentNames) {
      const std::string channel = desc.name + "." + component;
      for (const auto& input : program.inputs()) {
        if (input.name == channel) {
          throw SderivError("dataset",
                            "the input `" + channel +
                                "` has the name of a component of the "
                                "data on the mesh `" +
                                desc.name + "`",
                            -1);
        }
      }
      program.addInput(channel, reader::scripting::DataType::F64);
    }
  }
}

} // namespace

Program compileSderivModule(const std::string& source) {
  return compileSderivModule(source, SderivOptions{});
}

namespace {

/// The record types registered, and what guards them.
std::mutex& recordTypesMutex() {
  static std::mutex mutex;
  return mutex;
}
std::map<std::string, std::vector<std::string>>& recordTypeTable() {
  static std::map<std::string, std::vector<std::string>> table;
  return table;
}

} // namespace

void registerRecordType(const std::string& name, const std::vector<std::string>& fields) {
  const std::lock_guard lock(recordTypesMutex());
  recordTypeTable()[name] = fields;
}

std::map<std::string, std::vector<std::string>> recordTypes() {
  const std::lock_guard lock(recordTypesMutex());
  return recordTypeTable();
}

Program compileSderivModule(const std::string& source, const SderivOptions& options) {
  // for what the program fixes, which is the same in every build
  const SubnormalNumbers subnormal;
  if (isCoreText(source)) {
    auto core = loadCore(source, options.file);
    if (const auto warning = options.warn ? sizeWarning(operationsOf(core)) : std::string();
        !warning.empty()) {
      options.warn(warning);
    }
    return core;
  }
  Program program;
  compileSource(source, options, program);
  addCellChannels(program);
  validate(program);
  return program;
}

} // namespace seissol::expr
