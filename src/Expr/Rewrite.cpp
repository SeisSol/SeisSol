// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Rewrite.h"

#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Types.h"
#include "Reader/Scripting/DataTable.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

/// The nodes the roots and state roots reach. The arena is topologically ordered by id, so a
/// rebuild in ascending id order meets every operand before its users.
std::vector<char> reachable(const Program& program) {
  const Arena& arena = program.arena();
  std::vector<char> seen(arena.size(), 0);
  std::vector<NodeId> stack;
  std::vector<NodeId> kids;
  for (const NodeId root : program.roots()) {
    stack.push_back(root);
  }
  for (const auto& state : program.state()) {
    stack.push_back(state.root);
  }
  for (const auto& check : program.checks()) {
    stack.push_back(check.root);
  }
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (id == NoNode || seen[id] != 0) {
      continue;
    }
    seen[id] = 1;
    arena.children(id, kids);
    for (const NodeId kid : kids) {
      stack.push_back(kid);
    }
  }
  return seen;
}

} // namespace

void substituteChannels(Program& program,
                        const std::map<std::string, ChannelBuilder>& builders,
                        bool keepInputs) {
  const Arena& old = program.arena();
  std::unordered_set<std::string> inputs;
  for (const auto& input : program.inputs()) {
    inputs.insert(input.name);
  }

  Program rebuilt;
  rebuilt.setComputeType(program.computeType());
  rebuilt.setCallInterval(program.callInterval());
  for (const auto& grid : program.grids()) {
    rebuilt.internGrid(grid);
  }
  for (const auto& spec : program.matrices()) {
    rebuilt.internMatrix(spec.name, spec.shape);
  }
  for (const auto& spec : program.blocks()) {
    rebuilt.internBlock(spec.name, spec.length);
  }

  // Bottom-up over the reachable nodes, with interning on reinsertion: two reads of the same
  // channel become one contraction node, and so does a contraction an earlier rewrite produced.
  Arena& arena = rebuilt.arena();
  const auto live = reachable(program);
  std::vector<NodeId> map(old.size(), NoNode);
  std::vector<NodeId> coordinates;
  for (NodeId id = 0; id < static_cast<NodeId>(old.size()); ++id) {
    if (live[id] == 0) {
      continue;
    }
    const Node& node = old[id];
    switch (node.kind) {
    case Kind::Const:
      map[id] = arena.konst(node.value, node.type);
      break;
    case Kind::Field: {
      const std::string& name = old.channelName(node.ch);
      const auto builder = builders.find(name);
      map[id] = (builder != builders.end() && inputs.count(name) != 0)
                    ? builder->second(arena)
                    : arena.field(arena.channel(name), node.type);
      break;
    }
    case Kind::Cast:
      map[id] = arena.cast(node.type, map[node.a]);
      break;
    case Kind::PW:
      switch (arity(node.fn)) {
      case 1:
        map[id] = arena.pw(node.fn, map[node.a], node.type);
        break;
      case 2:
        map[id] = arena.pw(node.fn, map[node.a], map[node.b], node.type);
        break;
      default:
        map[id] = arena.pw(node.fn, map[node.a], map[node.b], map[node.c], node.type);
        break;
      }
      break;
    case Kind::Lookup: {
      coordinates.clear();
      const NodeId* args = old.args(node);
      for (std::int32_t i = 0; i < node.argCount; ++i) {
        coordinates.push_back(map[args[i]]);
      }
      map[id] = arena.lookup(node.grid, node.comp, coordinates, node.type);
      break;
    }
    case Kind::Contract:
      map[id] = arena.contract(node.matrix, node.block, node.type);
      break;
    case Kind::Percentile: {
      coordinates.clear();
      const NodeId* args = old.args(node);
      for (std::int32_t i = 0; i < node.argCount; ++i) {
        coordinates.push_back(map[args[i]]);
      }
      map[id] = arena.percentile(map[node.a], coordinates, node.type);
      break;
    }
    case Kind::GridParam:
    case Kind::GridLoad:
      throw std::invalid_argument(
          "expr: a written-out lookup reached a rewrite of the program of a frontend");
    }
  }

  // The signature in its old order, minus the inputs nothing reads any more (or, with
  // `keepInputs`, minus those replaced), plus the channels the builders introduced, in the order
  // they were created.
  std::unordered_set<std::string> states;
  for (const auto& state : program.state()) {
    states.insert(state.name);
  }
  for (const auto& input : program.inputs()) {
    if (arena.findChannel(input.name) >= 0) {
      rebuilt.addInput(input.name, input.type);
    } else if (keepInputs && builders.count(input.name) == 0) {
      static_cast<void>(arena.channel(input.name));
      rebuilt.addInput(input.name, input.type);
    }
  }
  for (std::size_t ch = 0; ch < arena.channelCount(); ++ch) {
    const std::string& name = arena.channelName(static_cast<int>(ch));
    if (inputs.count(name) == 0 && states.count(name) == 0) {
      rebuilt.addInput(name, reader::scripting::DataType::F64);
    }
  }
  for (const auto& state : program.state()) {
    rebuilt.addState(state.name, state.initial, map[state.root], state.type);
  }
  for (std::size_t i = 0; i < program.outputs().size(); ++i) {
    rebuilt.addOutput(
        program.outputs()[i].name, program.outputs()[i].type, map[program.roots()[i]]);
  }
  for (const auto& check : program.checks()) {
    rebuilt.addCheck(map[check.root], check.message, check.names);
  }
  for (const auto& entry : program.meta()) {
    rebuilt.addMeta(entry);
  }
  for (const auto& source : program.sources()) {
    SourceOf carried = source;
    if (source.what == SourceOf::What::Node) {
      if (source.node == NoNode || static_cast<std::size_t>(source.node) >= map.size() ||
          map[static_cast<std::size_t>(source.node)] == NoNode) {
        continue;
      }
      carried.node = map[static_cast<std::size_t>(source.node)];
    }
    rebuilt.addSource(std::move(carried));
  }

  validate(rebuilt);
  program = std::move(rebuilt);
}

void substituteByContraction(Program& program,
                             MatrixId matrix,
                             const std::map<std::string, BlockId>& blocks) {
  if (matrix < 0 || static_cast<std::size_t>(matrix) >= program.matrices().size()) {
    throw std::invalid_argument("expr: contraction against the undeclared matrix id " +
                                std::to_string(matrix));
  }
  std::map<std::string, ChannelBuilder> builders;
  for (const auto& [name, block] : blocks) {
    builders.emplace(
        name, [matrix, block = block](Arena& arena) { return arena.contract(matrix, block); });
  }
  substituteChannels(program, builders);
}

void supplyRunInputs(Program& program) {
  std::map<std::string, ChannelBuilder> builders;
  for (const auto& [name, value] : scriptSettings().runInputs) {
    const bool reads = std::any_of(program.inputs().begin(),
                                   program.inputs().end(),
                                   [&](const auto& input) { return input.name == name; });
    if (reads) {
      builders.emplace(name, [value = value](Arena& arena) { return arena.konst(value); });
    }
  }
  if (!builders.empty()) {
    substituteChannels(program, builders, true);
  }
}

NodeId replaceChannels(Arena& arena,
                       NodeId root,
                       const std::unordered_map<int, NodeId>& replacements,
                       std::unordered_map<NodeId, NodeId>& memo) {
  if (root == NoNode) {
    return root;
  }
  const auto found = memo.find(root);
  if (found != memo.end()) {
    return found->second;
  }
  // a copy: interning a node below may move the nodes of the arena
  const Node node = arena[root];
  NodeId result = root;
  switch (node.kind) {
  case Kind::Const:
  case Kind::Contract:
    break;
  case Kind::Field: {
    const auto replacement = replacements.find(node.ch);
    if (replacement != replacements.end()) {
      result = replacement->second;
    }
    break;
  }
  case Kind::PW: {
    const int count = arity(node.fn);
    const NodeId a = replaceChannels(arena, node.a, replacements, memo);
    const NodeId b = count > 1 ? replaceChannels(arena, node.b, replacements, memo) : NoNode;
    const NodeId c = count > 2 ? replaceChannels(arena, node.c, replacements, memo) : NoNode;
    if (a != node.a || b != node.b || c != node.c) {
      if (count == 1) {
        result = arena.pw(node.fn, a, node.type);
      } else if (count == 2) {
        result = arena.pw(node.fn, a, b, node.type);
      } else {
        result = arena.pw(node.fn, a, b, c, node.type);
      }
    }
    break;
  }
  case Kind::Cast: {
    const NodeId a = replaceChannels(arena, node.a, replacements, memo);
    if (a != node.a) {
      result = arena.cast(node.type, a);
    }
    break;
  }
  case Kind::Lookup: {
    std::vector<NodeId> coordinates(arena.args(node), arena.args(node) + node.argCount);
    bool changed = false;
    for (auto& coordinate : coordinates) {
      const NodeId replaced = replaceChannels(arena, coordinate, replacements, memo);
      changed |= replaced != coordinate;
      coordinate = replaced;
    }
    if (changed) {
      result = arena.lookup(node.grid, node.comp, coordinates, node.type);
    }
    break;
  }
  case Kind::Percentile: {
    std::vector<NodeId> values(arena.args(node), arena.args(node) + node.argCount);
    const NodeId p = replaceChannels(arena, node.a, replacements, memo);
    bool changed = p != node.a;
    for (auto& value : values) {
      const NodeId replaced = replaceChannels(arena, value, replacements, memo);
      changed |= replaced != value;
      value = replaced;
    }
    if (changed) {
      result = arena.percentile(p, values, node.type);
    }
    break;
  }
  default:
    throw std::invalid_argument(std::string("cannot replace the channels below a node of kind ") +
                                name(node.kind));
  }
  memo.emplace(root, result);
  return result;
}

namespace {

/// The grids, matrices and blocks of a source program, as they are declared in the program its
/// nodes are added to: declared there when first used, unless declared beforehand.
struct Imports {
  explicit Imports(const Program& source) : source(&source) {}
  const Program* source;
  std::unordered_map<GridId, GridId> grids;
  std::unordered_map<MatrixId, MatrixId> matrices;
  std::unordered_map<BlockId, BlockId> blocks;
  std::unordered_map<NodeId, NodeId> nodes;
  /// the node of the source that one stands for, itself where empty
  std::function<NodeId(NodeId)> standsFor;

  GridId grid(Program& target, GridId id) {
    const auto found = grids.find(id);
    if (found != grids.end()) {
      return found->second;
    }
    const auto imported = target.internGrid(source->grids().at(static_cast<std::size_t>(id)));
    grids.emplace(id, imported);
    return imported;
  }
  MatrixId matrix(Program& target, MatrixId id) {
    const auto found = matrices.find(id);
    if (found != matrices.end()) {
      return found->second;
    }
    const auto& spec = source->matrices().at(static_cast<std::size_t>(id));
    const auto imported = target.internMatrix(spec.name, spec.shape);
    matrices.emplace(id, imported);
    return imported;
  }
  BlockId block(Program& target, BlockId id) {
    const auto found = blocks.find(id);
    if (found != blocks.end()) {
      return found->second;
    }
    const auto& spec = source->blocks().at(static_cast<std::size_t>(id));
    const auto imported = target.internBlock(spec.name, spec.length);
    blocks.emplace(id, imported);
    return imported;
  }
};

/// `root` of the program `imports.source`, built in `target`, whose channels are those of the same
/// names.
NodeId importNode(Program& target, NodeId root, Imports& imports) {
  if (root == NoNode) {
    return root;
  }
  const auto found = imports.nodes.find(root);
  if (found != imports.nodes.end()) {
    return found->second;
  }
  if (const NodeId other = imports.standsFor ? imports.standsFor(root) : root; other != root) {
    const NodeId imported = importNode(target, other, imports);
    imports.nodes.emplace(root, imported);
    return imported;
  }
  const Arena& source = imports.source->arena();
  const Node node = source[root];
  NodeId result = NoNode;
  switch (node.kind) {
  case Kind::Const:
    result = target.arena().konst(node.value, node.type);
    break;
  case Kind::Field:
    result = target.arena().field(target.arena().channel(source.channelName(node.ch)), node.type);
    break;
  case Kind::Cast:
    result = target.arena().cast(node.type, importNode(target, node.a, imports));
    break;
  case Kind::PW: {
    const int count = arity(node.fn);
    const NodeId a = importNode(target, node.a, imports);
    const NodeId b = count > 1 ? importNode(target, node.b, imports) : NoNode;
    const NodeId c = count > 2 ? importNode(target, node.c, imports) : NoNode;
    if (count == 1) {
      result = target.arena().pw(node.fn, a, node.type);
    } else if (count == 2) {
      result = target.arena().pw(node.fn, a, b, node.type);
    } else {
      result = target.arena().pw(node.fn, a, b, c, node.type);
    }
    break;
  }
  case Kind::Lookup: {
    std::vector<NodeId> coordinates(source.args(node), source.args(node) + node.argCount);
    for (auto& coordinate : coordinates) {
      coordinate = importNode(target, coordinate, imports);
    }
    const auto grid = imports.grid(target, node.grid);
    result = target.arena().lookup(grid, node.comp, coordinates, node.type);
    break;
  }
  case Kind::Contract: {
    const auto matrix = imports.matrix(target, node.matrix);
    const auto block = imports.block(target, node.block);
    result = target.arena().contract(matrix, block, node.type);
    break;
  }
  case Kind::Percentile: {
    std::vector<NodeId> values(source.args(node), source.args(node) + node.argCount);
    for (auto& value : values) {
      value = importNode(target, value, imports);
    }
    const NodeId p = importNode(target, node.a, imports);
    result = target.arena().percentile(p, values, node.type);
    break;
  }
  default:
    throw std::invalid_argument(std::string("cannot rebuild a program with a node of kind ") +
                                name(node.kind));
  }
  imports.nodes.emplace(root, result);
  return result;
}

/// The sources of `from` (Program::sources()) for what `to` keeps of it: a definition where
/// `imports` built its node, a state or an output where `to` has one of its name.
void carrySources(const Program& from, Program& to, const Imports& imports) {
  for (const auto& source : from.sources()) {
    SourceOf carried = source;
    if (source.what == SourceOf::What::Node) {
      const auto found = imports.nodes.find(source.node);
      if (found == imports.nodes.end()) {
        continue;
      }
      carried.node = found->second;
    } else if (source.what == SourceOf::What::State) {
      if (std::none_of(to.state().begin(), to.state().end(), [&](const StateSpec& state) {
            return state.name == source.name;
          })) {
        continue;
      }
    } else if (std::none_of(to.outputs().begin(), to.outputs().end(), [&](const VarSpec& output) {
                 return output.name == source.name;
               })) {
      continue;
    }
    to.addSource(std::move(carried));
  }
}

template <typename Spec>
const Spec* findByName(const std::vector<Spec>& specs, const std::string& name) {
  for (const auto& spec : specs) {
    if (spec.name == name) {
      return &spec;
    }
  }
  return nullptr;
}

} // namespace

std::vector<NodeId> importNodes(Program& target,
                                const Program& source,
                                const std::vector<NodeId>& roots,
                                const std::function<NodeId(NodeId)>& standsFor) {
  Imports imports(source);
  imports.standsFor = standsFor;
  std::vector<NodeId> imported;
  imported.reserve(roots.size());
  for (const NodeId root : roots) {
    imported.push_back(importNode(target, root, imports));
  }
  return imported;
}

Contractions contractionsOf(const Program& program) {
  const Arena& arena = program.arena();
  std::vector<NodeId> roots = program.roots();
  for (const auto& state : program.state()) {
    roots.push_back(state.root);
  }
  for (const auto& check : program.checks()) {
    roots.push_back(check.root);
  }
  std::vector<char> seen(arena.size(), 0);
  std::vector<NodeId> stack(roots.begin(), roots.end());
  std::vector<NodeId> kids;
  Contractions contractions;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (id == NoNode || seen[static_cast<std::size_t>(id)] != 0) {
      continue;
    }
    seen[static_cast<std::size_t>(id)] = 1;
    if (arena[id].kind == Kind::Contract) {
      contractions.nodes.push_back(id);
    }
    arena.children(id, kids);
    stack.insert(stack.end(), kids.begin(), kids.end());
  }
  std::sort(contractions.nodes.begin(), contractions.nodes.end());
  for (const NodeId id : contractions.nodes) {
    const Node& node = arena[id];
    contractions.names.push_back(program.matrices().at(static_cast<std::size_t>(node.matrix)).name +
                                 "." +
                                 program.blocks().at(static_cast<std::size_t>(node.block)).name);
  }
  return contractions;
}

Program contractionsAsInputs(const Program& program, const Contractions& contractions) {
  Program result;
  result.setComputeType(program.computeType());
  result.setCallInterval(program.callInterval());
  for (const auto& input : program.inputs()) {
    result.addInput(input.name, input.type);
  }
  Imports imports(program);
  for (std::size_t c = 0; c < contractions.nodes.size(); ++c) {
    result.addInput(contractions.names[c], reader::scripting::DataType::F64);
    imports.nodes.emplace(contractions.nodes[c],
                          result.arena().field(result.arena().channel(contractions.names[c]),
                                               program.arena()[contractions.nodes[c]].type));
  }
  for (const auto& state : program.state()) {
    result.addState(state.name, state.initial, importNode(result, state.root, imports), state.type);
  }
  for (std::size_t o = 0; o < program.outputs().size(); ++o) {
    result.addOutput(program.outputs()[o].name,
                     program.outputs()[o].type,
                     importNode(result, program.roots()[o], imports));
  }
  for (const auto& check : program.checks()) {
    result.addCheck(importNode(result, check.root, imports), check.message, check.names);
  }
  for (const auto& entry : program.meta()) {
    result.addMeta(entry);
  }
  carrySources(program, result, imports);
  return result;
}

Program mergePrograms(const Program& first, const Program& second) {
  if (first.callInterval() != second.callInterval()) {
    throw std::invalid_argument("they are called at different intervals");
  }
  for (const auto& output : second.outputs()) {
    if (findByName(first.outputs(), output.name) != nullptr) {
      throw std::invalid_argument("both give the output `" + output.name + "`");
    }
  }
  for (const auto& state : second.state()) {
    if (findByName(first.state(), state.name) != nullptr) {
      throw std::invalid_argument("both declare the state `" + state.name + "`");
    }
    if (findByName(first.inputs(), state.name) != nullptr) {
      throw std::invalid_argument("`" + state.name +
                                  "` is a state of one and an input of the other");
    }
  }
  for (const auto& state : first.state()) {
    if (findByName(second.inputs(), state.name) != nullptr) {
      throw std::invalid_argument("`" + state.name +
                                  "` is a state of one and an input of the other");
    }
  }
  for (const auto& input : second.inputs()) {
    const auto* other = findByName(first.inputs(), input.name);
    if (other != nullptr && other->type != input.type) {
      throw std::invalid_argument("both read `" + input.name + "`, with different types");
    }
  }

  Program merged = first;
  if (second.computeType() == ComputeType::F64) {
    merged.setComputeType(ComputeType::F64);
  }
  Imports imports(second);
  for (std::size_t i = 0; i < second.grids().size(); ++i) {
    imports.grid(merged, static_cast<GridId>(i));
  }
  for (std::size_t i = 0; i < second.matrices().size(); ++i) {
    imports.matrix(merged, static_cast<MatrixId>(i));
  }
  for (std::size_t i = 0; i < second.blocks().size(); ++i) {
    imports.block(merged, static_cast<BlockId>(i));
  }
  for (const auto& input : second.inputs()) {
    if (findByName(merged.inputs(), input.name) == nullptr) {
      merged.addInput(input.name, input.type);
    }
  }
  for (std::size_t i = 0; i < second.outputs().size(); ++i) {
    const auto& output = second.outputs()[i];
    merged.addOutput(output.name, output.type, importNode(merged, second.roots()[i], imports));
  }
  for (const auto& state : second.state()) {
    merged.addState(state.name, state.initial, importNode(merged, state.root, imports), state.type);
  }
  for (const auto& check : second.checks()) {
    merged.addCheck(importNode(merged, check.root, imports), check.message, check.names);
  }
  carrySources(second, merged, imports);
  validate(merged);
  return merged;
}

namespace {

/// The states of `program` whose next values `root` reads, each by the first one with that next
/// value: where outputsOfStates() reads them.
std::set<std::string> statesReadNext(const Program& program, NodeId root) {
  std::unordered_map<NodeId, std::string> stateOfNext;
  for (const auto& state : program.state()) {
    stateOfNext.emplace(state.root, state.name);
  }
  std::set<std::string> states;
  std::vector<NodeId> stack{root};
  std::vector<NodeId> kids;
  std::unordered_set<NodeId> seen;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (id == NoNode || !seen.insert(id).second) {
      continue;
    }
    if (const auto found = stateOfNext.find(id); found != stateOfNext.end()) {
      states.insert(found->second);
      continue;
    }
    program.arena().children(id, kids);
    stack.insert(stack.end(), kids.begin(), kids.end());
  }
  return states;
}

} // namespace

Program restrictProgram(const Program& program,
                        const std::function<bool(const std::string&)>& available,
                        const std::function<bool(const std::string&)>& wanted,
                        Restriction* restriction) {
  const auto& states = program.state();
  const auto isState = [&](const std::string& name) { return findByName(states, name) != nullptr; };

  // what the update of each state and each output reads
  std::vector<std::set<std::string>> stateReads;
  stateReads.reserve(states.size());
  for (const auto& state : states) {
    stateReads.push_back(channelsRead(program, {state.root}));
  }
  std::vector<std::set<std::string>> outputReads;
  outputReads.reserve(program.outputs().size());
  for (const auto root : program.roots()) {
    outputReads.push_back(channelsRead(program, {root}));
    // between two calls at an interval, a state has the value the output keeps, also where its
    // next value does not read it (`state last = 0 next v1`)
    if (program.callInterval().has_value()) {
      outputReads.back().merge(statesReadNext(program, root));
    }
  }

  // the states that can be computed: the ones that read only inputs that are there and states
  // that can be computed; and why the others cannot
  std::map<std::string, std::string> missing;
  bool changed = true;
  while (changed) {
    changed = false;
    for (std::size_t s = 0; s < states.size(); ++s) {
      if (missing.count(states[s].name) > 0) {
        continue;
      }
      for (const auto& read : stateReads[s]) {
        const auto lacking = isState(read) ? missing.find(read) : missing.end();
        if (isState(read) ? lacking != missing.end() : !available(read)) {
          missing.emplace(states[s].name, isState(read) ? lacking->second : read);
          changed = true;
          break;
        }
      }
    }
  }
  const auto lackingOf = [&](const std::set<std::string>& reads) -> std::string {
    for (const auto& read : reads) {
      if (isState(read)) {
        const auto lacking = missing.find(read);
        if (lacking != missing.end()) {
          return lacking->second;
        }
      } else if (!available(read)) {
        return read;
      }
    }
    return {};
  };

  // the outputs kept, and the states they need
  std::vector<std::size_t> kept;
  std::set<std::string> needed;
  std::vector<std::string> pending;
  for (std::size_t i = 0; i < program.outputs().size(); ++i) {
    const auto& name = program.outputs()[i].name;
    if (!wanted(name)) {
      if (restriction != nullptr) {
        restriction->unwanted.push_back(name);
      }
      continue;
    }
    const auto lacking = lackingOf(outputReads[i]);
    if (!lacking.empty()) {
      if (restriction != nullptr) {
        restriction->unavailable.emplace_back(name, lacking);
      }
      continue;
    }
    kept.push_back(i);
    for (const auto& read : outputReads[i]) {
      if (isState(read) && needed.insert(read).second) {
        pending.push_back(read);
      }
    }
  }
  // the checks that can be evaluated, which read only what is there: the others go with the outputs
  // of another configuration, as the outputs that read what is not there
  std::vector<std::size_t> keptChecks;
  std::vector<std::set<std::string>> checkReads;
  for (std::size_t c = 0; c < program.checks().size(); ++c) {
    checkReads.push_back(channelsRead(program, {program.checks()[c].root}));
    if (!lackingOf(checkReads[c]).empty()) {
      continue;
    }
    keptChecks.push_back(c);
    for (const auto& read : checkReads[c]) {
      if (isState(read) && needed.insert(read).second) {
        pending.push_back(read);
      }
    }
  }
  while (!pending.empty()) {
    const auto name = pending.back();
    pending.pop_back();
    for (std::size_t s = 0; s < states.size(); ++s) {
      if (states[s].name != name) {
        continue;
      }
      for (const auto& read : stateReads[s]) {
        if (isState(read) && needed.insert(read).second) {
          pending.push_back(read);
        }
      }
    }
  }

  // the inputs the rest reads, in their order
  std::set<std::string> read;
  for (const auto i : kept) {
    read.insert(outputReads[i].begin(), outputReads[i].end());
  }
  for (const auto c : keptChecks) {
    read.insert(checkReads[c].begin(), checkReads[c].end());
  }
  for (std::size_t s = 0; s < states.size(); ++s) {
    if (needed.count(states[s].name) > 0) {
      read.insert(stateReads[s].begin(), stateReads[s].end());
    }
  }

  Program restricted;
  restricted.setComputeType(program.computeType());
  restricted.setCallInterval(program.callInterval());
  for (const auto& input : program.inputs()) {
    if (read.count(input.name) > 0) {
      restricted.addInput(input.name, input.type);
    }
  }
  Imports imports(program);
  for (const auto i : kept) {
    const auto& output = program.outputs()[i];
    restricted.addOutput(
        output.name, output.type, importNode(restricted, program.roots()[i], imports));
  }
  for (const auto& state : states) {
    if (needed.count(state.name) > 0) {
      restricted.addState(
          state.name, state.initial, importNode(restricted, state.root, imports), state.type);
    }
  }
  for (const auto c : keptChecks) {
    const auto& check = program.checks()[c];
    restricted.addCheck(importNode(restricted, check.root, imports), check.message, check.names);
  }
  for (const auto& entry : program.meta()) {
    restricted.addMeta(entry);
  }
  carrySources(program, restricted, imports);
  // nothing left is a program that computes nothing, which its consumer skips
  if (!restricted.outputs().empty() || !restricted.state().empty() ||
      !restricted.checks().empty()) {
    validate(restricted);
  }
  return restricted;
}

namespace {

/// The states of `program` with their updates, and the checks `checks`, with the inputs they read.
Program updatesOf(const Program& program, const std::vector<CheckSpec>& checks) {
  std::set<std::string> read;
  for (const auto& state : program.state()) {
    const auto reads = channelsRead(program, {state.root});
    read.insert(reads.begin(), reads.end());
  }
  for (const auto& check : checks) {
    const auto reads = channelsRead(program, {check.root});
    read.insert(reads.begin(), reads.end());
  }
  Program part;
  part.setComputeType(program.computeType());
  for (const auto& input : program.inputs()) {
    if (read.count(input.name) > 0) {
      part.addInput(input.name, input.type);
    }
  }
  Imports imports(program);
  for (const auto& state : program.state()) {
    part.addState(state.name, state.initial, importNode(part, state.root, imports), state.type);
  }
  for (const auto& check : checks) {
    part.addCheck(importNode(part, check.root, imports), check.message, check.names);
  }
  for (const auto& entry : program.meta()) {
    part.addMeta(entry);
  }
  carrySources(program, part, imports);
  if (!part.state().empty()) {
    validate(part);
  }
  return part;
}

} // namespace

Program stateOf(const Program& program) {
  Program state = updatesOf(program, {});
  state.setCallInterval(program.callInterval());
  return state;
}

Program stepsOf(const Program& program) { return updatesOf(program, program.checks()); }

std::optional<Program> outputsOfStates(const Program& program) {
  if (program.state().empty() || program.outputs().empty()) {
    return std::nullopt;
  }

  // the nodes are made in a copy, whose nodes are then imported into the result
  Program work = program;
  Arena& arena = work.arena();
  // the next value of every state, and what holds it after a step: the state
  std::unordered_map<NodeId, NodeId> held;
  std::unordered_set<int> stateChannels;
  for (const auto& state : program.state()) {
    const int channel = arena.channel(state.name);
    stateChannels.insert(channel);
    held.emplace(state.root, arena.field(channel, state.type));
  }

  // an output reads a state only through its next value: below a next value, it is the update
  // that reads the previous value, which the step has done
  std::vector<NodeId> stack(program.roots().begin(), program.roots().end());
  std::vector<NodeId> kids;
  std::unordered_set<NodeId> seen;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (id == NoNode || !seen.insert(id).second || held.count(id) != 0) {
      continue;
    }
    if (arena[id].kind == Kind::Field && stateChannels.count(arena[id].ch) != 0) {
      return std::nullopt;
    }
    arena.children(id, kids);
    stack.insert(stack.end(), kids.begin(), kids.end());
  }

  // the outputs, each next value read as its state
  std::unordered_map<NodeId, NodeId> memo = held;
  std::vector<NodeId> outputs;
  outputs.reserve(program.roots().size());
  for (const NodeId root : program.roots()) {
    outputs.push_back(replaceChannels(arena, root, {}, memo));
  }
  const auto channels = channelsRead(work, outputs);

  Program written;
  written.setComputeType(program.computeType());
  for (const auto& input : program.inputs()) {
    if (channels.count(input.name) != 0) {
      written.addInput(input.name, input.type);
    }
  }
  Imports imports(work);
  for (const auto& state : program.state()) {
    const NodeId kept = arena.field(arena.channel(state.name), state.type);
    written.addState(state.name, state.initial, importNode(written, kept, imports), state.type);
  }
  for (std::size_t i = 0; i < program.outputs().size(); ++i) {
    written.addOutput(program.outputs()[i].name,
                      program.outputs()[i].type,
                      importNode(written, outputs[i], imports));
  }
  for (const auto& entry : program.meta()) {
    written.addMeta(entry);
  }
  carrySources(work, written, imports);
  validate(written);
  return written;
}

Program holdingOutputs(const Program& program,
                       const std::function<bool(const std::string&)>& lasting) {
  const Arena& arena = program.arena();
  std::unordered_set<NodeId> nextValues;
  std::unordered_set<std::string> names;
  for (const auto& state : program.state()) {
    nextValues.insert(state.root);
    names.insert(state.name);
  }
  const auto isState = [&](const std::string& name) {
    return findByName(program.state(), name) != nullptr;
  };
  for (const auto& input : program.inputs()) {
    names.insert(input.name);
  }

  // whether `root` is a value of the next values of states, and otherwise of what lasts
  const auto holds = [&](NodeId root) {
    bool readsState = false;
    std::vector<NodeId> stack{root};
    std::vector<NodeId> kids;
    std::unordered_set<NodeId> seen;
    while (!stack.empty()) {
      const NodeId id = stack.back();
      stack.pop_back();
      if (id == NoNode || !seen.insert(id).second) {
        continue;
      }
      if (nextValues.count(id) != 0) {
        readsState = true;
        continue;
      }
      const Node& node = arena[id];
      if (node.kind == Kind::Contract) {
        return false;
      }
      if (node.kind == Kind::Field) {
        const auto& name = arena.channelName(node.ch);
        if (isState(name) || !lasting(name)) {
          return false;
        }
      }
      arena.children(id, kids);
      stack.insert(stack.end(), kids.begin(), kids.end());
    }
    return readsState;
  };

  Program held = program;
  std::optional<Program> types;
  for (std::size_t o = 0; o < program.outputs().size(); ++o) {
    const NodeId root = program.roots()[o];
    // an output of the value of one before it reads the state of that one
    if (holds(root)) {
      continue;
    }
    if (!types.has_value()) {
      types = typed(program);
    }
    std::string name = "out." + program.outputs()[o].name;
    while (!names.insert(name).second) {
      name += '_';
    }
    held.addState(name, 0.0, root, types->arena()[types->roots()[o]].type);
    nextValues.insert(root);
  }
  validate(held);
  return held;
}

} // namespace seissol::expr
