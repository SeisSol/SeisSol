// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/Program.h"

#include "Expr/Ir.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "utils/logger.h"

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::expr {

namespace {

constexpr std::uint64_t FnvOffset = 0xCBF29CE484222325ULL;
constexpr std::uint64_t FnvPrime = 0x100000001B3ULL;

std::uint64_t fnv1a(const std::string& s) {
  std::uint64_t h = FnvOffset;
  for (const char c : s) {
    h ^= static_cast<std::uint8_t>(c);
    h *= FnvPrime;
  }
  return h;
}

void appendHex(std::string& out, std::uint64_t v) {
  static constexpr char Digits[] = "0123456789abcdef";
  for (int shift = 60; shift >= 0; shift -= 4) {
    out.push_back(Digits[(v >> static_cast<unsigned>(shift)) & 0xFU]);
  }
}

void appendInt(std::string& out, std::int64_t v) { out += std::to_string(v); }

// Const is serialised by bit pattern for the same reason interning keys on it:
// a decimal spelling makes the formatting routine part of the program identity,
// and NaN payloads and signed zero survive neither round trip reliably.
std::uint64_t bits(double v) {
  std::uint64_t u = 0;
  std::memcpy(&u, &v, sizeof(u));
  return u;
}

// Resolves a Field's interned channel id to the index the emitter sees, which is
// either the input slot the gather writes or the persistent state slot.
class ChannelResolver {
  public:
  explicit ChannelResolver(const Program& program) {
    const Arena& arena = program.arena();
    for (std::size_t i = 0; i < program.inputs().size(); ++i) {
      const int ch = arena.findChannel(program.inputs()[i].name);
      if (ch >= 0) {
        inputIndex_.emplace(ch, static_cast<int>(i));
      }
    }
    for (std::size_t i = 0; i < program.state().size(); ++i) {
      const int ch = arena.findChannel(program.state()[i].name);
      if (ch >= 0) {
        stateIndex_.emplace(ch, static_cast<int>(i));
      }
    }
  }

  // Returns 'i' or 's' in `tag` and the index; false when the channel is bound
  // to neither, which validate() rejects.
  bool resolve(int channel, char& tag, int& index) const {
    const auto in = inputIndex_.find(channel);
    if (in != inputIndex_.end()) {
      tag = 'i';
      index = in->second;
      return true;
    }
    const auto st = stateIndex_.find(channel);
    if (st != stateIndex_.end()) {
      tag = 's';
      index = st->second;
      return true;
    }
    return false;
  }

  private:
  std::unordered_map<int, int> inputIndex_;
  std::unordered_map<int, int> stateIndex_;
};

// Deterministic depth-first post-order. The order depends only on the DAG shape
// and the root order, never on NodeId values, so two frontends that build the
// same expression in different construction orders agree.
class CanonicalWalk {
  public:
  CanonicalWalk(const Program& program, const ChannelResolver& resolver)
      : program_(program), resolver_(resolver), index_(program.arena().size(), -1) {}

  int visit(NodeId root) {
    // Explicit stack: machine-generated DAGs are deep enough that recursion here
    // is a stack-overflow waiting to happen (the sderiv walks use std::function
    // recursion and inherit that risk).
    struct Frame {
      NodeId node;
      std::size_t next;
    };
    std::vector<Frame> stack;
    std::vector<NodeId> kids;
    stack.push_back({.node = root, .next = 0});
    while (!stack.empty()) {
      Frame& top = stack.back();
      if (index_[top.node] >= 0) {
        stack.pop_back();
        continue;
      }
      program_.arena().children(top.node, kids);
      if (top.next < kids.size()) {
        const NodeId child = kids[top.next];
        ++top.next;
        if (index_[child] < 0) {
          stack.push_back({.node = child, .next = 0});
        }
        continue;
      }
      emit(top.node);
      stack.pop_back();
    }
    return index_[root];
  }

  [[nodiscard]] const std::string& text() const { return text_; }

  private:
  void emit(NodeId id) {
    const Arena& arena = program_.arena();
    const Node& n = arena[id];
    const int slot = counter_++;
    index_[id] = slot;

    appendInt(text_, slot);
    text_ += '=';
    text_ += name(n.kind);
    // the type where it is not the compute type, so that the form of a program without other
    // types stays what it was
    if (n.type != ValueType::Real) {
      text_ += ':';
      text_ += name(n.type);
    }
    switch (n.kind) {
    case Kind::Const:
      text_ += ' ';
      appendHex(text_, bits(n.value));
      break;
    case Kind::Field: {
      char tag = '?';
      int idx = -1;
      if (!resolver_.resolve(n.ch, tag, idx)) {
        logError() << "expr: channel" << arena.channelName(n.ch)
                   << "is neither an input nor a state; run validate() first";
      }
      text_ += ' ';
      text_ += tag;
      appendInt(text_, idx);
      break;
    }
    case Kind::PW:
      text_ += ' ';
      text_ += name(n.fn);
      appendOperands(id);
      break;
    case Kind::Lookup:
      text_ += ' ';
      appendInt(text_, n.grid);
      text_ += ':';
      appendInt(text_, n.comp);
      appendOperands(id);
      break;
    case Kind::Contract:
      text_ += ' ';
      appendInt(text_, n.matrix);
      text_ += ':';
      appendInt(text_, n.block);
      break;
    case Kind::Cast:
      appendOperands(id);
      break;
    case Kind::GridParam:
      text_ += ' ';
      appendInt(text_, n.grid);
      text_ += ':';
      appendInt(text_, n.comp);
      text_ += ':';
      appendInt(text_, n.axis);
      break;
    case Kind::GridLoad:
      text_ += ' ';
      appendInt(text_, n.grid);
      appendOperands(id);
      break;
    case Kind::Percentile:
      // the percentile, then the values
      appendOperands(id);
      break;
    }
    if (n.strict) {
      text_ += " strict";
    }
    text_ += '\n';
  }

  void appendOperands(NodeId id) {
    std::vector<NodeId> kids;
    program_.arena().children(id, kids);
    for (const NodeId k : kids) {
      text_ += ' ';
      appendInt(text_, index_[k]);
    }
  }

  const Program& program_;
  const ChannelResolver& resolver_;
  std::vector<int> index_;
  std::string text_;
  int counter_{0};
};

} // namespace

std::string SourcePosition::text() const {
  const std::string at = std::to_string(line) + ":" + std::to_string(column);
  return file.empty() ? at : file + ":" + at;
}

std::string fromText(const std::vector<SourcePosition>& positions) {
  std::string text;
  for (const auto& position : positions) {
    text += (text.empty() ? " (from " : ", ") + position.text();
  }
  return text.empty() ? text : text + ")";
}

std::string firstCheckText(const Program& program) {
  const auto& check = program.checks().at(0);
  return '"' + check.message + '"' + fromText(program.sourcesOfNode(check.root));
}

std::vector<NodeId> nodesRead(const Program& program) {
  const Arena& arena = program.arena();
  std::vector<NodeId> stack = program.roots();
  for (const StateSpec& state : program.state()) {
    stack.push_back(state.root);
  }
  for (const CheckSpec& check : program.checks()) {
    stack.push_back(check.root);
  }
  std::vector<bool> seen(arena.size(), false);
  std::vector<NodeId> nodes;
  while (!stack.empty()) {
    const NodeId id = stack.back();
    stack.pop_back();
    if (seen[static_cast<std::size_t>(id)]) {
      continue;
    }
    seen[static_cast<std::size_t>(id)] = true;
    nodes.push_back(id);
    const auto children = arena.children(id);
    stack.insert(stack.end(), children.begin(), children.end());
  }
  std::ranges::sort(nodes);
  return nodes;
}

std::size_t operationsOf(const Program& program) {
  const auto nodes = nodesRead(program);
  return static_cast<std::size_t>(std::count_if(nodes.begin(), nodes.end(), [&](NodeId id) {
    const Kind kind = program.arena()[id].kind;
    return kind != Kind::Const && kind != Kind::Field;
  }));
}

std::string sizeWarning(std::size_t operations) {
  return operations < UnusualOperations
             ? std::string()
             : "it has " + std::to_string(operations) +
                   " operations, and a compiler may take minutes for a kernel of so many";
}

std::vector<SourcePosition> Program::sourcesOfOutput(std::size_t o) const {
  std::vector<SourcePosition> positions;
  for (const auto& source : sources_) {
    if (source.what == SourceOf::What::Output && source.name == outputs_.at(o).name &&
        std::ranges::find(positions, source.position) == positions.end()) {
      positions.push_back(source.position);
    }
  }
  for (const auto& position : sourcesOfNode(roots_.at(o))) {
    if (std::ranges::find(positions, position) == positions.end()) {
      positions.push_back(position);
    }
  }
  return positions;
}

std::vector<SourcePosition> Program::sourcesOfNode(NodeId node) const {
  std::vector<SourcePosition> positions;
  for (const auto& source : sources_) {
    if (source.what == SourceOf::What::Node && source.node == node &&
        std::ranges::find(positions, source.position) == positions.end()) {
      positions.push_back(source.position);
    }
  }
  return positions;
}

std::string Program::canonicalForm() const {
  const ChannelResolver resolver(*this);
  CanonicalWalk walk(*this, resolver);

  std::string header = "expr1 ct";
  header += (computeType_ == ComputeType::F32 ? '4' : '8');
  header += '\n';
  if (callInterval_.has_value()) {
    header += "every ";
    appendHex(header, bits(*callInterval_));
    header += '\n';
  }
  for (std::size_t i = 0; i < grids_.size(); ++i) {
    header += "grid ";
    appendInt(header, static_cast<std::int64_t>(i));
    header += ' ';
    header += grids_[i].canonicalKey();
    header += '\n';
  }
  // Matrices and blocks by index and form only: their names reach the binding, not the emitter.
  for (std::size_t i = 0; i < matrices_.size(); ++i) {
    header += "matrix ";
    appendInt(header, static_cast<std::int64_t>(i));
    header += ' ';
    appendInt(header, static_cast<std::int64_t>(matrices_[i].shape.rows));
    header += 'x';
    appendInt(header, static_cast<std::int64_t>(matrices_[i].shape.cols));
    header += '/';
    appendInt(header, static_cast<std::int64_t>(matrices_[i].shape.leadingDimension));
    header += '\n';
  }
  for (std::size_t i = 0; i < blocks_.size(); ++i) {
    header += "block ";
    appendInt(header, static_cast<std::int64_t>(i));
    header += ' ';
    appendInt(header, static_cast<std::int64_t>(blocks_[i].length));
    header += '\n';
  }

  // Roots first, then state roots, both in declaration order: the two lists are
  // separate targets and swapping one for the other is a different kernel.
  std::string tail;
  for (const NodeId root : roots_) {
    tail += "out ";
    appendInt(tail, walk.visit(root));
    tail += '\n';
  }
  for (const StateSpec& s : state_) {
    tail += "state ";
    appendInt(tail, walk.visit(s.root));
    tail += ' ';
    appendHex(tail, bits(s.initial));
    if (s.type != ValueType::Real) {
      tail += ' ';
      tail += name(s.type);
    }
    tail += '\n';
  }
  // the checks by their conditions; their messages reach the report, not the kernel
  for (const CheckSpec& check : checks_) {
    tail += "check ";
    appendInt(tail, walk.visit(check.root));
    tail += '\n';
  }

  return header + walk.text() + tail;
}

std::uint64_t Program::fingerprint() const { return fnv1a(canonicalForm()); }

namespace {
ScriptSettings& settingsOfScripts() {
  static ScriptSettings settings;
  return settings;
}
} // namespace

void setScriptSettings(ScriptSettings settings) { settingsOfScripts() = std::move(settings); }

const ScriptSettings& scriptSettings() { return settingsOfScripts(); }

ComputeType stepComputeType(reader::scripting::DataType real) {
  if (const auto& chosen = scriptSettings().precision; chosen.has_value()) {
    return *chosen;
  }
  return real == reader::scripting::DataType::F32 ? ComputeType::F32 : ComputeType::F64;
}

void Program::addOutput(const std::string& name, reader::scripting::DataType type, NodeId root) {
  outputs_.push_back(VarSpec{.name = name, .type = type});
  roots_.push_back(root);
}

void Program::addInput(const std::string& name, reader::scripting::DataType type) {
  inputs_.push_back(VarSpec{.name = name, .type = type});
}

void Program::addState(const std::string& name, double initial, NodeId root, ValueType type) {
  state_.push_back(StateSpec{.name = name, .initial = initial, .root = root, .type = type});
}

MatrixId Program::internMatrix(const std::string& name, const MatrixShape& shape) {
  if (shape.rows == 0 || shape.cols == 0 || shape.leadingDimension < shape.rows) {
    throw std::invalid_argument("expr: matrix '" + name + "' has the invalid form " +
                                std::to_string(shape.rows) + "x" + std::to_string(shape.cols) +
                                " with leading dimension " +
                                std::to_string(shape.leadingDimension));
  }
  for (std::size_t i = 0; i < matrices_.size(); ++i) {
    if (matrices_[i].name == name) {
      if (matrices_[i].shape != shape) {
        throw std::invalid_argument("expr: matrix '" + name + "' is declared with two forms");
      }
      return static_cast<MatrixId>(i);
    }
  }
  if (!matrices_.empty() && matrices_.front().shape.rows != shape.rows) {
    throw std::invalid_argument("expr: matrix '" + name + "' has " + std::to_string(shape.rows) +
                                " rows, but the point set has " +
                                std::to_string(matrices_.front().shape.rows) + " points per cell");
  }
  matrices_.push_back(MatrixSpec{.name = name, .shape = shape});
  return static_cast<MatrixId>(matrices_.size() - 1);
}

BlockId Program::internBlock(const std::string& name, std::size_t length) {
  if (length == 0) {
    throw std::invalid_argument("expr: block '" + name + "' has no coefficients");
  }
  for (std::size_t i = 0; i < blocks_.size(); ++i) {
    if (blocks_[i].name == name) {
      if (blocks_[i].length != length) {
        throw std::invalid_argument("expr: block '" + name + "' is declared with two lengths");
      }
      return static_cast<BlockId>(i);
    }
  }
  blocks_.push_back(BlockSpec{.name = name, .length = length});
  return static_cast<BlockId>(blocks_.size() - 1);
}

GridId Program::internGrid(const reader::datafield::GridDesc& desc) {
  const std::string key = desc.canonicalKey() + '\x1d' + desc.sourceKey();
  for (std::size_t i = 0; i < grids_.size(); ++i) {
    const std::string other = grids_[i].canonicalKey() + '\x1d' + grids_[i].sourceKey();
    if (other == key) {
      return static_cast<GridId>(i);
    }
  }
  grids_.push_back(desc);
  return static_cast<GridId>(grids_.size() - 1);
}

void Program::addCheckOf(const Program& other, const CheckSpec& check, NodeId root) {
  addCheck(root, check.message, check.names);
  for (const auto& position : other.sourcesOfNode(check.root)) {
    addSource(SourceOf{
        .what = SourceOf::What::Node, .node = root, .name = std::string(), .position = position});
  }
}

void Program::keepChecks(const std::vector<bool>& keep) {
  std::vector<CheckSpec> kept;
  for (std::size_t c = 0; c < checks_.size(); ++c) {
    if (c >= keep.size() || keep[c]) {
      kept.push_back(std::move(checks_[c]));
    }
  }
  checks_ = std::move(kept);
}

void Program::addChecksOf(const Program& other, const std::vector<NodeId>& map) {
  for (const CheckSpec& check : other.checks()) {
    addCheckOf(other, check, map.empty() ? check.root : map[static_cast<std::size_t>(check.root)]);
  }
}

void Program::nameGrid(GridId grid, GridNames names) {
  if (grid < 0 || static_cast<std::size_t>(grid) >= grids_.size()) {
    throw std::invalid_argument("expr: a name for grid id " + std::to_string(grid) +
                                ", but the program declares " + std::to_string(grids_.size()));
  }
  // the first name a grid is given stays: two declarations of the same grid are one grid
  auto& desc = grids_[static_cast<std::size_t>(grid)];
  if (desc.name.empty()) {
    desc.name = std::move(names.name);
    desc.componentNames = std::move(names.components);
  }
}

std::vector<GridNames> Program::gridNames() const {
  std::vector<GridNames> names;
  names.reserve(grids_.size());
  for (const auto& desc : grids_) {
    names.push_back(GridNames{.name = desc.name, .components = desc.componentNames});
  }
  return names;
}

std::set<std::string> channelsRead(const Program& program, const std::vector<NodeId>& roots) {
  std::set<std::string> read;
  std::vector<bool> seen(program.arena().size(), false);
  std::vector<NodeId> pending = roots;
  std::vector<NodeId> children;
  while (!pending.empty()) {
    const auto node = pending.back();
    pending.pop_back();
    if (node == NoNode || seen[static_cast<std::size_t>(node)]) {
      continue;
    }
    seen[static_cast<std::size_t>(node)] = true;
    if (program.arena()[node].kind == Kind::Field) {
      read.insert(program.arena().channelName(program.arena()[node].ch));
    }
    program.arena().children(node, children);
    pending.insert(pending.end(), children.begin(), children.end());
  }
  return read;
}

} // namespace seissol::expr
