// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_SDERIVSYNTAX_H_
#define SEISSOL_SRC_EXPR_SDERIVSYNTAX_H_

// The syntax of the full language of sderiv (SderivFrontend.h): the tree a module parses into, the
// names the language has, and the parser. What a module means is SderivFrontend.cpp.

#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Reader/Datafield/Grid.h"

#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::expr::sderiv {

// ========================================================== surface AST =====
using SurfaceId = int;
// Call: of `text` with the arguments `args`, the last of them those of the parameters `params`,
// given by name; Record: the fields `params` of the values `args`; Array: the elements `args`;
// Field: the field `text` of `a`; Index: the element `b` of `a`; Ascription: `a` as the type
// `type`; Comprehension: the array of `a` for every element `text` of the array `b`; Conditional:
// `if args[0] then args[1] else args[2]`; Block: `a` with the definitions `args`, of the kind Def,
// the last of them the conditions of its checks instead, whose messages are `params`;
// Fold: the loop `fold text = a for params[0] in b next args[0]`; State: `state text = a next
// args[0]`, of the type `precision`.
enum class SurfaceKind : std::uint8_t {
  Num,
  Name,
  Call,
  Binary,
  Unary,
  Block,
  Def,
  Record,
  Array,
  Field,
  Index,
  Ascription,
  Comprehension,
  Conditional,
  Fold,
  State
};

using TypeId = int;
constexpr TypeId NoType = -1;

struct SurfaceNode {
  SurfaceKind kind{};
  double number{0};
  std::string text; // Name.id / Call.fn / Binary.op / Unary.op / Def.name
  std::vector<SurfaceId> args;
  std::vector<std::string> params;
  SurfaceId a{-1};
  SurfaceId b{-1};
  int position{0};
  /// of an Ascription its type; of a Def the type of its value, and of its parameters
  TypeId type{NoType};
  std::vector<TypeId> paramTypes;
  /// of a Def with parameters whether it keeps a state per call, `state def`; of a State the type
  /// of its numbers
  bool stateful{false};
  ValueType precision{ValueType::Real};
  /// of a Def, an output or a `state def`, the interval of its calls, `every h`, an expression of
  /// its parameters; or none
  SurfaceId every{-1};
  /// the module the node is of: 0 the module compiled, else one it imports (Lowering)
  int module{0};
};

// A type as a module spells it (`type t = ...`, `e : t`): a number, the type of a name, a record of
// typed fields, or an array of a length of a type. Fixed: a value known when the program is loaded,
// of the type `items`, or of any form where that is empty (`n : fixed`, `c : fixed number[3]`).
// Function: what a parameter takes that is a function, its signature, `f : (number[n], number) ->
// number[n]`: of values of the types `items`, the last of them that of its value.
struct TypeExpression {
  enum class Kind : std::uint8_t { Number, Name, Record, Array, Fixed, Function };
  Kind kind{Kind::Number};
  std::string name;
  /// of a record its fields, with `items` their types; of an array, `items` its element type
  std::vector<std::string> fields;
  std::vector<TypeId> items;
  /// of an array, its length, an expression of a number the program fixes
  SurfaceId length{-1};
  int position{0};
  int module{0};
};

class SurfaceArena {
  public:
  SurfaceId add(SurfaceNode&& node) {
    node.module = module_;
    nodes_.push_back(std::move(node));
    return static_cast<SurfaceId>(nodes_.size()) - 1;
  }
  /// The module the nodes and types added from now on are of.
  void setModule(int module) { module_ = module; }
  [[nodiscard]] int module() const { return module_; }
  const SurfaceNode& operator[](SurfaceId id) const { return nodes_[id]; }
  /// The definitions of the Block `id`, in their order.
  [[nodiscard]] std::vector<SurfaceId> definitionsOf(SurfaceId id) const {
    const SurfaceNode& block = nodes_[id];
    return {block.args.begin(),
            block.args.end() - static_cast<std::ptrdiff_t>(block.params.size())};
  }
  TypeId addType(TypeExpression&& type) {
    type.module = module_;
    types_.push_back(std::move(type));
    return static_cast<TypeId>(types_.size()) - 1;
  }
  [[nodiscard]] const TypeExpression& type(TypeId id) const {
    return types_[static_cast<std::size_t>(id)];
  }

  private:
  std::vector<SurfaceNode> nodes_;
  std::vector<TypeExpression> types_;
  int module_{0};
};

// `import stress` (a module of the library of SeisSol) or `import "file.sderiv" as name` (a file,
// relative to the importing one): the definitions and types of the module, as name.f, name.t.
struct ImportDeclaration {
  /// the name it is imported as
  std::string name;
  /// the file, or the module of the library
  std::string path;
  bool file{false};
  int position{0};
};

// `type NAME = ...`: a name for a type, which stands for it wherever it is named.
struct TypeDeclaration {
  std::string name;
  TypeId type{NoType};
  int position{0};
};

// Grid declarations are a table rather than AST nodes, so no AST walk needs a
// new case for them.
struct GridDeclaration {
  std::string name;
  std::string kind;
  std::string file;
  std::string variable;
  std::string interpolation;
  std::vector<std::string> components;
  /// the columns of a table that are its axes
  std::vector<std::string> coordinates;
  /// what a sample beyond the volume does (GridDesc::boundary), and the axis that is time, if any
  /// (GridDesc::timeAxis)
  std::string boundary{"clamp"};
  std::optional<int> timeAxis;
  /// an interpolation and a boundary per axis (where there is more than one), the kinds of the axes
  /// of a file, and the knots and values of an inline grid (flat, as GridData has them)
  std::vector<std::string> interpolations;
  std::vector<std::string> boundaries;
  std::vector<std::string> axes;
  std::vector<std::vector<double>> knots;
  std::vector<double> values;
  int position{0};
  int module{0};

  /// What GridDesc reads, before it is checked (datafield::gridDescOf()).
  [[nodiscard]] reader::datafield::GridSpec spec() const {
    reader::datafield::GridSpec spec;
    spec.kind = kind;
    spec.path = file;
    spec.variable = variable;
    spec.components = components;
    spec.coordinates = coordinates;
    if (kind == "cells") {
      // data on the mesh, which has none: they are an error of gridDescOf() where they are given
      spec.interpolation = interpolations;
      spec.boundary = boundaries;
    } else {
      spec.interpolation =
          interpolations.empty() ? std::vector<std::string>{interpolation} : interpolations;
      spec.boundary = boundaries.empty() ? std::vector<std::string>{boundary} : boundaries;
    }
    spec.axes = axes;
    spec.knots = knots;
    spec.values = values;
    spec.timeAxis = timeAxis;
    return spec;
  }
};

// `state s = e`: a value kept per point across calls. `next s = e` gives its next value, and every
// other reference to the name reads the value from the previous call.
struct StateDeclaration {
  std::string name;
  /// its initial value, an expression of numbers the program fixes (Lowering::initializeStates())
  SurfaceId initial{-1};
  int position{0};
  // `state f64 name = ...`: the type of the state (see ValueType)
  ValueType type{ValueType::Real};
};

// `in x, y`: an input, declared as the core format declares it; `in material : elastic`: a record
// of inputs, those of the names of the fields of the type.
struct InputDeclaration {
  std::string name;
  /// NoType for a number
  TypeId type{NoType};
  int position{0};
};

// `out v = e`, an output of the name v, which is no definition, or `next s = e`, the next value of
// the state s: as the core format has them.
struct NamedValue {
  std::string name;
  SurfaceId value{-1};
  int position{0};
  /// of an output, the interval of its calls, `out v every h = e`, or none
  SurfaceId every{-1};
};

// `meta key = "text", 12`: a line of provenance, as the core format has it.
struct MetaDeclaration {
  MetaEntry entry;
  int position{0};
};

// What an output of the source is: an `out def`, an `out e` of a record, or an `out v = e`.
enum class OutputKind : std::uint8_t { Definition, Spread, Named };

struct ParsedProgram {
  std::vector<StateDeclaration> states;
  std::vector<SurfaceId> defs;
  // The subset of `defs` marked `out`, in declaration order. A subset rather
  // than a separate list: an exported definition IS an ordinary definition and
  // resolves through the same symbol table, so a later output can read an
  // earlier one by name. Keeping them in two containers would have made that a
  // coincidence rather than a property. The parameters of one that has any are
  // the inputs of the module.
  std::vector<SurfaceId> exports;
  // `out e`: expressions whose records give an output per field
  std::vector<SurfaceId> spreads;
  // `out v = e`
  std::vector<NamedValue> named;
  // the outputs in the order of the source: an `out def` (an index of `exports`), an `out e` (one
  // of `spreads`) or an `out v = e` (one of `named`)
  std::vector<std::pair<OutputKind, std::size_t>> outputOrder;
  // `in x, y`: the inputs of the module, in their order
  std::vector<InputDeclaration> inputs;
  // `next s = e`: the next values of the states
  std::vector<NamedValue> nexts;
  // `meta`, the lines of provenance before the declarations
  std::vector<MetaDeclaration> meta;
  std::vector<GridDeclaration> grids;
  std::vector<TypeDeclaration> types;
  std::vector<ImportDeclaration> imports;
  // `check c, "message"`, of the module: the conditions every point has to meet
  // (Program::checks())
  std::vector<std::pair<SurfaceId, std::string>> checks;
  // `every h`: the interval of the calls of the program (Program::callInterval()), or none
  SurfaceId every{-1};
};

// =============================================== catalogs (spec-defined) ====

/// The constants of the language, by their names. `g` is none: the gravitational acceleration is
/// that of the run, an input (ScriptSettings::runInputs).
extern const std::unordered_map<std::string, double> Constants;

/// The functions of numbers. Spelled exactly as the Lua-side ssol.* names, so a model
/// transliterates.
extern const std::unordered_map<std::string, Fn> Builtins;

/// The conversions between the types of values (see ValueType): `f64(x)` and `f32(x)` give x in
/// binary64 and binary32, `real(x)` in the compute type of the program. The same names give the
/// type of a state: `state f64 sum = 0.0`.
extern const std::unordered_map<std::string, ValueType> Conversions;

/// `gt` and `ge`, the comparisons of the swapped operands. `gt`, `ge` and `lnot` are rewrites, as
/// in the Lua frontend: the IR has Lt and Le and no Gt or Ge, because a > b IS b < a and a second
/// node kind would be a second thing for every consumer to handle.
extern const std::unordered_map<std::string, Fn> SwappedComparisons;

/// Whether `name` is a function: a definition, a state or an input of that name would be read as
/// the function instead.
[[nodiscard]] bool isFunction(const std::string& name);

// ============================================================== parser ======

/// The module `text`, its nodes and types added to `arena`; the positions of all are offsets in
/// `text` past `base`. Of a module imported as `qualifier` -- a library, of definitions, types,
/// datasets and imports only -- the definitions and types are named `qualifier.name`. Throws
/// SderivError.
[[nodiscard]] ParsedProgram parseModule(const std::string& text,
                                        int base,
                                        SurfaceArena& arena,
                                        const std::string& qualifier = "");

} // namespace seissol::expr::sderiv

#endif // SEISSOL_SRC_EXPR_SDERIVSYNTAX_H_
