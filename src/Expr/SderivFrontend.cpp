// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/SderivFrontend.h"

#include "Expr/Core.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/SderivLibrary.h"
#include "Reader/Datafield/Grid.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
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

// ============================================================ tokenizer =====
enum class TokenKind : std::uint8_t {
  Num,
  Str,
  Pow,
  Op,
  Name,
  In,
  Def,
  Out,
  Dataset,
  State,
  Check,
  Type,
  For,
  Import,
  If,
  Then,
  Else,
  And,
  Or,
  Not,
  Meta,
  Next,
  Reserved,
  Eof
};

struct Token {
  TokenKind kind{};
  std::string value;
  int position{0};
  /// a name in backquotes, which is never a keyword
  bool escaped{false};
};

// The words that are no names, unless they are escaped: those of the core format as well
// (Core.cpp). `fold` and `fixed` have no meaning yet; loops and parameters fixed as a module is
// read will take them, without a word that scripts may have by then.
const std::unordered_map<std::string, TokenKind> Keywords = {
    {"inf", TokenKind::Num},     {"nan", TokenKind::Num},       {"in", TokenKind::In},
    {"def", TokenKind::Def},     {"out", TokenKind::Out},       {"dataset", TokenKind::Dataset},
    {"state", TokenKind::State}, {"check", TokenKind::Check},   {"type", TokenKind::Type},
    {"for", TokenKind::For},     {"import", TokenKind::Import}, {"if", TokenKind::If},
    {"then", TokenKind::Then},   {"else", TokenKind::Else},     {"and", TokenKind::And},
    {"or", TokenKind::Or},       {"not", TokenKind::Not},       {"meta", TokenKind::Meta},
    {"next", TokenKind::Next},   {"fold", TokenKind::Reserved}, {"fixed", TokenKind::Reserved}};

const char* describe(TokenKind kind) {
  switch (kind) {
  case TokenKind::Num:
    return "a number";
  case TokenKind::Str:
    return "a quoted string";
  case TokenKind::Name:
    return "a name";
  case TokenKind::In:
    return "`in`";
  case TokenKind::Then:
    return "`then`";
  case TokenKind::Else:
    return "`else`";
  case TokenKind::Eof:
    return "end of input";
  default:
    return "a token";
  }
}

std::vector<Token> tokenize(const std::string& source) {
  std::vector<Token> tokens;
  const std::size_t n = source.size();
  auto nameStart = [](unsigned char c) { return std::isalpha(c) != 0 || c == '_'; };
  auto nameCont = [](unsigned char c) { return std::isalnum(c) != 0 || c == '_'; };

  std::size_t i = 0;
  while (i < n) {
    const auto c = static_cast<unsigned char>(source[i]);
    if (std::isspace(c) != 0) {
      ++i;
      continue;
    }
    if (c == '#') {
      while (i < n && source[i] != '\n') {
        ++i;
      }
      continue;
    }
    const std::size_t start = i;

    // Only \" and \\ are escapes; everything else is literal. That is enough to
    // keep a Windows path intact without growing an escape language, and an
    // unterminated string is reported at its OPENING quote, because reporting
    // it at end of input points at the wrong line.
    if (c == '"') {
      ++i;
      std::string value;
      bool closed = false;
      while (i < n) {
        if (source[i] == '\\' && i + 1 < n && (source[i + 1] == '"' || source[i + 1] == '\\')) {
          value.push_back(source[i + 1]);
          i += 2;
          continue;
        }
        if (source[i] == '"') {
          ++i;
          closed = true;
          break;
        }
        if (source[i] == '\n') {
          break;
        }
        value.push_back(source[i]);
        ++i;
      }
      if (!closed) {
        throw SderivError("lex", "unterminated string", static_cast<int>(start));
      }
      tokens.push_back({TokenKind::Str, std::move(value), static_cast<int>(start)});
      continue;
    }

    // A name in backquotes, as the core format escapes it: any character but a backquote and a line
    // end, never a keyword -- `in` is a name there.
    if (c == '`') {
      ++i;
      const std::size_t begin = i;
      while (i < n && source[i] != '`' && source[i] != '\n' && source[i] != '\r') {
        ++i;
      }
      if (i >= n || source[i] != '`') {
        throw SderivError(
            "lex", "an escaped name ends with ` on its line", static_cast<int>(start));
      }
      if (i == begin) {
        throw SderivError("lex", "an escaped name is not empty", static_cast<int>(start));
      }
      tokens.push_back(
          {TokenKind::Name, source.substr(begin, i - begin), static_cast<int>(start), true});
      ++i;
      continue;
    }

    const auto digit = [&](std::size_t at) {
      return at < n && std::isdigit(static_cast<unsigned char>(source[at])) != 0;
    };
    if (c == '0' && i + 1 < n && (source[i + 1] == 'x' || source[i + 1] == 'X')) {
      // hexadecimal floating point, as in C: 0x1.8p+1
      i += 2;
      while (i < n &&
             (std::isxdigit(static_cast<unsigned char>(source[i])) != 0 || source[i] == '.')) {
        ++i;
      }
      if (i < n && (source[i] == 'p' || source[i] == 'P')) {
        ++i;
        if (i < n && (source[i] == '+' || source[i] == '-')) {
          ++i;
        }
        while (digit(i)) {
          ++i;
        }
      }
      tokens.push_back({TokenKind::Num, source.substr(start, i - start), static_cast<int>(start)});
      continue;
    }
    if (std::isdigit(c) != 0 || (c == '.' && digit(i + 1))) {
      while (digit(i)) {
        ++i;
      }
      // `2.5`, `.5` and `2.`, but not the point of `2.x`
      if (i < n && source[i] == '.' &&
          (digit(i + 1) || i + 1 >= n ||
           std::isalpha(static_cast<unsigned char>(source[i + 1])) == 0 || source[i + 1] == 'e' ||
           source[i + 1] == 'E')) {
        ++i;
        while (digit(i)) {
          ++i;
        }
      }
      if (i < n && (source[i] == 'e' || source[i] == 'E')) {
        std::size_t j = i + 1;
        if (j < n && (source[j] == '+' || source[j] == '-')) {
          ++j;
        }
        if (j < n && std::isdigit(static_cast<unsigned char>(source[j])) != 0) {
          i = j + 1;
          while (i < n && std::isdigit(static_cast<unsigned char>(source[i])) != 0) {
            ++i;
          }
        }
      }
      tokens.push_back({TokenKind::Num, source.substr(start, i - start), static_cast<int>(start)});
      continue;
    }
    if (c == '*' && i + 1 < n && source[i + 1] == '*') {
      tokens.push_back({TokenKind::Pow, "**", static_cast<int>(start)});
      i += 2;
      continue;
    }
    // the comparisons: `<`, `<=`, `>`, `>=`, `==`, `!=`
    if (c == '<' || c == '>' || ((c == '=' || c == '!') && i + 1 < n && source[i + 1] == '=')) {
      const bool equal = i + 1 < n && source[i + 1] == '=';
      tokens.push_back(
          {TokenKind::Op, source.substr(start, equal ? 2 : 1), static_cast<int>(start)});
      i += equal ? 2 : 1;
      continue;
    }
    if (c == '!') {
      throw SderivError(
          "lex", "unexpected character '!'; the negation is `not`", static_cast<int>(i));
    }
    if (c == '+' || c == '-' || c == '*' || c == '/' || c == '(' || c == ')' || c == ',' ||
        c == '=' || c == '.' || c == '{' || c == '}' || c == '[' || c == ']' || c == ':' ||
        c == '@') {
      tokens.push_back(
          {TokenKind::Op, std::string(1, static_cast<char>(c)), static_cast<int>(start)});
      ++i;
      continue;
    }
    if (nameStart(c)) {
      ++i;
      while (i < n && nameCont(static_cast<unsigned char>(source[i]))) {
        ++i;
      }
      std::string value = source.substr(start, i - start);
      const auto keyword = Keywords.find(value);
      const TokenKind kind = keyword == Keywords.end() ? TokenKind::Name : keyword->second;
      tokens.push_back({kind, std::move(value), static_cast<int>(start)});
      continue;
    }
    throw SderivError("lex",
                      "unexpected character '" + std::string(1, static_cast<char>(c)) + "'",
                      static_cast<int>(i));
  }
  tokens.push_back({TokenKind::Eof, "", static_cast<int>(n)});
  return tokens;
}

// ========================================================== surface AST =====
using SurfaceId = int;
// Record: the fields `params` of the values `args`; Array: the elements `args`; Field: the field
// `text` of `a`; Index: the element `b` of `a`; Ascription: `a` as the type `type`; Comprehension:
// the array of `a` for every element `text` of the array `b`; Conditional: `if args[0] then
// args[1] else args[2]`; Block: `a` with the definitions `args`, of the kind Def.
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
  Conditional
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
  /// the module the node is of: 0 the module compiled, else one it imports (Lowering)
  int module{0};
};

// A type as a module spells it (`type t = ...`, `e : t`): a number, the type of a name, a record of
// typed fields, or an array of a length of a type.
struct TypeExpression {
  enum class Kind : std::uint8_t { Number, Name, Record, Array };
  Kind kind{Kind::Number};
  std::string name;
  /// of a record its fields, with `items` their types; of an array, `items` its element type
  std::vector<std::string> fields;
  std::vector<TypeId> items;
  std::size_t length{0};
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
  const SurfaceNode& operator[](SurfaceId id) const { return nodes_[id]; }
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

// The initial value of a state: a number, or a record or an array of them, which make a state of
// the program per number (`s[0]`, `s.v`).
struct InitialValue {
  enum class Shape : std::uint8_t { Number, Record, Array };
  Shape shape{Shape::Number};
  double number{0.0};
  std::vector<std::string> names;
  std::vector<InitialValue> items;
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
  // coincidence rather than a property.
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
  // `check c, "message"`: the conditions every point has to meet (Program::checks())
  std::vector<std::pair<SurfaceId, std::string>> checks;
};

// =============================================== catalogs (spec-defined) ====
// `g` is none: the gravitational acceleration is that of the run, an input
// (ScriptSettings::runInputs)
const std::unordered_map<std::string, double> Constants = {{"pi", M_PI}};

// Spelled exactly as the Lua-side ssol.* names, so a model transliterates.
const std::unordered_map<std::string, Fn> Builtins = {
    {"sqrt", Fn::Sqrt},   {"abs", Fn::Abs},       {"exp", Fn::Exp},     {"log", Fn::Log},
    {"log2", Fn::Log2},   {"log10", Fn::Log10},   {"sign", Fn::Sign},   {"floor", Fn::Floor},
    {"ceil", Fn::Ceil},   {"round", Fn::Round},   {"sin", Fn::Sin},     {"cos", Fn::Cos},
    {"tan", Fn::Tan},     {"asin", Fn::Asin},     {"acos", Fn::Acos},   {"sinh", Fn::Sinh},
    {"cosh", Fn::Cosh},   {"tanh", Fn::Tanh},     {"asinh", Fn::Asinh}, {"acosh", Fn::Acosh},
    {"atanh", Fn::Atanh}, {"erf", Fn::Erf},       {"min", Fn::Min},     {"max", Fn::Max},
    {"pow", Fn::Pow},     {"atan2", Fn::Atan2},   {"mod", Fn::Mod},     {"lt", Fn::Lt},
    {"le", Fn::Le},       {"eq", Fn::Eq},         {"land", Fn::And},    {"lor", Fn::Or},
    {"atan", Fn::Atan},   {"select", Fn::Select}, {"rcp", Fn::Rcp}};

// The conversions between the types of values (see ValueType): `f64(x)` and `f32(x)` give x in
// binary64 and binary32, `real(x)` in the compute type of the program. The same names give the
// type of a state: `state f64 sum = 0.0`.
const std::unordered_map<std::string, ValueType> Conversions = {
    {"f64", ValueType::F64}, {"f32", ValueType::F32}, {"real", ValueType::Real}};

/// Whether `name` is a function: a definition, a state or an input of that name would be read as
/// the function instead.
bool isFunction(const std::string& name) {
  return Builtins.count(name) != 0 || Conversions.count(name) != 0;
}

// The names are spelled exactly as the Lua-side ssol.* ones, so a model
// transliterates. `gt`, `ge` and `lnot` are rewrites, as in the Lua tracer: the
// IR has Lt and Le and no Gt or Ge, because a > b IS b < a and a second node
// kind would be a second thing for every consumer to handle.
const std::unordered_map<std::string, Fn> SwappedComparisons = {{"gt", Fn::Lt}, {"ge", Fn::Le}};

// The grid vocabularies are closed, so a swapped file/interpolation pair fails
// at parse time rather than at grid-load time on one rank of a large job. They
// are NOT restated here: datafield::parseGridKind / parseInterpolation are the
// vocabulary, and a scheme added to Grid.h becomes available to this frontend
// without a second edit that someone can forget.

// The dataset inside an ASAGI file where a declaration names none, and the boundary where it gives
// none: the defaults of the full language, which the core format does not have. The variable is
// AsagiLiteGrid::open's own default (and that of a Lua field_spec), stated once in Grid.h.
using reader::datafield::DefaultGridVariable;

// ============================================================== parser ======
class Parser {
  public:
  Parser(const std::vector<Token>& tokens, SurfaceArena& arena) : tokens_(tokens), arena_(arena) {}

  /// A parser of a module imported as `qualifier`: a library, of definitions, types and imports
  /// only, whose definitions and types are named `qualifier.name`.
  Parser(const std::vector<Token>& tokens, SurfaceArena& arena, std::string qualifier)
      : tokens_(tokens), arena_(arena), qualifier_(std::move(qualifier)) {}

  ParsedProgram program() {
    ParsedProgram parsed;
    // def and grid interleave freely and need no separator, for the same reason
    // def already needed none: each starts with its own token kind, so the
    // greedy expression in a def body stops cleanly at the next declaration.
    bool metaAllowed = true;
    while (peek().kind == TokenKind::Def || peek().kind == TokenKind::Dataset ||
           peek().kind == TokenKind::Out || peek().kind == TokenKind::State ||
           peek().kind == TokenKind::Check || peek().kind == TokenKind::Type ||
           peek().kind == TokenKind::Import || peek().kind == TokenKind::In ||
           peek().kind == TokenKind::Next || peek().kind == TokenKind::Meta) {
      if (!qualifier_.empty() && peek().kind != TokenKind::Def && peek().kind != TokenKind::Type &&
          peek().kind != TokenKind::Import) {
        throw SderivError("parse",
                          "a library declares definitions, types and imports, not `" +
                              peek().value + "`",
                          peek().position);
      }
      // the declarations of the core format: `meta` before the others, `in`, `next`
      if (peek().kind == TokenKind::Meta) {
        if (!metaAllowed) {
          throw SderivError("parse", "meta lines come before the declarations", peek().position);
        }
        parsed.meta.push_back(metaDeclaration());
        continue;
      }
      metaAllowed = false;
      if (peek().kind == TokenKind::In) {
        // `in x, y`, `in material : elastic`
        eat(TokenKind::In);
        while (true) {
          const Token& name = eat(TokenKind::Name);
          InputDeclaration input;
          input.name = name.value;
          input.position = name.position;
          if (peek().kind == TokenKind::Op && valueIs(":")) {
            eat(TokenKind::Op, ":");
            input.type = typeExpression();
          }
          parsed.inputs.push_back(std::move(input));
          if (!(peek().kind == TokenKind::Op && valueIs(","))) {
            break;
          }
          eat(TokenKind::Op, ",");
        }
        continue;
      }
      if (peek().kind == TokenKind::Next) {
        // `next s = e`: the next value of the state s
        const int position = peek().position;
        eat(TokenKind::Next);
        const std::string name = eat(TokenKind::Name).value;
        eat(TokenKind::Op, "=");
        parsed.nexts.push_back(NamedValue{name, expression(), position});
        continue;
      }
      if (peek().kind == TokenKind::Import) {
        // `import stress`, `import "lib.sderiv" as lib`
        ImportDeclaration declaration;
        declaration.position = peek().position;
        eat(TokenKind::Import);
        if (peek().kind == TokenKind::Str) {
          declaration.file = true;
          declaration.path = eat(TokenKind::Str).value;
          const Token& as = eat(TokenKind::Name);
          if (as.value != "as" || as.escaped) {
            throw SderivError("parse",
                              "a file is imported as a name: import \"" + declaration.path +
                                  "\" as lib",
                              as.position);
          }
          declaration.name = eat(TokenKind::Name).value;
        } else {
          // `import stress`, or `import stress as s`
          declaration.path = eat(TokenKind::Name).value;
          declaration.name = declaration.path;
          if (peek().kind == TokenKind::Name && valueIs("as") && !peek().escaped) {
            next();
            declaration.name = eat(TokenKind::Name).value;
          }
        }
        parsed.imports.push_back(std::move(declaration));
        continue;
      }
      if (peek().kind == TokenKind::Dataset) {
        parsed.grids.push_back(gridDeclaration());
        continue;
      }
      if (peek().kind == TokenKind::Type) {
        // `type elastic = {rho, mu, lambda}`
        TypeDeclaration declaration;
        declaration.position = peek().position;
        eat(TokenKind::Type);
        declaration.name = qualified(eat(TokenKind::Name).value);
        eat(TokenKind::Op, "=");
        declaration.type = typeExpression();
        parsed.types.push_back(std::move(declaration));
        continue;
      }
      if (peek().kind == TokenKind::Check) {
        eat(TokenKind::Check);
        const SurfaceId condition = expression();
        eat(TokenKind::Op, ",");
        const Token& message = eat(TokenKind::Str);
        parsed.checks.emplace_back(condition, message.value);
        continue;
      }
      if (peek().kind == TokenKind::State) {
        parsed.states.push_back(stateDeclaration());
        continue;
      }
      const bool exported = peek().kind == TokenKind::Out;
      if (exported) {
        eat(TokenKind::Out);
        // `out v = e`: the output v, which is no definition (`=` is no operator of an expression)
        if (peek().kind == TokenKind::Name && peekAt(1).kind == TokenKind::Op &&
            peekAt(1).value == "=") {
          const Token& output = next();
          eat(TokenKind::Op, "=");
          parsed.outputOrder.emplace_back(OutputKind::Named, parsed.named.size());
          parsed.named.push_back(NamedValue{output.value, expression(), output.position});
          continue;
        }
        // `out e`: the fields of a record, each an output of its name
        if (peek().kind != TokenKind::Def) {
          parsed.outputOrder.emplace_back(OutputKind::Spread, parsed.spreads.size());
          parsed.spreads.push_back(expression());
          continue;
        }
      }
      const SurfaceId id = definition(exported ? DefinitionOf::Output : DefinitionOf::Module);
      parsed.defs.push_back(id);
      if (exported) {
        parsed.outputOrder.emplace_back(OutputKind::Definition, parsed.exports.size());
        parsed.exports.push_back(id);
      }
    }

    if (peek().kind != TokenKind::Eof) {
      throw SderivError("parse",
                        qualifier_.empty()
                            ? "expected a declaration, as `in x`, `def f(a) = ...` or `out v = "
                              "...`, not '" +
                                  peek().value + "'"
                            : "a library declares definitions, types and imports only",
                        peek().position);
    }
    return parsed;
  }

  private:
  const Token& peek() const { return tokens_[index_]; }
  const Token& next() { return tokens_[index_++]; }

  /// The value of a number, with correct rounding (Core.h); an infinity or zero beyond the range of
  /// binary64.
  static double numberAt(const Token& token) {
    if (token.value == "inf") {
      return std::numeric_limits<double>::infinity();
    }
    if (token.value == "nan") {
      return std::numeric_limits<double>::quiet_NaN();
    }
    try {
      return numberOf(token.value);
    } catch (const std::invalid_argument&) {
      throw SderivError("lex", "`" + token.value + "` is no number", token.position);
    }
  }
  bool valueIs(const char* v) const { return peek().value == v; }

  const Token& eat(TokenKind kind, const char* value = nullptr) {
    const Token& token = peek();
    if (token.kind != kind || (value != nullptr && token.value != value)) {
      const std::string expected =
          value != nullptr ? std::string("'") + value + "'" : std::string(describe(kind));
      throw SderivError("parse",
                        "expected " + expected + ", got '" + token.value + "'" +
                            (kind == TokenKind::Name ? reservedNote(token) : std::string()),
                        token.position);
    }
    return next();
  }

  /// What a message adds about `token` where a name may be meant, and it is a word that is none.
  static std::string reservedNote(const Token& token) {
    if (token.escaped || token.kind == TokenKind::Str || Keywords.count(token.value) == 0) {
      return "";
    }
    return "; `" + token.value + "` is a reserved word, which an escaped name, `" + token.value +
           "`, avoids";
  }

  /// `meta key = "text", 12`: a line of provenance, its values strings or whole numbers.
  MetaDeclaration metaDeclaration() {
    MetaDeclaration declaration;
    declaration.position = peek().position;
    eat(TokenKind::Meta);
    declaration.entry.key = eat(TokenKind::Name).value;
    eat(TokenKind::Op, "=");
    while (true) {
      const Token& value = peek();
      const bool whole = value.kind == TokenKind::Num && !value.value.empty() &&
                         std::all_of(value.value.begin(), value.value.end(), [](char c) {
                           return std::isdigit(static_cast<unsigned char>(c)) != 0;
                         });
      if (value.kind != TokenKind::Str && !whole) {
        throw SderivError(
            "parse", "the value of a meta line is a string or a whole number", value.position);
      }
      declaration.entry.values.push_back(MetaValue{next().value, value.kind == TokenKind::Str});
      if (!(peek().kind == TokenKind::Op && valueIs(","))) {
        break;
      }
      eat(TokenKind::Op, ",");
    }
    return declaration;
  }

  // 'grid' NAME '(' ATTRIBUTE {',' ATTRIBUTE} ')', with ATTRIBUTE = NAME '=' (STRING | NUMBER |
  // TUPLE): the attributes of the core format (the sderiv spec), of which the variable of an ASAGI
  // file and the boundary have defaults here.
  GridDeclaration gridDeclaration() {
    GridDeclaration grid;
    grid.position = peek().position;
    eat(TokenKind::Dataset);
    grid.name = eat(TokenKind::Name).value;
    if (!valueIs("(")) {
      throw SderivError("dataset",
                        "dataset `" + grid.name +
                            "`: its attributes follow in parentheses, as dataset " + grid.name +
                            " (kind = \"asagi\", path = \"model.nc\", components = (\"rho\"), "
                            "interpolation = \"linear\")",
                        peek().position);
    }
    gridAttributes(grid);
    return grid;
  }

  /// A string, or strings in parentheses.
  std::vector<std::string> stringsHere() {
    std::vector<std::string> values;
    if (peek().kind == TokenKind::Op && valueIs("(")) {
      eat(TokenKind::Op, "(");
      values.push_back(eat(TokenKind::Str).value);
      while (valueIs(",")) {
        eat(TokenKind::Op, ",");
        values.push_back(eat(TokenKind::Str).value);
      }
      eat(TokenKind::Op, ")");
    } else {
      values.push_back(eat(TokenKind::Str).value);
    }
    return values;
  }

  /// Numbers in parentheses, each with its sign.
  std::vector<double> numbersHere() {
    std::vector<double> values;
    eat(TokenKind::Op, "(");
    while (true) {
      const bool negative = peek().kind == TokenKind::Op && valueIs("-");
      if (negative) {
        eat(TokenKind::Op, "-");
      }
      const double value = numberAt(eat(TokenKind::Num));
      values.push_back(negative ? -value : value);
      if (!valueIs(",")) {
        break;
      }
      eat(TokenKind::Op, ",");
    }
    eat(TokenKind::Op, ")");
    return values;
  }

  /// A number with its sign, or a tuple of values: `-2.5`, `(1, (2, 3))`. Its mark is its
  /// position in the source.
  reader::datafield::SpelledValue spelledValue(int depth = 0) {
    if (depth > MaxNesting) {
      throw SderivError("parse",
                        "the values are nested deeper than " + std::to_string(MaxNesting) +
                            " levels",
                        peek().position);
    }
    reader::datafield::SpelledValue value;
    value.mark = static_cast<std::size_t>(peek().position);
    if (valueIs("(")) {
      eat(TokenKind::Op, "(");
      value.tuple = true;
      while (true) {
        value.items.push_back(spelledValue(depth + 1));
        if (!valueIs(",")) {
          break;
        }
        eat(TokenKind::Op, ",");
      }
      eat(TokenKind::Op, ")");
      return value;
    }
    const bool negative = peek().kind == TokenKind::Op && valueIs("-");
    if (negative) {
      eat(TokenKind::Op, "-");
    }
    const double magnitude = numberAt(eat(TokenKind::Num));
    value.number = negative ? -magnitude : magnitude;
    return value;
  }

  void gridAttributes(GridDeclaration& grid) {
    const std::vector<std::string> names = {"kind",
                                            "path",
                                            "variable",
                                            "coordinates",
                                            "components",
                                            "axes",
                                            "knots",
                                            "values",
                                            "interpolation",
                                            "boundary",
                                            "time"};
    // the attributes given, where they are
    std::map<std::string, int> given;
    std::optional<reader::datafield::SpelledValue> values;
    eat(TokenKind::Op, "(");
    while (true) {
      const Token& key = eat(TokenKind::Name);
      if (std::find(names.begin(), names.end(), key.value) == names.end()) {
        throw SderivError(
            "dataset",
            "dataset `" + grid.name + "`: unknown attribute `" + key.value +
                "`; a dataset has kind, path, variable, coordinates, components, axes, "
                "knots, values, interpolation, boundary and time",
            key.position);
      }
      if (!given.emplace(key.value, key.position).second) {
        throw SderivError("dataset",
                          "dataset `" + grid.name + "`: the attribute `" + key.value +
                              "` is given twice",
                          key.position);
      }
      eat(TokenKind::Op, "=");
      if (key.value == "components") {
        grid.components = stringsHere();
      } else if (key.value == "coordinates") {
        grid.coordinates = stringsHere();
      } else if (key.value == "interpolation") {
        grid.interpolations = stringsHere();
        grid.interpolation = grid.interpolations.front();
      } else if (key.value == "boundary") {
        grid.boundaries = stringsHere();
        grid.boundary = grid.boundaries.front();
      } else if (key.value == "axes") {
        grid.axes = stringsHere();
      } else if (key.value == "knots") {
        eat(TokenKind::Op, "(");
        while (true) {
          grid.knots.push_back(numbersHere());
          if (!valueIs(",")) {
            break;
          }
          eat(TokenKind::Op, ",");
        }
        eat(TokenKind::Op, ")");
      } else if (key.value == "values") {
        // nested as the knots and the components say, which may come after
        if (!valueIs("(")) {
          throw SderivError("dataset",
                            "dataset `" + grid.name + "`: expected `(` and the values at the nodes",
                            peek().position);
        }
        values = spelledValue();
      } else if (key.value == "time") {
        const Token& axis = eat(TokenKind::Num);
        if (axis.value.find_first_not_of("0123456789") != std::string::npos ||
            axis.value.size() > 2 || std::stoi(axis.value) >= MaxLookupDimension) {
          throw SderivError("dataset",
                            "dataset `" + grid.name + "`: the time is an axis, 0 to " +
                                std::to_string(MaxLookupDimension - 1) + ", not " + axis.value,
                            axis.position);
        }
        grid.timeAxis = std::stoi(axis.value);
      } else {
        const std::string value = eat(TokenKind::Str).value;
        if (key.value == "kind") {
          grid.kind = value;
        } else if (key.value == "path") {
          grid.file = value;
        } else {
          grid.variable = value;
        }
      }
      if (!valueIs(",")) {
        break;
      }
      eat(TokenKind::Op, ",");
    }
    eat(TokenKind::Op, ")");

    // every grid gives its kind, components and interpolation, and what its kind gives; the
    // variable of an ASAGI file and the boundary have defaults
    if (given.count("kind") == 0) {
      throw SderivError("dataset", "dataset `" + grid.name + "` gives no kind", grid.position);
    }
    const auto kind = reader::datafield::parseGridKind(grid.kind);
    if (!kind.has_value()) {
      throw SderivError("dataset",
                        "dataset `" + grid.name + "`: unknown kind \"" + grid.kind +
                            "\"; a dataset is \"asagi\", \"scec\", \"table\", \"inline\" or "
                            "\"cells\"",
                        given.at("kind"));
    }
    const auto& attributes = reader::datafield::gridAttributesOf(*kind);
    const auto& common = reader::datafield::commonGridAttributes(*kind);
    for (const auto& [attribute, position] : given) {
      if (std::find(common.begin(), common.end(), attribute) == common.end() &&
          !attributes.has(attribute)) {
        throw SderivError("dataset",
                          "dataset `" + grid.name + "`: a dataset of the kind \"" + grid.kind +
                              "\" has no attribute `" + attribute + "`",
                          position);
      }
    }
    if (*kind == reader::datafield::GridKind::AsagiLite && given.count("variable") == 0) {
      grid.variable = DefaultGridVariable;
      given.emplace("variable", grid.position);
    }
    if (reader::datafield::sampledAtCoordinates(*kind)) {
      given.emplace("boundary", grid.position);
    } else {
      // data on the mesh: the value of the cell, with nothing to interpolate
      grid.boundary.clear();
    }
    std::vector<std::string> required = common;
    required.insert(required.end(), attributes.required.begin(), attributes.required.end());
    for (const auto& name : required) {
      if (given.count(name) == 0) {
        throw SderivError("dataset",
                          "dataset `" + grid.name + "` gives no " + name +
                              "; a dataset of the kind \"" + grid.kind + "\" gives " +
                              requiredList(*kind),
                          grid.position);
      }
    }
    if (values.has_value()) {
      if (const auto problem = reader::datafield::flattenGridValues(
              *values, grid.knots, grid.components, grid.values)) {
        throw SderivError("dataset",
                          "dataset `" + grid.name + "`: the values: " + problem->what,
                          static_cast<int>(problem->mark));
      }
    }
  }

  /// What a dataset of the kind `kind` gives, but the defaults, as a list for a message.
  static std::string requiredList(reader::datafield::GridKind kind) {
    std::vector<std::string> names = {"kind", "components"};
    if (reader::datafield::sampledAtCoordinates(kind)) {
      names.emplace_back("interpolation");
    }
    for (const auto& name : reader::datafield::gridAttributesOf(kind).required) {
      if (!(kind == reader::datafield::GridKind::AsagiLite && name == "variable")) {
        names.push_back(name);
      }
    }
    std::string list;
    for (std::size_t i = 0; i < names.size(); ++i) {
      list += (i == 0 ? "" : i + 1 == names.size() ? " and " : ", ") + names[i];
    }
    return list;
  }

  // 'state' [TYPE] NAME '=' expr -- the initial value is set before any point has been seen, so the
  // program fixes it (Lowering::initialOf()). TYPE is f64, f32 or real.
  StateDeclaration stateDeclaration() {
    StateDeclaration state;
    state.position = peek().position;
    eat(TokenKind::State);
    state.name = eat(TokenKind::Name).value;
    if (peek().kind == TokenKind::Name) {
      const auto type = Conversions.find(state.name);
      if (type == Conversions.end()) {
        throw SderivError("parse",
                          "`" + state.name +
                              "` is no type of a state; the types are f64, f32 "
                              "and real",
                          state.position);
      }
      state.type = type->second;
      state.name = eat(TokenKind::Name).value;
    }
    eat(TokenKind::Op, "=");
    state.initial = expression();
    return state;
  }

  /// What a definition is one of: the module, its outputs too, or a block, which alone reads it.
  enum class DefinitionOf : std::uint8_t { Module, Output, Block };

  SurfaceId definition(DefinitionOf of) {
    const int position = peek().position;
    eat(TokenKind::Def);
    SurfaceNode node;
    node.kind = SurfaceKind::Def;
    node.position = position;
    const std::string name = eat(TokenKind::Name).value;
    node.text = of == DefinitionOf::Block ? name : qualified(name);
    if (valueIs("(")) {
      eat(TokenKind::Op, "(");
      // a parameter, and its type: `p : velocities`
      const auto parameter = [&]() {
        node.params.push_back(eat(TokenKind::Name).value);
        node.paramTypes.push_back(NoType);
        if (peek().kind == TokenKind::Op && valueIs(":")) {
          eat(TokenKind::Op, ":");
          node.paramTypes.back() = typeExpression();
        }
      };
      if (!valueIs(")")) {
        parameter();
        while (valueIs(",")) {
          eat(TokenKind::Op, ",");
          parameter();
        }
      }
      eat(TokenKind::Op, ")");
    }
    // An output is a value per point, not a function -- there is no call site
    // for it to take arguments from. Rejected here rather than at lowering so
    // the diagnostic carries the declaration's position.
    if (of == DefinitionOf::Output && !node.params.empty()) {
      throw SderivError("parse", "an output definition takes no parameters", position);
    }
    // A definition without parameters may take the name of a constant or a function: where the
    // name is read, it is the definition, and where it is called, the function -- as in the core
    // format, whose names of operations are no reserved words. One with parameters may not, as a
    // call of the name would be the definition, and the function out of reach. It may hide a
    // function of arrays, though: `sum` and `norm` are names a script may well have.
    if (!node.params.empty() && (Constants.count(name) != 0 || isFunction(name) ||
                                 SwappedComparisons.count(name) != 0 || name == "lnot")) {
      throw SderivError("parse",
                        "the definition `" + name +
                            "` takes parameters and has the name of a constant or function",
                        position);
    }
    // the type of its value: `def lame(p : velocities) : elastic = ...`
    if (peek().kind == TokenKind::Op && valueIs(":")) {
      eat(TokenKind::Op, ":");
      node.type = typeExpression();
    }
    eat(TokenKind::Op, "=");
    node.a = expression();
    return arena_.add(std::move(node));
  }

  /// A type: `number`, the name of a type, a record of fields `{rho, mu : number, v : vector}`,
  /// each followed by the lengths of the arrays of it, the outermost first: `number[3][3]`.
  TypeId typeExpression() {
    const Nesting nesting(*this);
    TypeExpression type;
    type.position = peek().position;
    if (peek().kind == TokenKind::Op && valueIs("{")) {
      eat(TokenKind::Op, "{");
      type.kind = TypeExpression::Kind::Record;
      while (true) {
        const Token& field = eat(TokenKind::Name);
        if (std::find(type.fields.begin(), type.fields.end(), field.value) != type.fields.end()) {
          throw SderivError(
              "parse", "the type has the field `" + field.value + "` twice", field.position);
        }
        type.fields.push_back(field.value);
        TypeId fieldType = NoType;
        if (peek().kind == TokenKind::Op && valueIs(":")) {
          eat(TokenKind::Op, ":");
          fieldType = typeExpression();
        } else {
          // a field without a type is a number
          TypeExpression number;
          number.position = field.position;
          fieldType = arena_.addType(std::move(number));
        }
        type.items.push_back(fieldType);
        if (!valueIs(",")) {
          break;
        }
        eat(TokenKind::Op, ",");
      }
      eat(TokenKind::Op, "}");
    } else {
      const Token& name = peek();
      if (name.kind != TokenKind::Name) {
        throw SderivError("parse",
                          "expected a type: number, the name of a type, or a record {...}, not '" +
                              name.value + "'",
                          name.position);
      }
      const std::string spelled = next().value;
      if (spelled != "number") {
        type.kind = TypeExpression::Kind::Name;
        type.name = spelled;
        // `stress.normalized`, a type of a module imported as stress
        if (peek().kind == TokenKind::Op && valueIs(".") && peekAt(1).kind == TokenKind::Name) {
          eat(TokenKind::Op, ".");
          type.name += "." + eat(TokenKind::Name).value;
        }
      }
    }
    TypeId id = arena_.addType(std::move(type));
    // arrays of it, the first length the outermost
    std::vector<std::pair<std::size_t, int>> lengths;
    while (peek().kind == TokenKind::Op && valueIs("[")) {
      eat(TokenKind::Op, "[");
      const Token& length = eat(TokenKind::Num);
      if (length.value.find_first_not_of("0123456789") != std::string::npos ||
          length.value.size() > 6 || std::stoul(length.value) == 0) {
        throw SderivError("parse",
                          "the length of an array is a whole number from 1, not " + length.value,
                          length.position);
      }
      eat(TokenKind::Op, "]");
      lengths.emplace_back(std::stoul(length.value), length.position);
    }
    for (auto length = lengths.rbegin(); length != lengths.rend(); ++length) {
      TypeExpression array;
      array.kind = TypeExpression::Kind::Array;
      array.length = length->first;
      array.items = {id};
      array.position = length->second;
      id = arena_.addType(std::move(array));
    }
    return id;
  }

  /// How deep expressions may nest, in parentheses, arguments, blocks and signs: deep enough for
  /// any source written or generated (the specification asks for at least 256 levels), and shallow
  /// enough that the parser, which recurses into them, cannot overflow its stack.
  static constexpr int MaxNesting = 2048;

  /// One more level of nesting while it lives.
  class Nesting {
public:
    explicit Nesting(Parser& parser) : parser_(parser) {
      if (++parser_.nesting_ > MaxNesting) {
        throw SderivError("parse",
                          "the expression is nested deeper than " + std::to_string(MaxNesting) +
                              " levels",
                          parser_.peek().position);
      }
    }
    ~Nesting() { --parser_.nesting_; }
    Nesting(const Nesting&) = delete;
    Nesting& operator=(const Nesting&) = delete;
    Nesting(Nesting&&) = delete;
    Nesting& operator=(Nesting&&) = delete;

private:
    Parser& parser_;
  };

  /// `def a = 1 def f(x) = a * x in f(2)`: definitions of an expression, which alone reads them,
  /// and after `in` its value.
  SurfaceId block() {
    SurfaceNode node;
    node.kind = SurfaceKind::Block;
    node.position = peek().position;
    std::set<std::string> names;
    while (peek().kind == TokenKind::Def) {
      const SurfaceId id = definition(DefinitionOf::Block);
      if (!names.insert(arena_[id].text).second) {
        throw SderivError(
            "parse", "duplicate definition `" + arena_[id].text + "`", arena_[id].position);
      }
      node.args.push_back(id);
    }
    if (peek().kind != TokenKind::In) {
      throw SderivError(
          "parse",
          "after the definitions of an expression, `in` and its value are expected, not " +
              (peek().kind == TokenKind::Eof ? "the end" : "'" + peek().value + "'"),
          peek().position);
    }
    eat(TokenKind::In);
    node.a = expression();
    return arena_.add(std::move(node));
  }

  SurfaceId expression() {
    const Nesting nesting(*this);
    if (peek().kind == TokenKind::Def) {
      return block();
    }
    // `if c then a else b`, its last branch as far as an expression goes, as the value of a block
    if (peek().kind == TokenKind::If) {
      SurfaceNode node;
      node.kind = SurfaceKind::Conditional;
      node.position = peek().position;
      eat(TokenKind::If);
      node.args.push_back(expression());
      eat(TokenKind::Then);
      node.args.push_back(expression());
      eat(TokenKind::Else);
      node.args.push_back(expression());
      return arena_.add(std::move(node));
    }
    const SurfaceId value = disjunction();
    // `e : elastic`: e as a value of the type, its fields those of the type
    if (peek().kind == TokenKind::Op && valueIs(":")) {
      SurfaceNode node;
      node.kind = SurfaceKind::Ascription;
      node.position = peek().position;
      eat(TokenKind::Op, ":");
      node.a = value;
      node.type = typeExpression();
      return arena_.add(std::move(node));
    }
    return value;
  }

  /// `a or b`, `a and b` and `not a`, which bind less than the comparisons, as in Python.
  SurfaceId disjunction() {
    SurfaceId lhs = conjunction();
    while (peek().kind == TokenKind::Or) {
      lhs = logical("or", lhs, [this] { return conjunction(); });
    }
    return lhs;
  }

  SurfaceId conjunction() {
    SurfaceId lhs = negation();
    while (peek().kind == TokenKind::And) {
      lhs = logical("and", lhs, [this] { return negation(); });
    }
    return lhs;
  }

  template <typename F>
  SurfaceId logical(const char* op, SurfaceId lhs, const F& operand) {
    SurfaceNode node;
    node.kind = SurfaceKind::Binary;
    node.position = peek().position;
    next();
    node.text = op;
    node.a = lhs;
    node.b = operand();
    return arena_.add(std::move(node));
  }

  SurfaceId negation() {
    const Nesting nesting(*this);
    if (peek().kind == TokenKind::Not) {
      SurfaceNode node;
      node.kind = SurfaceKind::Unary;
      node.position = peek().position;
      node.text = "not";
      next();
      node.a = negation();
      return arena_.add(std::move(node));
    }
    return comparison();
  }

  [[nodiscard]] bool atComparison() const {
    return peek().kind == TokenKind::Op && (valueIs("<") || valueIs("<=") || valueIs(">") ||
                                            valueIs(">=") || valueIs("==") || valueIs("!="));
  }

  /// `a < b` and the other comparisons, of two sums; they do not chain.
  SurfaceId comparison() {
    const SurfaceId lhs = additive();
    if (!atComparison()) {
      return lhs;
    }
    SurfaceNode node;
    node.kind = SurfaceKind::Binary;
    node.position = peek().position;
    node.text = next().value;
    node.a = lhs;
    node.b = additive();
    if (atComparison()) {
      throw SderivError(
          "parse", "comparisons do not chain: `a < b < c` is `a < b and b < c`", peek().position);
    }
    return arena_.add(std::move(node));
  }

  SurfaceId additive() {
    SurfaceId lhs = multiplicative();
    while (valueIs("+") || valueIs("-")) {
      SurfaceNode node;
      node.kind = SurfaceKind::Binary;
      node.position = peek().position;
      node.text = next().value;
      node.a = lhs;
      node.b = multiplicative();
      lhs = arena_.add(std::move(node));
    }
    return lhs;
  }

  SurfaceId multiplicative() {
    SurfaceId lhs = unary();
    // `a @ b` is matmul(a, b), as in Python
    while (peek().kind == TokenKind::Op && (valueIs("*") || valueIs("/") || valueIs("@"))) {
      SurfaceNode node;
      node.kind = SurfaceKind::Binary;
      node.position = peek().position;
      node.text = next().value;
      node.a = lhs;
      node.b = unary();
      lhs = arena_.add(std::move(node));
    }
    return lhs;
  }

  SurfaceId unary() {
    const Nesting nesting(*this);
    if (valueIs("-")) {
      SurfaceNode node;
      node.kind = SurfaceKind::Unary;
      node.position = peek().position;
      node.text = "neg";
      next();
      node.a = unary();
      return arena_.add(std::move(node));
    }
    return power();
  }

  SurfaceId power() {
    SurfaceId base = postfix();
    if (peek().kind == TokenKind::Pow) {
      SurfaceNode node;
      node.kind = SurfaceKind::Binary;
      node.position = peek().position;
      node.text = "pow";
      next();
      node.a = base;
      node.b = unary(); // right-associative
      return arena_.add(std::move(node));
    }
    return base;
  }

  /// A primary and what selects from it: `p.rho`, `a[0]`, `f(x).rho`, `m[1][2]`.
  SurfaceId postfix() {
    SurfaceId value = primary();
    while (peek().kind == TokenKind::Op && (valueIs(".") || valueIs("["))) {
      const Nesting nesting(*this);
      SurfaceNode node;
      node.position = peek().position;
      node.a = value;
      if (valueIs(".")) {
        eat(TokenKind::Op, ".");
        node.kind = SurfaceKind::Field;
        node.text = eat(TokenKind::Name).value;
      } else {
        eat(TokenKind::Op, "[");
        node.kind = SurfaceKind::Index;
        node.b = expression();
        eat(TokenKind::Op, "]");
      }
      value = arena_.add(std::move(node));
    }
    return value;
  }

  /// The token `ahead` tokens after the next one, or the end.
  [[nodiscard]] const Token& peekAt(std::size_t ahead) const {
    return tokens_[std::min(index_ + ahead, tokens_.size() - 1)];
  }

  SurfaceId primary() {
    const Token& token = peek();
    if (token.kind == TokenKind::Num) {
      next();
      SurfaceNode node;
      node.kind = SurfaceKind::Num;
      node.position = token.position;
      node.number = numberAt(token);
      return arena_.add(std::move(node));
    }
    // The whole point of confining strings: no case here, and the message says
    // where they ARE allowed rather than "unexpected token".
    if (token.kind == TokenKind::Str) {
      throw SderivError(
          "parse", "string literals are only allowed in a `dataset` declaration", token.position);
    }
    if (token.kind == TokenKind::Name) {
      const int position = token.position;
      std::string name = next().value;
      // `m.rho(x, y, z)`, a sample of the component rho of the grid m: a call of `m.rho`, a name no
      // declaration can have; without the call, `p.rho` is the field of a record (postfix())
      if (peek().kind == TokenKind::Op && valueIs(".") && peekAt(1).kind == TokenKind::Name &&
          peekAt(2).kind == TokenKind::Op && peekAt(2).value == "(") {
        eat(TokenKind::Op, ".");
        name += "." + eat(TokenKind::Name).value;
      }
      if (valueIs("(")) {
        eat(TokenKind::Op, "(");
        SurfaceNode node;
        node.kind = SurfaceKind::Call;
        node.position = position;
        node.text = std::move(name);
        if (!valueIs(")")) {
          node.args.push_back(expression());
          while (valueIs(",")) {
            eat(TokenKind::Op, ",");
            node.args.push_back(expression());
          }
        }
        eat(TokenKind::Op, ")");
        return arena_.add(std::move(node));
      }
      SurfaceNode node;
      node.kind = SurfaceKind::Name;
      node.position = position;
      node.text = std::move(name);
      return arena_.add(std::move(node));
    }
    if (token.kind == TokenKind::Op && token.value == "(") {
      eat(TokenKind::Op, "(");
      SurfaceId inner = expression();
      eat(TokenKind::Op, ")");
      return inner;
    }
    // a record, {rho = 2600, mu = 1e10}, its fields in their order, each once
    if (token.kind == TokenKind::Op && token.value == "{") {
      const Nesting nesting(*this);
      SurfaceNode node;
      node.kind = SurfaceKind::Record;
      node.position = token.position;
      eat(TokenKind::Op, "{");
      while (true) {
        const Token& field = eat(TokenKind::Name);
        if (std::find(node.params.begin(), node.params.end(), field.value) != node.params.end()) {
          throw SderivError(
              "parse", "the record has the field `" + field.value + "` twice", field.position);
        }
        node.params.push_back(field.value);
        eat(TokenKind::Op, "=");
        node.args.push_back(expression());
        if (!valueIs(",")) {
          break;
        }
        eat(TokenKind::Op, ",");
      }
      eat(TokenKind::Op, "}");
      return arena_.add(std::move(node));
    }
    // an array, [1, 2, 3]; a matrix is an array of arrays
    if (token.kind == TokenKind::Op && token.value == "[") {
      const Nesting nesting(*this);
      SurfaceNode node;
      node.kind = SurfaceKind::Array;
      node.position = token.position;
      eat(TokenKind::Op, "[");
      node.args.push_back(expression());
      // a comprehension, [f(i) for i in range(3)]: an element per element of an array
      if (peek().kind == TokenKind::For) {
        eat(TokenKind::For);
        node.kind = SurfaceKind::Comprehension;
        node.a = node.args.front();
        node.args.clear();
        node.text = eat(TokenKind::Name).value;
        eat(TokenKind::In);
        node.b = expression();
        eat(TokenKind::Op, "]");
        return arena_.add(std::move(node));
      }
      while (valueIs(",")) {
        eat(TokenKind::Op, ",");
        node.args.push_back(expression());
      }
      eat(TokenKind::Op, "]");
      return arena_.add(std::move(node));
    }
    throw SderivError(
        "parse", "unexpected '" + token.value + "'" + reservedNote(token), token.position);
  }

  /// The name a declaration of the module declares, qualified where the module is imported.
  [[nodiscard]] std::string qualified(const std::string& name) const {
    return qualifier_.empty() ? name : qualifier_ + "." + name;
  }

  const std::vector<Token>& tokens_;
  SurfaceArena& arena_;
  std::string qualifier_;
  std::size_t index_{0};
  int nesting_{0};
};

// ================================================= grid component functions =
struct ComponentFunction {
  std::size_t grid{0};
  std::int32_t component{0};
};

// std::map, not unordered: every diagnostic below iterates it, and a message
// whose ordering depends on a hash is a message that differs between builds.
using ComponentTable = std::map<std::string, ComponentFunction>;

ComponentTable checkGrids(const std::vector<GridDeclaration>& grids,
                          const std::set<std::string>& defNames) {
  ComponentTable table;
  std::set<std::string> gridNames;

  for (std::size_t g = 0; g < grids.size(); ++g) {
    const GridDeclaration& grid = grids[g];
    if (!gridNames.insert(grid.name).second) {
      throw SderivError("dataset", "duplicate dataset `" + grid.name + "`", grid.position);
    }
    // one namespace for grids and definitions, as in the core format; a bare name of a grid is
    // none of an input either (Lowering)
    if (defNames.count(grid.name) != 0) {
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
    // `m.rho`, which no other declaration can be called
    for (std::size_t c = 0; c < grid.components.size(); ++c) {
      table[grid.name + "." + grid.components[c]] = {g, static_cast<std::int32_t>(c)};
    }
  }
  return table;
}

// ============================================================== lowering ====

// A value of the full language: a number, which is a node of the program, a record of named values,
// or an array of values (a matrix is an array of arrays). Records and arrays exist only here: the
// program has the numbers they hold, each its own, and an operation on them is one per number.
struct Value {
  enum class Shape : std::uint8_t { Number, Record, Array };
  Shape shape{Shape::Number};
  NodeId node{NoNode};
  /// the names of the fields of a record, in their order
  std::vector<std::string> names;
  /// the fields of a record, or the elements of an array
  std::vector<Value> items;

  static Value number(NodeId node) {
    Value value;
    value.node = node;
    return value;
  }
  static Value array(std::vector<Value> items) {
    Value value;
    value.shape = Shape::Array;
    value.items = std::move(items);
    return value;
  }
  [[nodiscard]] bool isNumber() const { return shape == Shape::Number; }
  /// The field `name` of a record, or null.
  [[nodiscard]] const Value* field(const std::string& name) const {
    for (std::size_t i = 0; i < names.size(); ++i) {
      if (names[i] == name) {
        return &items[i];
      }
    }
    return nullptr;
  }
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
    for (std::size_t i = 0; i < value.names.size(); ++i) {
      text += (i == 0 ? "" : ", ") + value.names[i];
    }
    return text;
  }
  case Value::Shape::Array:
    break;
  }
  return "an array of " + std::to_string(value.items.size());
}

// A type, as a value is checked against it (`e : t`): a number, a record of typed fields, or an
// array of a length of a type; and how a message names it.
struct Type {
  enum class Kind : std::uint8_t { Number, Record, Array };
  Kind kind{Kind::Number};
  std::vector<std::string> names;
  /// the types of the fields of a record, or the element type of an array
  std::vector<Type> items;
  std::size_t length{0};
  std::string name{"number"};
};

/// The names of the leaves of a value, a state of the program each: `s`, `s[0]`, `s.v`, `s[1].v`.
void leafNames(const InitialValue& value, const std::string& name, std::vector<std::string>& out) {
  switch (value.shape) {
  case InitialValue::Shape::Number:
    out.push_back(name);
    return;
  case InitialValue::Shape::Record:
    for (std::size_t i = 0; i < value.items.size(); ++i) {
      leafNames(value.items[i], name + "." + value.names[i], out);
    }
    return;
  case InitialValue::Shape::Array:
    for (std::size_t i = 0; i < value.items.size(); ++i) {
      leafNames(value.items[i], name + "[" + std::to_string(i) + "]", out);
    }
    return;
  }
}

/// The numbers of an initial value, in the order of leafNames().
void leafNumbers(const InitialValue& value, std::vector<double>& out) {
  if (value.shape == InitialValue::Shape::Number) {
    out.push_back(value.number);
    return;
  }
  for (const auto& item : value.items) {
    leafNumbers(item, out);
  }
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

// A module of a compilation: the qualifier of the names of its declarations (empty for the module
// compiled), and the modules it imports, by the names it imports them as.
struct ModuleInfo {
  std::string qualifier;
  std::map<std::string, int> imports;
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
           const ComponentTable& components,
           const std::vector<GridId>& gridIds,
           const std::vector<ModuleInfo>& modules,
           Program& program)
      : surface_(surface), parsed_(parsed), components_(components), gridIds_(gridIds),
        modules_(modules), program_(program) {
    for (const SurfaceId id : parsed_.defs) {
      defs_[surface_[id].text] = id;
    }
    for (const auto& state : parsed_.states) {
      states_.insert(state.name);
    }
    builtinTypes_ = recordTypes();
  }

  /// The number `id` is, `what` for a message: an output, a next value, a condition.
  NodeId lower(SurfaceId id, const std::string& what) {
    return numberOf(surface_[id], lower(id, nullptr), what);
  }

  /// Evaluates the initial values of the states, numbers or records or arrays of numbers the
  /// program fixes; they give the shapes of the states.
  void initializeStates() {
    for (const auto& state : parsed_.states) {
      const SurfaceNode& at = surface_[state.initial];
      stateShapes_.emplace(state.name,
                           initialOf(at,
                                     lower(state.initial, nullptr),
                                     "the initial value of the state `" + state.name + "`"));
    }
  }

  /// The initial value of the state `name` (initializeStates()).
  [[nodiscard]] const InitialValue& initialOfState(const std::string& name) const {
    return stateShapes_.at(name);
  }

  /// Resolves the types the module declares, so that one that names no type is an error also where
  /// nothing uses it, and those of its inputs.
  void resolveTypes() {
    for (const auto& declaration : parsed_.types) {
      static_cast<void>(typeOf(declaration.type));
    }
    for (const auto& input : parsed_.inputs) {
      Type type = input.type == NoType ? Type{} : typeOf(input.type);
      const bool numbers = type.kind == Type::Kind::Record &&
                           std::all_of(type.items.begin(), type.items.end(), [](const Type& field) {
                             return field.kind == Type::Kind::Number;
                           });
      if (type.kind != Type::Kind::Number && !numbers) {
        failAt(input.position,
               "the input `" + input.name + "` is a number or a record of numbers, not a `" +
                   type.name + "`");
      }
      inputs_.emplace(input.name, std::move(type));
    }
  }

  /// The inputs of the program, those of the module in their order, where they are declared: of a
  /// record those of the names of its fields.
  [[nodiscard]] std::vector<std::pair<std::string, int>> inputNames() const {
    std::vector<std::pair<std::string, int>> names;
    for (const auto& input : parsed_.inputs) {
      const Type& type = inputs_.at(input.name);
      if (type.kind == Type::Kind::Number) {
        names.emplace_back(input.name, input.position);
      }
      for (const auto& field : type.names) {
        names.emplace_back(field, input.position);
      }
    }
    return names;
  }

  /// Finds what every name is that the modules read, in all their definitions, whether anything
  /// reads those or not, and in `expressions`, the others of the module compiled. A name that is
  /// nothing is an error, and so is a definition that reads itself, directly or through others.
  void resolveNames(const std::vector<SurfaceId>& expressions) {
    // in the order of the source, so that the first error is the one reported
    std::vector<SurfaceId> roots = parsed_.defs;
    roots.insert(roots.end(), expressions.begin(), expressions.end());
    std::stable_sort(roots.begin(), roots.end(), [&](SurfaceId a, SurfaceId b) {
      return surface_[a].position < surface_[b].position;
    });
    for (const SurfaceId root : roots) {
      reads_[root] = definitionsRead(root);
    }
    if (!undeclared_.empty()) {
      failUndeclared();
    }
    static_cast<void>(
        dependencyOrder(parsed_.defs, reads_, [&](const auto& cycle) { failCyclic(cycle); }));
  }

  /// The value `id` is: a number, a record or an array.
  Value lowerValue(SurfaceId id) { return lower(id, nullptr); }

  /// The number the definition `id` without parameters gives, as a value of its type where it
  /// gives one; `what` it is, for a message.
  NodeId lowerDefinition(SurfaceId id, const std::string& what) {
    if (const auto known = lowered_.find(id); known != lowered_.end()) {
      return numberOf(surface_[id], known->second, what);
    }
    return numberOf(surface_[id], definitionValue(surface_[id], nullptr), what);
  }

  /// The numbers of the value of the expression `id`, which has the shape of `shape`, in the order
  /// of leafNames(); `what` it is, for a message.
  std::vector<NodeId>
      leavesOfShape(SurfaceId id, const InitialValue& shape, const std::string& what) {
    std::vector<NodeId> leaves;
    collectLeaves(surface_[id], lowerValue(id), shape, what, leaves);
    return leaves;
  }

  /// Evaluates the definitions without parameters that `roots` read, expressions given to
  /// resolveNames() or definitions, directly or through others: each once, and after those it
  /// reads. So none is evaluated again where it is read once more, which would be exponential in
  /// the depth of a chain of shared definitions, and none inside another: the length of a chain of
  /// definitions takes no stack.
  void prepare(const std::vector<SurfaceId>& roots) {
    std::vector<SurfaceId> starts;
    for (const SurfaceId root : roots) {
      const auto& read = reads_.at(root);
      starts.insert(starts.end(), read.begin(), read.end());
    }
    for (const SurfaceId id : dependencyOrder(starts, reads_, [](const auto& /*cycle*/) {})) {
      const SurfaceNode& definition = surface_[id];
      if (definition.params.empty() && lowered_.count(id) == 0) {
        lowered_.emplace(id, definitionValue(definition, nullptr));
      }
    }
  }

  private:
  /// A block: its definitions by their names, and those its value reads, directly or through
  /// others, in the order they are evaluated in.
  struct Block {
    std::unordered_map<std::string, SurfaceId> definitions;
    std::vector<SurfaceId> order;
  };

  /// The values of the calls of definitions with parameters, by the definition and its arguments:
  /// their form and their numbers. The value of a call depends on nothing else, but for a
  /// definition of a block on the scope of the block.
  using Calls = std::map<std::tuple<SurfaceId, std::string, std::vector<NodeId>>, Value>;

  /// The values of names where an expression stands, from the innermost on: of the parameters of a
  /// call, of the name of a comprehension, or of the definitions of a block.
  struct Scope {
    Scope* outer{nullptr};
    std::map<std::string, Value> values;
    /// of a block, itself and the values of the calls of its definitions
    const Block* block{nullptr};
    Calls calls;
  };

  /// The scope from `scope` outwards that has the name `name`, or null.
  static Scope* scopeOf(Scope* scope, const std::string& name) {
    for (; scope != nullptr; scope = scope->outer) {
      if (scope->values.count(name) != 0 ||
          (scope->block != nullptr && scope->block->definitions.count(name) != 0)) {
        return scope;
      }
    }
    return nullptr;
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
    return info.qualifier.empty() ? text : info.qualifier + "." + text;
  }

  /// Whether `name` is the name a node of the module `module` imports a module as.
  [[nodiscard]] bool importsAs(int module, const std::string& name) const {
    return modules_[static_cast<std::size_t>(module)].imports.count(name) != 0;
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
    if (!library && gridNamed(name) != nullptr) {
      return Meaning::Dataset;
    }
    return isFunction(name) ? Meaning::Function : Meaning::Nothing;
  }

  /// What a call reaches: a definition, a component of a dataset or all of them, or a function of
  /// the language.
  struct Callee {
    enum class Kind : std::uint8_t { Definition, Component, Dataset, Language, Nothing };
    Kind kind{Kind::Nothing};
    SurfaceId definition{-1};
    const ComponentFunction* component{nullptr};
    const GridDeclaration* dataset{nullptr};
  };

  /// What the Call `node` reaches, whose name nothing binds. A definition without parameters is
  /// read where its name is, and a call of the name is the function of the language, as in the core
  /// format, where a program may have a definition `max` and call `max(a, b)`.
  [[nodiscard]] Callee calleeOf(const SurfaceNode& node) const {
    // the datasets are those of the module compiled
    if (const auto component = components_.find(node.text);
        node.module == 0 && component != components_.end()) {
      return {
          Callee::Kind::Component, -1, &component->second, &parsed_.grids[component->second.grid]};
    }
    const SurfaceId definition = definitionNamed(node.module, node.text);
    if (definition >= 0 && (!surface_[definition].params.empty() || !isCalledFunction(node.text))) {
      return {Callee::Kind::Definition, definition, nullptr, nullptr};
    }
    if (const GridDeclaration* dataset = node.module == 0 ? gridNamed(node.text) : nullptr;
        dataset != nullptr) {
      return {Callee::Kind::Dataset, -1, nullptr, dataset};
    }
    return {isCalledFunction(node.text) ? Callee::Kind::Language : Callee::Kind::Nothing,
            -1,
            nullptr,
            nullptr};
  }

  /// What binds names where an expression stands, from the innermost on: the parameters of a
  /// definition, the name of a comprehension, or the definitions of a block.
  struct Names {
    std::shared_ptr<const Names> outer;
    std::vector<std::string> values;
    /// the block whose definitions they are, or none, and the one of them the expression is in, or
    /// the block itself for its value
    SurfaceId block{-1};
    SurfaceId within{-1};
  };
  using NamesPointer = std::shared_ptr<const Names>;

  /// What a name is bound to where an expression stands: to nothing (`scope` is null), to a value,
  /// or to the definition `definition` of a block.
  struct Bound {
    const Names* scope{nullptr};
    SurfaceId definition{-1};
  };

  [[nodiscard]] Bound bound(const NamesPointer& names, const std::string& name) const {
    for (const Names* scope = names.get(); scope != nullptr; scope = scope->outer.get()) {
      if (scope->block >= 0) {
        const auto& definitions = blocks_.at(scope->block).definitions;
        if (const auto found = definitions.find(name); found != definitions.end()) {
          return {scope, found->second};
        }
      } else if (std::find(scope->values.begin(), scope->values.end(), name) !=
                 scope->values.end()) {
        return {scope, -1};
      }
    }
    return {};
  }

  /// The definitions of the modules that `root` reads directly, a definition or an expression, the
  /// definitions of the blocks in it included; a name it reads that is nothing is an error, or,
  /// where it may be an input, noted in `undeclared_`. In the order of the source, and without
  /// recursion. Fills `blocks_` and `blockReads_` for its blocks.
  std::vector<SurfaceId> definitionsRead(SurfaceId root) {
    std::vector<SurfaceId> found;
    std::vector<SurfaceId> blocks;
    std::vector<std::pair<SurfaceId, NamesPointer>> stack;
    // the value of a definition, where its parameters are bound; the types it names are checked
    const auto pushDefinition = [&](SurfaceId id, const NamesPointer& names) {
      const SurfaceNode& definition = surface_[id];
      checkType(definition.type);
      for (const TypeId type : definition.paramTypes) {
        checkType(type);
      }
      stack.emplace_back(definition.a,
                         definition.params.empty()
                             ? names
                             : std::make_shared<const Names>(Names{names, definition.params}));
    };
    if (surface_[root].kind == SurfaceKind::Def) {
      pushDefinition(root, nullptr);
    } else {
      stack.emplace_back(root, nullptr);
    }
    while (!stack.empty()) {
      const auto [id, names] = stack.back();
      stack.pop_back();
      const SurfaceNode& node = surface_[id];
      // the parts of a node are walked in the order of the source, so the last is pushed first
      const auto pushAll = [&, &names = names](const std::vector<SurfaceId>& parts) {
        for (auto part = parts.rbegin(); part != parts.rend(); ++part) {
          stack.emplace_back(*part, names);
        }
      };
      switch (node.kind) {
      case SurfaceKind::Num:
      case SurfaceKind::Def:
        break;
      case SurfaceKind::Ascription:
        checkType(node.type);
        stack.emplace_back(node.a, names);
        break;
      case SurfaceKind::Unary:
        stack.emplace_back(node.a, names);
        break;
      case SurfaceKind::Binary:
      case SurfaceKind::Index:
        pushAll({node.a, node.b});
        break;
      case SurfaceKind::Record:
      case SurfaceKind::Array:
      case SurfaceKind::Conditional:
        pushAll(node.args);
        break;
      case SurfaceKind::Block: {
        blocks.push_back(id);
        Block& block = blocks_[id];
        blockReads_[id];
        for (const SurfaceId definition : node.args) {
          block.definitions.emplace(surface_[definition].text, definition);
          blockReads_[definition];
        }
        // the value stands last, and is pushed first
        stack.emplace_back(node.a, std::make_shared<const Names>(Names{names, {}, id, id}));
        for (auto definition = node.args.rbegin(); definition != node.args.rend(); ++definition) {
          pushDefinition(*definition,
                         std::make_shared<const Names>(Names{names, {}, id, *definition}));
        }
        break;
      }
      case SurfaceKind::Comprehension:
        stack.emplace_back(node.b, names);
        stack.emplace_back(node.a, std::make_shared<const Names>(Names{names, {node.text}}));
        break;
      case SurfaceKind::Name:
        if (const Bound name = bound(names, node.text); name.scope == nullptr) {
          if (const SurfaceId definition = checkName(node); definition >= 0) {
            found.push_back(definition);
          }
        } else if (name.definition >= 0) {
          checkArguments(node, name.definition, 0);
          blockReads_[name.scope->within].push_back(name.definition);
        }
        break;
      case SurfaceKind::Field: {
        const SurfaceNode& base = surface_[node.a];
        const bool named =
            base.kind == SurfaceKind::Name && bound(names, base.text).scope == nullptr;
        // `lib.v`, a value of a module imported as lib
        if (named && importsAs(base.module, base.text)) {
          found.push_back(checkImported(node, base));
          break;
        }
        // `d.c`, a value per cell of the mesh
        if (named && base.module == 0 && gridNamed(base.text) != nullptr) {
          checkComponent(node, base.text, node.text, false);
          break;
        }
        stack.emplace_back(node.a, names);
        break;
      }
      case SurfaceKind::Call: {
        // `m.rho(x, y, z)` where m is a value and no dataset or module
        const std::string prefix = node.text.substr(0, node.text.find('.'));
        if (prefix != node.text && bound(names, prefix).scope != nullptr) {
          fail(node, "`" + prefix + "` is a value here, so `" + node.text + "` is no function");
        }
        if (const Bound name = bound(names, node.text); name.scope == nullptr) {
          if (const SurfaceId definition = checkCall(node); definition >= 0) {
            found.push_back(definition);
          }
        } else if (name.definition >= 0 && !surface_[name.definition].params.empty()) {
          checkArguments(node, name.definition, node.args.size());
          blockReads_[name.scope->within].push_back(name.definition);
        } else if (!isCalledFunction(node.text)) {
          fail(node, "`" + node.text + "` is a value here, and no function");
        }
        pushAll(node.args);
        break;
      }
      }
    }
    for (const SurfaceId id : blocks) {
      orderBlock(id);
    }
    return found;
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
    const auto& definitions = surface_[id].args;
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

  /// Checks that `type`, if it is one, names types that are.
  void checkType(TypeId type) const {
    if (type != NoType) {
      static_cast<void>(typeOf(type));
    }
  }

  /// Checks the Name `node`, which nothing binds; the definition it reads, if it is one.
  SurfaceId checkName(const SurfaceNode& node) {
    const std::string& name = node.text;
    switch (meaningOf(node)) {
    case Meaning::Input:
    case Meaning::State:
    case Meaning::Constant:
      return -1;
    case Meaning::Definition: {
      const SurfaceId id = definitionNamed(node.module, name);
      checkArguments(node, id, 0);
      return id;
    }
    case Meaning::Module:
      fail(node, "`" + name + "` is a module; its definitions are read as " + name + ".name");
    case Meaning::Dataset:
      if (gridNamed(name)->kind == "cells") {
        fail(node,
             "`" + name +
                 "` is a dataset of a value per cell of the mesh; a component of it is read as " +
                 name + ".c");
      }
      fail(node,
           "`" + name + "` is a dataset; a component of it is sampled as " + name +
               ".c(x, y, z), all of them as " + name + "(x, y, z)");
    case Meaning::Function:
      fail(node, "`" + name + "` is a function and must be called");
    case Meaning::Nothing:
      break;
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
    fail(*undeclared_.front(),
         "`" + names.front() + "` is not declared; a module declares its inputs, as `in " + list +
             "`");
  }

  /// Checks that the definition `id`, which `node` reads or calls, takes `arguments` arguments.
  void checkArguments(const SurfaceNode& node, SurfaceId id, std::size_t arguments) const {
    if (const auto& params = surface_[id].params; params.size() != arguments) {
      fail(node,
           "`" + node.text + "` expects " + std::to_string(params.size()) + " argument" +
               (params.size() == 1 ? "" : "s") + ", got " + std::to_string(arguments));
    }
  }

  /// The value of a module that the Field `node` of the name `base` of the module reads.
  [[nodiscard]] SurfaceId checkImported(const SurfaceNode& node, const SurfaceNode& base) const {
    const SurfaceId id = definitionNamed(node.module, base.text + "." + node.text);
    if (id < 0) {
      fail(node, "the module `" + base.text + "` has no definition `" + node.text + "`");
    }
    checkArguments(node, id, 0);
    return id;
  }

  /// Checks that the dataset `name` has the component `component`, which `node` reads, with
  /// coordinates or without.
  void checkComponent(const SurfaceNode& node,
                      const std::string& name,
                      const std::string& component,
                      bool coordinates) const {
    const GridDeclaration& dataset = *gridNamed(name);
    const std::string sample = name + "." + component;
    if (std::find(dataset.components.begin(), dataset.components.end(), component) ==
        dataset.components.end()) {
      std::string list;
      for (const auto& each : dataset.components) {
        list += (list.empty() ? "" : ", ") + each;
      }
      fail(node, "the dataset `" + name + "` has no component `" + component + "`; it has " + list);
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
    const auto dot = node.text.find('.');
    const std::string prefix = node.text.substr(0, dot);
    const std::string suffix = dot == std::string::npos ? "" : node.text.substr(dot + 1);
    switch (callee.kind) {
    case Callee::Kind::Definition:
      checkArguments(node, callee.definition, node.args.size());
      return callee.definition;
    case Callee::Kind::Component:
      checkComponent(node, prefix, suffix, true);
      return -1;
    case Callee::Kind::Dataset:
      if (callee.dataset->kind == "cells") {
        fail(node,
             "the dataset `" + node.text +
                 "` holds a value per cell of the mesh, read without coordinates, a component as " +
                 node.text + ".c");
      }
      return -1;
    case Callee::Kind::Language:
      return -1;
    case Callee::Kind::Nothing:
      break;
    }
    if (dot == std::string::npos) {
      fail(node, "unknown function `" + node.text + "`");
    }
    if (importsAs(node.module, prefix)) {
      fail(node, "the module `" + prefix + "` has no definition `" + suffix + "`");
    }
    if (node.module != 0 || gridNamed(prefix) == nullptr) {
      fail(node, "`" + prefix + "` is no dataset, so `" + node.text + "` samples nothing");
    }
    checkComponent(node, prefix, suffix, true);
    return -1;
  }

  [[noreturn]] void fail(const SurfaceNode& node, const std::string& message) const {
    throw SderivError("resolve", message, node.position);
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

  /// Whether `node` is a truth value, 1 or 0: a comparison, a logical operation, or a choice
  /// between such.
  [[nodiscard]] bool isTruthValue(NodeId node) {
    const auto chosen = [](const Node& n) -> std::array<NodeId, 2> {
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
      default:
        return false;
      }
    });
  }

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
      return op == "and" ? arena.pw(Fn::Select, n[0], truth(n[1]), arena.konst(0.0))
                         : arena.pw(Fn::Select, n[0], arena.konst(1.0), truth(n[1]));
    });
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

  /// The coordinates of a sample of the grid `grid` (an index of the declarations): as many as the
  /// IR allows, and its time axis among them.
  std::vector<NodeId> coordinatesOf(const SurfaceNode& node, std::size_t grid, Scope* scope) {
    if (node.args.empty() || node.args.size() > 6) {
      fail(node,
           "`" + node.text + "`: sampled with " + std::to_string(node.args.size()) +
               " coordinates, the IR allows 1..6");
    }
    const auto& timeAxis = parsed_.grids[grid].timeAxis;
    if (timeAxis.has_value() && static_cast<std::size_t>(*timeAxis) >= node.args.size()) {
      fail(node,
           "`" + node.text + "`: sampled with " + std::to_string(node.args.size()) +
               " coordinates, but axis " + std::to_string(*timeAxis) + " is the time");
    }
    std::vector<NodeId> coords;
    coords.reserve(node.args.size());
    for (const SurfaceId arg : node.args) {
      coords.push_back(numberOf(surface_[arg], lower(arg, scope), "a coordinate of a sample"));
    }
    return coords;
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
    Value out;
    out.shape = form->shape;
    out.names = form->names;
    out.items.reserve(form->items.size());
    for (std::size_t i = 0; i < form->items.size(); ++i) {
      std::vector<Value> parts;
      parts.reserve(args.size());
      for (const auto& arg : args) {
        if (arg.isNumber()) {
          parts.push_back(arg);
          continue;
        }
        const Value* part = nullptr;
        if (arg.shape == form->shape && arg.items.size() == form->items.size()) {
          part = arg.shape == Value::Shape::Array ? &arg.items[i] : arg.field(form->names[i]);
        }
        if (part == nullptr) {
          fail(at,
               "the operands of " + what + " do not fit: " + described(*form) + " and " +
                   described(arg));
        }
        parts.push_back(*part);
      }
      out.items.push_back(leafwise(at, what, parts, op));
    }
    return out;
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

  /// The value of `node` where the program fixes it -- a number, or operations of such -- or
  /// nothing where it depends on the point.
  [[nodiscard]] std::optional<double> fixedValueOf(NodeId node) {
    const auto operands = [](const Node& n) -> std::array<NodeId, 2> {
      return n.kind == Kind::PW ? std::array<NodeId, 2>{n.a, n.b}
                                : std::array<NodeId, 2>{NoNode, NoNode};
    };
    return foundOnce(fixedValues_, node, operands, [&](const Node& n) -> std::optional<double> {
      if (n.kind == Kind::Const) {
        return n.value;
      }
      if (n.kind != Kind::PW || n.a == NoNode) {
        return std::nullopt;
      }
      const auto a = fixedValues_.at(n.a);
      const auto b = n.b == NoNode ? a : fixedValues_.at(n.b);
      return a.has_value() && b.has_value() ? fixedOperation(n.fn, *a, *b) : std::nullopt;
    });
  }

  /// `fn` of the numbers `a` and `b` (`a` alone, of one argument), or nothing where a program does
  /// not fix the values of `fn`.
  [[nodiscard]] static std::optional<double> fixedOperation(Fn fn, double a, double b) {
    switch (fn) {
    case Fn::Neg:
      return -a;
    case Fn::Floor:
      return std::floor(a);
    case Fn::Ceil:
      return std::ceil(a);
    case Fn::Add:
      return a + b;
    case Fn::Sub:
      return a - b;
    case Fn::Mul:
      return a * b;
    case Fn::Div:
      return a / b;
    case Fn::Min:
      return std::min(a, b);
    case Fn::Max:
      return std::max(a, b);
    default:
      return std::nullopt;
    }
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
      fail(at, what + " is a whole number the program fixes, not one of the point");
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
      for (const auto& item : value.items) {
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
    for (const auto& item : value.items) {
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
    Value acc = array.items.front();
    for (std::size_t i = 1; i < array.items.size(); ++i) {
      acc = pointwise(at, what, fn, {acc, array.items[i]});
    }
    return acc;
  }

  /// matmul(a, b): of matrices, or of a matrix and a vector, a vector on the left a row and on
  /// the right a column; each element a dot product.
  Value matmulOf(const SurfaceNode& at, const std::string& what, const Value& a, const Value& b) {
    // a matrix or a vector on either side: a vector on the left is a row, on the right a column
    const auto isMatrix = [](const Value& value) {
      return value.shape == Value::Shape::Array && !value.items.empty() &&
             value.items.front().shape == Value::Shape::Array;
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
    const std::vector<Value> values(array ? args[first].items.begin() : args.begin() + first,
                                    array ? args[first].items.end() : args.end());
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
      return Value::number(arena.konst(static_cast<double>(args[0].items.size())));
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
      for (std::size_t i = 0; i < value.items.size(); ++i) {
        form += value.names[i] + ':';
        keyOf(value.items[i], leaves, form);
        form += ',';
      }
      form += '}';
      return;
    case Value::Shape::Array:
      form += '[';
      for (const auto& item : value.items) {
        keyOf(item, leaves, form);
        form += ',';
      }
      form += ']';
      return;
    }
  }

  [[noreturn]] void failAt(int position, const std::string& message) const {
    throw SderivError("resolve", message, position);
  }

  /// The type `id`, the names of types replaced by what they stand for.
  [[nodiscard]] Type typeOf(TypeId id) const {
    std::vector<std::string> resolving;
    return resolved(id, resolving);
  }

  [[nodiscard]] Type resolved(TypeId id, std::vector<std::string>& resolving) const {
    const TypeExpression& expression = surface_.type(id);
    Type type;
    switch (expression.kind) {
    case TypeExpression::Kind::Number:
      return type;
    case TypeExpression::Kind::Record: {
      type.kind = Type::Kind::Record;
      type.names = expression.fields;
      type.name = "{";
      for (std::size_t i = 0; i < expression.fields.size(); ++i) {
        type.items.push_back(resolved(expression.items[i], resolving));
        type.name += (i == 0 ? "" : ", ") + expression.fields[i];
      }
      type.name += "}";
      return type;
    }
    case TypeExpression::Kind::Array:
      type.kind = Type::Kind::Array;
      type.length = expression.length;
      type.items.push_back(resolved(expression.items.front(), resolving));
      type.name = type.items.front().name + "[" + std::to_string(type.length) + "]";
      return type;
    case TypeExpression::Kind::Name:
      break;
    }
    // a type of its module or of one that module imports, else one of SeisSol
    const std::string qualified = qualifiedName(expression.module, expression.name);
    for (const auto& declaration : parsed_.types) {
      if (declaration.name != qualified) {
        continue;
      }
      if (std::find(resolving.begin(), resolving.end(), declaration.name) != resolving.end()) {
        failAt(declaration.position,
               "the type `" + declaration.name + "` is defined in terms of itself");
      }
      resolving.push_back(declaration.name);
      type = resolved(declaration.type, resolving);
      resolving.pop_back();
      type.name = declaration.name;
      return type;
    }
    const auto builtin = builtinTypes_.find(expression.name);
    if (builtin == builtinTypes_.end()) {
      std::string known;
      for (const auto& [name, fields] : builtinTypes_) {
        known += (known.empty() ? "" : ", ") + name;
      }
      failAt(expression.position,
             "unknown type `" + expression.name +
                 "`; a type is number, one a module declares with `type`, or one of SeisSol" +
                 (known.empty() ? std::string() : " (" + known + ")"));
    }
    type.kind = Type::Kind::Record;
    type.names = builtin->second;
    type.items.assign(type.names.size(), Type{});
    type.name = expression.name;
    return type;
  }

  /// `value`, of `at`, as a value of `type`: checked, and of the fields of the type, in its order;
  /// a record may have more, which the value leaves out. `what` it is, for a message.
  Value conformed(const SurfaceNode& at,
                  const Value& value,
                  const Type& type,
                  const std::string& what) const {
    const auto refuse = [&](const std::string& why) {
      fail(at, what + " is no `" + type.name + "`: " + why);
    };
    switch (type.kind) {
    case Type::Kind::Number:
      if (!value.isNumber()) {
        refuse("it is " + described(value));
      }
      return value;
    case Type::Kind::Array: {
      if (value.shape != Value::Shape::Array || value.items.size() != type.length) {
        refuse("it is " + described(value));
      }
      std::vector<Value> items;
      for (std::size_t i = 0; i < value.items.size(); ++i) {
        items.push_back(conformed(
            at, value.items[i], type.items.front(), what + ", element " + std::to_string(i) + ","));
      }
      return Value::array(std::move(items));
    }
    case Type::Kind::Record:
      break;
    }
    if (value.shape != Value::Shape::Record) {
      refuse("it is " + described(value));
    }
    Value record;
    record.shape = Value::Shape::Record;
    record.names = type.names;
    for (std::size_t i = 0; i < type.names.size(); ++i) {
      const Value* field = value.field(type.names[i]);
      if (field == nullptr) {
        refuse("it has no field `" + type.names[i] + "`");
      }
      record.items.push_back(
          conformed(at, *field, type.items[i], what + ", field " + type.names[i] + ","));
    }
    return record;
  }

  /// The value of the input `name` of the module: a number of the point, or a record of such, the
  /// inputs of the names of its fields.
  Value inputValue(const std::string& name) {
    const Type& type = inputs_.at(name);
    if (type.kind == Type::Kind::Number) {
      return Value::number(program_.arena().field(name));
    }
    Value record;
    record.shape = Value::Shape::Record;
    record.names = type.names;
    for (const auto& field : type.names) {
      record.items.push_back(Value::number(program_.arena().field(field)));
    }
    return record;
  }

  /// `value`, of `at`, as a value of `type` where that is one; `what` and `name` say what it is.
  [[gnu::noinline]] Value conformed(const SurfaceNode& at,
                                    Value value,
                                    TypeId type,
                                    const char* what,
                                    const std::string& name = "") const {
    return type == NoType ? value : conformed(at, value, typeOf(type), what + name);
  }

  /// The value of the definition `definition` in `scope`, which has its parameters, as a value of
  /// its type where it gives one.
  Value definitionValue(const SurfaceNode& definition, Scope* scope) {
    return conformed(
        definition, lower(definition.a, scope), definition.type, "the value of ", definition.text);
  }

  /// The numbers of `value`, which has the shape of `shape`, in the order of leafNames(); `what` it
  /// is, for a message.
  void collectLeaves(const SurfaceNode& at,
                     const Value& value,
                     const InitialValue& shape,
                     const std::string& what,
                     std::vector<NodeId>& leaves) const {
    const auto misfit = [&]() {
      fail(at, what + " has the shape of its initial value, and " + described(value) + " has not");
    };
    switch (shape.shape) {
    case InitialValue::Shape::Number:
      if (!value.isNumber()) {
        misfit();
      }
      leaves.push_back(value.node);
      return;
    case InitialValue::Shape::Record:
      if (value.shape != Value::Shape::Record || value.items.size() != shape.items.size()) {
        misfit();
      }
      for (std::size_t i = 0; i < shape.items.size(); ++i) {
        const Value* field = value.field(shape.names[i]);
        if (field == nullptr) {
          misfit();
        }
        collectLeaves(at, *field, shape.items[i], what, leaves);
      }
      return;
    case InitialValue::Shape::Array:
      if (value.shape != Value::Shape::Array || value.items.size() != shape.items.size()) {
        misfit();
      }
      for (std::size_t i = 0; i < shape.items.size(); ++i) {
        collectLeaves(at, value.items[i], shape.items[i], what, leaves);
      }
      return;
    }
  }

  /// `value`, of `at`, as an initial value: a number the program fixes, or a record or an array of
  /// such. `what` it is, for a message.
  InitialValue initialOf(const SurfaceNode& at, const Value& value, const std::string& what) {
    InitialValue initial;
    switch (value.shape) {
    case Value::Shape::Number: {
      const auto fixed = fixedValueOf(value.node);
      if (!fixed.has_value()) {
        fail(at, what + " is a number the program fixes, not one of the point");
      }
      initial.number = *fixed;
      return initial;
    }
    case Value::Shape::Record:
      initial.shape = InitialValue::Shape::Record;
      initial.names = value.names;
      break;
    case Value::Shape::Array:
      initial.shape = InitialValue::Shape::Array;
      break;
    }
    for (const auto& item : value.items) {
      initial.items.push_back(initialOf(at, item, what));
    }
    return initial;
  }

  /// The value of the state `name` of the shape `shape`: its value of the previous call, a state of
  /// the program per number.
  Value stateValue(const InitialValue& shape, const std::string& name) {
    switch (shape.shape) {
    case InitialValue::Shape::Number:
      return Value::number(program_.arena().field(name));
    case InitialValue::Shape::Record: {
      Value record;
      record.shape = Value::Shape::Record;
      record.names = shape.names;
      for (std::size_t i = 0; i < shape.items.size(); ++i) {
        record.items.push_back(stateValue(shape.items[i], name + "." + shape.names[i]));
      }
      return record;
    }
    case InitialValue::Shape::Array:
      break;
    }
    std::vector<Value> items;
    for (std::size_t i = 0; i < shape.items.size(); ++i) {
      items.push_back(stateValue(shape.items[i], name + "[" + std::to_string(i) + "]"));
    }
    return Value::array(std::move(items));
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
      return conformed(node, lower(node.a, scope), node.type, "the value");
    case SurfaceKind::Comprehension:
      return valueOfComprehension(node, scope);
    case SurfaceKind::Record:
      return valueOfRecord(node, scope);
    case SurfaceKind::Array:
      return Value::array(valuesOf(node.args, scope));
    case SurfaceKind::Field:
      return valueOfField(node, scope);
    case SurfaceKind::Index:
      return valueOfIndex(node, scope);
    case SurfaceKind::Call:
      return valueOfCall(node, scope);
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
      return binding->values.at(node.text);
    }
    switch (meaningOf(node)) {
    case Meaning::Input:
      return inputValue(node.text);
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
      return lowered_.at(definitionNamed(node.module, node.text));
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
      value = operated(binary, std::move(value), lower(binary.b, scope));
    }
    return value;
  }

  /// The operation of the Binary `node` of the values `a` and `b`.
  [[gnu::noinline]] Value operated(const SurfaceNode& node, Value a, Value b) {
    if (node.text == "@") {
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
    return pointwise(node, "`if`", Fn::Select, valuesOf(node.args, scope));
  }

  [[gnu::noinline]] Value valueOfRecord(const SurfaceNode& node, Scope* scope) {
    Value record;
    record.shape = Value::Shape::Record;
    record.names = node.params;
    record.items = valuesOf(node.args, scope);
    return record;
  }

  [[gnu::noinline]] Value valueOfBlock(SurfaceId id, Scope* scope) {
    const Block& block = blocks_.at(id);
    Scope inner{scope, {}, &block, {}};
    for (const SurfaceId each : block.order) {
      if (const SurfaceNode& definition = surface_[each]; definition.params.empty()) {
        inner.values.emplace(definition.text, definitionValue(definition, &inner));
      }
    }
    return lower(surface_[id].a, &inner);
  }

  [[gnu::noinline]] Value valueOfComprehension(const SurfaceNode& node, Scope* scope) {
    // [e for v in a]: e with v bound to every element of a
    const Value array = lower(node.b, scope);
    if (array.shape != Value::Shape::Array) {
      fail(node, "a comprehension runs over an array, not " + described(array));
    }
    std::vector<Value> items;
    items.reserve(array.items.size());
    for (const auto& element : array.items) {
      Scope inner{scope, {{node.text, element}}, nullptr, {}};
      items.push_back(lower(node.a, &inner));
    }
    return Value::array(std::move(items));
  }

  [[gnu::noinline]] Value valueOfField(const SurfaceNode& node, Scope* scope) {
    const SurfaceNode& base = surface_[node.a];
    if (base.kind == SurfaceKind::Name && scopeOf(scope, base.text) == nullptr) {
      // `lib.v`: the value v of a module imported as lib
      if (importsAs(base.module, base.text)) {
        return lowered_.at(definitionNamed(base.module, base.text + "." + node.text));
      }
      // `d.c` of data on the mesh: the value of the cell of the point, an input channel the
      // consumer binds per cell (and the program has after all others, addCellChannels())
      if (base.module == 0 && gridNamed(base.text) != nullptr) {
        return Value::number(program_.arena().field(base.text + "." + node.text));
      }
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
        wholeNumberOf(node, lower(node.b, scope), 0, array.items.size(), "the index");
    return array.items[index];
  }

  [[gnu::noinline]] Value valueOfCall(const SurfaceNode& node, Scope* scope) {
    // a definition with parameters of a block is evaluated in the scope of the block; where the
    // name is that of a value, the call is of the function of the language
    if (Scope* const binding = scopeOf(scope, node.text); binding != nullptr) {
      const SurfaceId local =
          binding->block == nullptr ? -1 : binding->block->definitions.at(node.text);
      return local >= 0 && !surface_[local].params.empty()
                 ? callOfDefinition(node, scope, local, binding)
                 : callOfLanguage(node, valuesOf(node.args, scope));
    }
    const Callee callee = calleeOf(node);
    switch (callee.kind) {
    case Callee::Kind::Definition:
      return callOfDefinition(node, scope, callee.definition, nullptr);
    case Callee::Kind::Component: {
      const auto grid = callee.component->grid;
      const auto coords = coordinatesOf(node, grid, scope);
      return Value::number(
          program_.arena().lookup(gridIds_[grid], callee.component->component, coords));
    }
    case Callee::Kind::Dataset:
      return callOfDataset(node, scope, *callee.dataset);
    case Callee::Kind::Language:
    case Callee::Kind::Nothing:
      break;
    }
    return callOfLanguage(node, valuesOf(node.args, scope));
  }

  /// The value of the definition `id` with parameters, called by `node` in `scope`: one of the
  /// block of the scope `binding`, or, where that is null, of a module.
  [[gnu::noinline]] Value
      callOfDefinition(const SurfaceNode& node, Scope* scope, SurfaceId id, Scope* binding) {
    const SurfaceNode& definition = surface_[id];
    Scope inner{binding, {}, nullptr, {}};
    for (std::size_t i = 0; i < definition.params.size(); ++i) {
      inner.values.emplace(definition.params[i], argumentOf(node, scope, definition, i));
    }
    Calls& calls = binding == nullptr ? calls_ : binding->calls;
    const auto [call, isNew] = calls.try_emplace(keyOfCall(id, inner));
    if (isNew) {
      call->second = definitionValue(definition, &inner);
    }
    return call->second;
  }

  /// The argument `i` of the call `node` in `scope` of `definition`, as a value of the type of its
  /// parameter where that gives one.
  [[gnu::noinline]] Value argumentOf(const SurfaceNode& node,
                                     Scope* scope,
                                     const SurfaceNode& definition,
                                     std::size_t i) {
    Value argument = lower(node.args[i], scope);
    return definition.paramTypes[i] == NoType
               ? argument
               : conformed(node,
                           argument,
                           typeOf(definition.paramTypes[i]),
                           "the argument " + definition.params[i] + " of " + node.text);
  }

  /// What the value of a call of the definition `id` with the arguments `arguments` is kept by.
  [[gnu::noinline]] static Calls::key_type keyOfCall(SurfaceId id, const Scope& arguments) {
    std::vector<NodeId> leaves;
    std::string form;
    for (const auto& [name, argument] : arguments.values) {
      keyOf(argument, leaves, form);
      form += ';';
    }
    return {id, std::move(form), std::move(leaves)};
  }

  /// m(x, y, z): every component of the dataset m, a record of their names.
  [[gnu::noinline]] Value
      callOfDataset(const SurfaceNode& node, Scope* scope, const GridDeclaration& dataset) {
    const auto grid = static_cast<std::size_t>(&dataset - parsed_.grids.data());
    const auto coords = coordinatesOf(node, grid, scope);
    Value record;
    record.shape = Value::Shape::Record;
    record.names = dataset.components;
    for (std::size_t c = 0; c < dataset.components.size(); ++c) {
      record.items.push_back(Value::number(
          program_.arena().lookup(gridIds_[grid], static_cast<std::int32_t>(c), coords)));
    }
    return record;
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

  /// The grid of the name `name`, or null.
  [[nodiscard]] const GridDeclaration* gridNamed(const std::string& name) const {
    for (const auto& grid : parsed_.grids) {
      if (grid.name == name) {
        return &grid;
      }
    }
    return nullptr;
  }

  const SurfaceArena& surface_;
  const ParsedProgram& parsed_;
  const ComponentTable& components_;
  const std::vector<GridId>& gridIds_;
  const std::vector<ModuleInfo>& modules_;
  Program& program_;
  /// the definitions of all modules, by their qualified names
  std::map<std::string, SurfaceId> defs_;
  std::set<std::string> states_;
  /// the inputs of the module and their types (resolveTypes())
  std::map<std::string, Type> inputs_;
  /// the initial value of every state, which gives its shape (initializeStates())
  std::map<std::string, InitialValue> stateShapes_;
  /// the types SeisSol offers by name (recordTypes())
  std::map<std::string, std::vector<std::string>> builtinTypes_;
  /// the definitions every definition and every other expression reads (resolveNames())
  Reads reads_;
  /// the names that are nothing, which may be inputs the module does not declare
  std::vector<const SurfaceNode*> undeclared_;
  /// the value of every definition without parameters evaluated so far (prepare())
  std::unordered_map<SurfaceId, Value> lowered_;
  /// the values of the calls of the definitions of the modules so far
  Calls calls_;
  /// the blocks, by their nodes, and which definitions of its block every definition of one reads,
  /// and the value of the block, by the node of the block (definitionsRead())
  std::unordered_map<SurfaceId, Block> blocks_;
  Reads blockReads_;
  /// the levels of the evaluation at present (Level)
  int depth_{0};
  /// whether a node is a truth value, and the value a node has where the program fixes it, of the
  /// nodes asked for so far and those below them
  std::unordered_map<NodeId, bool> truthValues_;
  std::unordered_map<NodeId, std::optional<double>> fixedValues_;

  public:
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

/// The tokens of the module `text`, their positions past `base`.
std::vector<Token> tokensAt(const std::string& text, int base) {
  std::vector<Token> tokens;
  try {
    tokens = tokenize(text);
  } catch (const SderivError& error) {
    throw SderivError("lex", std::string(error.what()).substr(5), error.position() + base);
  }
  for (auto& token : tokens) {
    token.position += base;
  }
  return tokens;
}

/// Loads the modules `parsed` imports, and those they import, into `surface`: every module once,
/// its definitions and types added to `parsed` under their qualified names, and its imports
/// recorded in `modules`. A module of the library is `std:name`; a file is relative to the
/// directory of the file importing it.
void loadImports(ParsedProgram& parsed,
                 SurfaceArena& surface,
                 std::vector<ModuleInfo>& modules,
                 std::vector<ModuleSource>& sources) {
  std::map<std::string, int> loaded;
  std::vector<std::string> loading;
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
        // the qualifier of its names: the name it is imported as, unique among the modules
        std::string qualifier = declaration.name;
        for (int n = 2;
             std::any_of(modules.begin(),
                         modules.end(),
                         [&](const auto& module) { return module.qualifier == qualifier; });
             ++n) {
          qualifier = declaration.name + "~" + std::to_string(n);
        }
        const int index = static_cast<int>(modules.size());
        modules.push_back(ModuleInfo{qualifier, {}});
        loaded.emplace(key, index);
        const int base = sources.back().base + static_cast<int>(sources.back().text.size()) + 1;
        sources.push_back(ModuleSource{file, text, base});
        loading.push_back(key);
        const auto tokens = tokensAt(text, base);
        surface.setModule(index);
        ParsedProgram module = Parser(tokens, surface, qualifier).program();
        surface.setModule(0);
        const std::string own =
            declaration.file ? std::filesystem::path(file).parent_path().string() : std::string();
        for (const auto& nested : module.imports) {
          // first the module, which joins `modules` and may move them
          const int target = load(index, nested, own);
          modules[static_cast<std::size_t>(index)].imports.emplace(nested.name, target);
        }
        loading.pop_back();
        parsed.defs.insert(parsed.defs.end(), module.defs.begin(), module.defs.end());
        parsed.types.insert(parsed.types.end(), module.types.begin(), module.types.end());
        return index;
      };
  const std::string directory =
      sources.front().file.empty()
          ? std::string()
          : std::filesystem::path(sources.front().file).parent_path().string();
  for (const auto& declaration : parsed.imports) {
    const int index = load(0, declaration, directory);
    modules.front().imports.emplace(declaration.name, index);
  }
}

/// Compiles the module `source` into `program`, with those it imports, which join `sources`.
void compileModules(const std::string& source,
                    const SderivOptions& options,
                    Program& program,
                    std::vector<ModuleSource>& sources) {
  SurfaceArena surface;
  const auto tokens = tokenize(source);
  Parser parser(tokens, surface);
  ParsedProgram parsed = parser.program();
  // the modules it imports, whose definitions and types join its own
  std::vector<ModuleInfo> modules(1);
  loadImports(parsed, surface, modules, sources);

  if (parsed.outputOrder.empty()) {
    throw SderivError("parse", "the module declares no outputs, as `out v = ...`", 0);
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
  const ComponentTable components = checkGrids(parsed.grids, defNames);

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
    if (components.count(state.name) != 0) {
      throw SderivError("state",
                        "the state `" + state.name + "` has the name of a dataset component",
                        state.position);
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
            return grid.name == input.name;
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

  std::vector<GridId> gridIds;
  gridIds.reserve(parsed.grids.size());
  for (const auto& grid : parsed.grids) {
    reader::datafield::GridDesc desc;
    // Grid.h is the contract; the surface vocabularies map onto it here.
    // `components` deliberately does NOT reach the desc: Grid.h declines to
    // carry a component-name table, because Kind::Lookup already holds a
    // resolved integer and a second name-resolution path is the defect class
    // this frontend exists to remove. The names stay in ComponentTable, which
    // is frontend-local and already built above.
    //
    // GridDesc::boundary and GridDesc::timeAxis come from the form with attributes; the short
    // form clamps and has no time axis.
    auto spec = grid.spec();
    // relative to the directory of the file of the module, as easi and the parameter file have it
    if (spec.kind != "inline") {
      std::filesystem::path path(grid.file);
      if (path.is_relative() && !options.file.empty()) {
        path = (std::filesystem::path(options.file).parent_path() / path).lexically_normal();
      }
      spec.path = path.string();
    }
    desc = reader::datafield::gridDescOf(spec);
    if (!reader::datafield::sampledAtCoordinates(desc.kind)) {
      // its input channels are named after it, `d.c`: two names of one file are two datasets
      desc.name = grid.name;
    }
    // internGrid dedupes, so two outputs naming the same grid share a GridId
    // and the backend loads the file once. The names are what the core format prints.
    gridIds.push_back(program.internGrid(desc));
    program.nameGrid(gridIds.back(), GridNames{grid.name, grid.components});
  }

  // the names modules are imported as are no other names of the module
  for (const auto& declaration : parsed.imports) {
    const bool taken =
        defNames.count(declaration.name) != 0 || stateNames.count(declaration.name) != 0 ||
        std::any_of(parsed.inputs.begin(),
                    parsed.inputs.end(),
                    [&](const auto& input) { return input.name == declaration.name; }) ||
        std::any_of(parsed.grids.begin(), parsed.grids.end(), [&](const auto& grid) {
          return grid.name == declaration.name;
        });
    if (taken) {
      throw SderivError("import",
                        "the module is imported as `" + declaration.name +
                            "`, the name of an input, a definition, a state or a dataset",
                        declaration.position);
    }
  }

  Lowering lowering(surface, parsed, components, gridIds, modules, program);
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
  for (const auto& state : parsed.states) {
    initials.push_back(state.initial);
  }
  std::vector<SurfaceId> computed = parsed.spreads;
  for (const auto& output : parsed.named) {
    computed.push_back(output.value);
  }
  for (const auto& next : parsed.nexts) {
    computed.push_back(next.value);
  }
  for (const auto& check : parsed.checks) {
    computed.push_back(check.first);
  }
  {
    std::vector<SurfaceId> expressions = initials;
    expressions.insert(expressions.end(), computed.begin(), computed.end());
    lowering.resolveNames(expressions);
  }
  computed.insert(computed.end(), parsed.exports.begin(), parsed.exports.end());
  lowering.prepare(initials);
  lowering.initializeStates();
  lowering.prepare(computed);

  // the outputs, in the order of the source, and where they are, for their `meta line`
  std::vector<std::pair<std::string, NodeId>> roots;
  std::vector<int> rootPositions;
  for (const auto& [kind, index] : parsed.outputOrder) {
    if (kind == OutputKind::Named) {
      // `out v = e`: an output, no definition
      const NamedValue& output = parsed.named[index];
      roots.emplace_back(output.name,
                         lowering.lower(output.value, "the output `" + output.name + "`"));
      rootPositions.push_back(output.position);
      continue;
    }
    if (kind == OutputKind::Definition) {
      const SurfaceId id = parsed.exports[index];
      roots.emplace_back(surface[id].text,
                         lowering.lowerDefinition(id, "the output `" + surface[id].text + "`"));
      rootPositions.push_back(surface[id].position);
      continue;
    }
    // `out e`: a field of the record e is an output of its name
    const SurfaceId id = parsed.spreads[index];
    const Value record = lowering.lowerValue(id);
    if (record.shape != Value::Shape::Record) {
      throw SderivError("resolve",
                        "`out` of an expression gives the fields of a record as outputs, and "
                        "this is " +
                            described(record) + "; `out v = e` gives one output",
                        surface[id].position);
    }
    for (std::size_t i = 0; i < record.items.size(); ++i) {
      if (!record.items[i].isNumber()) {
        throw SderivError("resolve",
                          "the output `" + record.names[i] + "` is a number, not " +
                              described(record.items[i]),
                          surface[id].position);
      }
      roots.emplace_back(record.names[i], record.items[i].node);
      rootPositions.push_back(surface[id].position);
    }
  }

  // the next values of the states: a state of an array or a record is a state of the program per
  // number, `s[0]`, `s.v`, whose next value is the number of the next value of the same place
  struct StateLeaf {
    std::string name;
    double initial{0.0};
    NodeId next{NoNode};
    ValueType type{ValueType::Real};
    int position{0};
  };
  std::vector<StateLeaf> stateLeaves;
  for (const auto& state : parsed.states) {
    const InitialValue& initial = lowering.initialOfState(state.name);
    std::vector<std::string> names;
    leafNames(initial, state.name, names);
    std::vector<double> numbers;
    leafNumbers(initial, numbers);
    const auto nexts = lowering.leavesOfShape(
        nextValues.at(state.name), initial, "the next value of the state `" + state.name + "`");
    for (std::size_t i = 0; i < names.size(); ++i) {
      stateLeaves.push_back(StateLeaf{names[i], numbers[i], nexts[i], state.type, state.position});
    }
  }
  // and those of the checks
  std::vector<NodeId> checkRoots;
  for (const auto& check : parsed.checks) {
    checkRoots.push_back(lowering.lower(check.first, "the condition of a check"));
  }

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
    return SourcePosition{position.file, position.line, position.column};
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
    const SourcePosition position{
        values[1].text, std::stoi(values[2].text), std::stoi(values[3].text)};
    if (defNames.count(name) != 0) {
      // of a definition the program does not read, nothing
      if (const auto node = lowering.definition(name); node.has_value()) {
        lines.push_back(SourceOf{SourceOf::What::Node, *node, std::string(), position});
      }
      lined.emplace(SourceOf::What::Node, name);
    } else if (std::any_of(stateLeaves.begin(), stateLeaves.end(), [&](const auto& leaf) {
                 return leaf.name == name;
               })) {
      lines.push_back(SourceOf{SourceOf::What::State, NoNode, name, position});
      lined.emplace(SourceOf::What::State, name);
    } else if (std::any_of(roots.begin(), roots.end(), [&](const auto& root) {
                 return root.first == name;
               })) {
      lines.push_back(SourceOf{SourceOf::What::Output, NoNode, name, position});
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
      program.addSource(
          SourceOf{SourceOf::What::Node, *node, std::string(), at(surface[id].position)});
    }
  }
  for (std::size_t i = 0; i < roots.size(); ++i) {
    if (lined.count({SourceOf::What::Output, roots[i].first}) == 0) {
      program.addSource(
          SourceOf{SourceOf::What::Output, NoNode, roots[i].first, at(rootPositions[i])});
    }
  }
  for (const auto& leaf : stateLeaves) {
    if (lined.count({SourceOf::What::State, leaf.name}) == 0) {
      program.addSource(SourceOf{SourceOf::What::State, NoNode, leaf.name, at(leaf.position)});
    }
  }
  for (auto& line : lines) {
    program.addSource(std::move(line));
  }
  for (std::size_t i = 0; i < parsed.checks.size(); ++i) {
    program.addSource(SourceOf{SourceOf::What::Node,
                               checkRoots[i],
                               std::string(),
                               at(surface[parsed.checks[i].first].position)});
  }
}

} // namespace

namespace {

void compileSource(const std::string& source, const SderivOptions& options, Program& program) {
  std::vector<ModuleSource> sources{ModuleSource{options.file, source, 0}};
  try {
    compileModules(source, options, program, sources);
  } catch (const CoreError&) {
    throw;
  } catch (const SderivError& error) {
    // an error in a module it imports, at its line and column there
    const ModuleSource& module = moduleAt(sources, std::max(error.position(), 0));
    if (error.position() < 0 || module.base == 0) {
      throw;
    }
    throw CoreError(positionOf(module.text,
                               static_cast<std::size_t>(error.position() - module.base),
                               module.file),
                    error.what());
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

/// `compile`, with the byte offset of an error turned into its line and column in `source`.
template <typename F>
void positioned(const std::string& source, const std::string& file, F&& compile) {
  try {
    compile();
  } catch (const CoreError&) {
    throw;
  } catch (const SderivError& error) {
    if (error.position() < 0) {
      throw;
    }
    throw CoreError(positionOf(source, static_cast<std::size_t>(error.position()), file),
                    error.what());
  }
}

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
  if (isCoreText(source)) {
    return loadCore(source, options.file);
  }
  Program program;
  positioned(source, options.file, [&] { compileSource(source, options, program); });
  addCellChannels(program);
  validate(program);
  return program;
}

} // namespace seissol::expr
