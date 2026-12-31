// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Expr/SderivSyntax.h"

#include "Common/Utf8.h"
#include "Expr/Core.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/SderivFrontend.h"
#include "Reader/Datafield/Grid.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::expr::sderiv {

// =============================================== catalogs (spec-defined) ====
const std::unordered_map<std::string, double> Constants = {{"pi", M_PI}};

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

const std::unordered_map<std::string, ValueType> Conversions = {
    {"f64", ValueType::F64}, {"f32", ValueType::F32}, {"real", ValueType::Real}};

bool isFunction(const std::string& name) {
  return Builtins.count(name) != 0 || Conversions.count(name) != 0;
}

const std::unordered_map<std::string, Fn> SwappedComparisons = {{"gt", Fn::Lt}, {"ge", Fn::Le}};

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
  Fold,
  Fixed,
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
// (Core.cpp).
const std::unordered_map<std::string, TokenKind> Keywords = {
    {"inf", TokenKind::Num},     {"nan", TokenKind::Num},       {"in", TokenKind::In},
    {"def", TokenKind::Def},     {"out", TokenKind::Out},       {"dataset", TokenKind::Dataset},
    {"state", TokenKind::State}, {"check", TokenKind::Check},   {"type", TokenKind::Type},
    {"for", TokenKind::For},     {"import", TokenKind::Import}, {"if", TokenKind::If},
    {"then", TokenKind::Then},   {"else", TokenKind::Else},     {"and", TokenKind::And},
    {"or", TokenKind::Or},       {"not", TokenKind::Not},       {"meta", TokenKind::Meta},
    {"next", TokenKind::Next},   {"fold", TokenKind::Fold},     {"fixed", TokenKind::Fixed}};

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
  case TokenKind::For:
    return "`for`";
  case TokenKind::Next:
    return "`next`";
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
      tokens.push_back(
          {.kind = TokenKind::Str, .value = std::move(value), .position = static_cast<int>(start)});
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
      tokens.push_back({.kind = TokenKind::Name,
                        .value = source.substr(begin, i - begin),
                        .position = static_cast<int>(start),
                        .escaped = true});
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
      tokens.push_back({.kind = TokenKind::Num,
                        .value = source.substr(start, i - start),
                        .position = static_cast<int>(start)});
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
      tokens.push_back({.kind = TokenKind::Num,
                        .value = source.substr(start, i - start),
                        .position = static_cast<int>(start)});
      continue;
    }
    if (c == '*' && i + 1 < n && source[i + 1] == '*') {
      tokens.push_back(
          {.kind = TokenKind::Pow, .value = "**", .position = static_cast<int>(start)});
      i += 2;
      continue;
    }
    // the arrow of a signature, `(number) -> number`
    if (c == '-' && i + 1 < n && source[i + 1] == '>') {
      tokens.push_back({.kind = TokenKind::Op, .value = "->", .position = static_cast<int>(start)});
      i += 2;
      continue;
    }
    // the comparisons: `<`, `<=`, `>`, `>=`, `==`, `!=`
    if (c == '<' || c == '>' || ((c == '=' || c == '!') && i + 1 < n && source[i + 1] == '=')) {
      const bool equal = i + 1 < n && source[i + 1] == '=';
      tokens.push_back({.kind = TokenKind::Op,
                        .value = source.substr(start, equal ? 2 : 1),
                        .position = static_cast<int>(start)});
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
      tokens.push_back({.kind = TokenKind::Op,
                        .value = std::string(1, static_cast<char>(c)),
                        .position = static_cast<int>(start)});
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
      tokens.push_back(
          {.kind = kind, .value = std::move(value), .position = static_cast<int>(start)});
      continue;
    }
    throw SderivError(
        "lex", "unexpected character '" + characterAt(source, i) + "'", static_cast<int>(i));
  }
  tokens.push_back({.kind = TokenKind::Eof, .value = "", .position = static_cast<int>(n)});
  return tokens;
}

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

  /// A parser of a module imported as `qualifier`, of definitions, types, datasets and imports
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
           peek().kind == TokenKind::Next || peek().kind == TokenKind::Meta || atEvery()) {
      if (!qualifier_.empty() && !atDefinition(peek().kind == TokenKind::Out ? 1 : 0) &&
          peek().kind != TokenKind::Type && peek().kind != TokenKind::Dataset &&
          peek().kind != TokenKind::Import) {
        failImported();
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
            if (peek().kind == TokenKind::Fixed) {
              throw SderivError("parse",
                                "the input `" + input.name +
                                    "` is a value of the point, and none that is fixed",
                                peek().position);
            }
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
        if (peek().kind != TokenKind::Name || peekAt(1).kind != TokenKind::Op ||
            peekAt(1).value != "=") {
          throw SderivError("parse",
                            "the next value of a state that the module declares names it, `next s "
                            "= e`; a state with its next value, `state s = c next e`, is an "
                            "expression, as in `def v = state s = c next e`",
                            peek().position);
        }
        const std::string name = eat(TokenKind::Name).value;
        eat(TokenKind::Op, "=");
        parsed.nexts.push_back(
            NamedValue{.name = name, .value = expression(), .position = position});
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
        parsed.checks.push_back(check());
        continue;
      }
      if (atEvery()) {
        // `every 0.1`: the interval of the calls of the program, for all of its outputs
        const int position = peek().position;
        if (parsed.every >= 0) {
          throw SderivError(
              "parse",
              "the module declares the interval of its calls twice; a program has one",
              position);
        }
        parsed.every = interval();
        continue;
      }
      if (peek().kind == TokenKind::State && !atDefinition()) {
        parsed.states.push_back(stateDeclaration());
        continue;
      }
      const bool exported = peek().kind == TokenKind::Out;
      if (exported) {
        eat(TokenKind::Out);
        // `out v = e`: the output v, which is no definition (`=` is no operator of an expression)
        if (peek().kind == TokenKind::Name && peekAt(1).kind == TokenKind::Op &&
            peekAt(1).value == "=") {
          parsed.outputOrder.emplace_back(OutputKind::Named, parsed.named.size());
          parsed.named.push_back(namedOutput());
          continue;
        }
        // `out v every h = e`; without a value, `out v` of a record v, and the declaration
        // `every h` after it
        if (peek().kind == TokenKind::Name && atEvery(1)) {
          const std::size_t start = index_;
          NamedValue output = namedOutput();
          if (output.value >= 0) {
            parsed.outputOrder.emplace_back(OutputKind::Named, parsed.named.size());
            parsed.named.push_back(std::move(output));
            continue;
          }
          index_ = start;
        }
        // `out e`: the fields of a record, each an output of its name
        if (!atDefinition()) {
          parsed.outputOrder.emplace_back(OutputKind::Spread, parsed.spreads.size());
          parsed.spreads.push_back(expression());
          continue;
        }
      }
      const SurfaceId id = definition(DefinitionOf::Module, exported);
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
                            : "a module that is imported declares definitions, types, datasets "
                              "and imports",
                        peek().position);
    }
    return parsed;
  }

  private:
  /// Fails for the declaration that stands here, which a module that is imported does not have:
  /// what it computes is what the importing one reads.
  [[noreturn]] void failImported() const {
    std::string why;
    if (peek().kind == TokenKind::In) {
      why = "; its inputs are the parameters of its functions, `def f(x) = ...`, and `out def f(x) "
            "= ...` those of an output";
    } else if (peek().kind == TokenKind::State) {
      why = "; a definition of it may keep one, `state def f(x) = state s = c next e`";
    } else if (peek().kind == TokenKind::Out) {
      why = " of an expression; an `out def` is a definition too";
    } else if (atEvery()) {
      why = "; a function of it that keeps a state may say which interval it is made for, `state "
            "def f(x, h : fixed) every h = ...`";
    }
    throw SderivError(
        "parse",
        "a module that is imported declares definitions, types, datasets and imports, and no `" +
            peek().value + "`" + why,
        peek().position);
  }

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
      declaration.entry.values.push_back(
          MetaValue{.text = next().value, .quoted = value.kind == TokenKind::Str});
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
    grid.module = arena_.module();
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
    std::tie(state.name, state.type) = stateName();
    eat(TokenKind::Op, "=");
    state.initial = expression();
    return state;
  }

  /// `s` or `f64 s`: the name of a state, and the type of its numbers.
  std::pair<std::string, ValueType> stateName() {
    const Token& first = eat(TokenKind::Name);
    if (peek().kind != TokenKind::Name) {
      return {first.value, ValueType::Real};
    }
    const auto type = Conversions.find(first.value);
    if (type == Conversions.end()) {
      throw SderivError("parse",
                        "`" + first.value +
                            "` is no type of a state; the types are f64, f32 and real",
                        first.position);
    }
    return {eat(TokenKind::Name).value, type->second};
  }

  /// Whether a definition stands `ahead` tokens after the next one, `def` or `state def`.
  [[nodiscard]] bool atDefinition(std::size_t ahead = 0) const {
    return peekAt(ahead).kind == TokenKind::Def ||
           (peekAt(ahead).kind == TokenKind::State && peekAt(ahead + 1).kind == TokenKind::Def);
  }

  /// Whether a block stands here: a definition or a check of one.
  [[nodiscard]] bool atBlock() const { return atDefinition() || peek().kind == TokenKind::Check; }

  /// Whether `every` stands `ahead` tokens after the next one, where it is a word of the language:
  /// where a declaration starts, and in the head of an output or a function. It is no reserved
  /// word, and a name everywhere else.
  [[nodiscard]] bool atEvery(std::size_t ahead = 0) const {
    const Token& token = peekAt(ahead);
    return token.kind == TokenKind::Name && token.value == "every" && !token.escaped;
  }

  /// `every h`: the interval h.
  SurfaceId interval() {
    eat(TokenKind::Name, "every");
    return expression();
  }

  /// `v = e` or `v every h = e`, after `out`: the output v; without a value where none follows the
  /// interval.
  NamedValue namedOutput() {
    const Token& name = eat(TokenKind::Name);
    NamedValue output{.name = name.value, .value = -1, .position = name.position, .every = -1};
    if (atEvery()) {
      output.every = interval();
      if (peek().kind != TokenKind::Op || !valueIs("=")) {
        return output;
      }
    }
    eat(TokenKind::Op, "=");
    output.value = expression();
    return output;
  }

  /// What a definition is one of: the module, or a block, which alone reads it.
  enum class DefinitionOf : std::uint8_t { Module, Block };

  /// The definition that stands here; `exported`, one after `out`.
  SurfaceId definition(DefinitionOf of, bool exported = false) {
    const int position = peek().position;
    SurfaceNode node;
    node.kind = SurfaceKind::Def;
    node.position = position;
    if (peek().kind == TokenKind::State) {
      eat(TokenKind::State);
      node.stateful = true;
    }
    eat(TokenKind::Def);
    const std::string name = eat(TokenKind::Name).value;
    node.text = of == DefinitionOf::Block ? name : qualified(name);
    if (valueIs("(")) {
      eat(TokenKind::Op, "(");
      // a parameter, and what it is: `p : velocities`, `n : fixed`, `f : (number) -> number`
      const auto parameter = [&]() {
        const Token& parameterName = eat(TokenKind::Name);
        if (std::find(node.params.begin(), node.params.end(), parameterName.value) !=
            node.params.end()) {
          throw SderivError("parse",
                            "the definition `" + name + "` has the parameter `" +
                                parameterName.value + "` twice",
                            parameterName.position);
        }
        node.params.push_back(parameterName.value);
        node.paramTypes.push_back(NoType);
        if (peek().kind == TokenKind::Op && valueIs(":")) {
          eat(TokenKind::Op, ":");
          node.paramTypes.back() = atSignature() ? signature() : level();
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
    if (node.stateful && node.params.empty()) {
      throw SderivError("parse",
                        "the definition `" + name +
                            "` has no parameters, so it is one value with the states in it, and "
                            "`state def` is for the functions that keep one per call",
                        position);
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
      node.type = level();
    }
    // the interval of its calls: `out state def f(u) every 0.1 = ...`
    if (atEvery()) {
      if (!exported && !node.stateful) {
        throw SderivError("parse",
                          "`every` in the head of an output, `out def " + name +
                              "`, is the interval at which the program is called, and in that of "
                              "a function that keeps a state, `state def`, the one it is made "
                              "for; `" +
                              name + "` is neither",
                          peek().position);
      }
      node.every = interval();
    }
    eat(TokenKind::Op, "=");
    node.a = expression();
    return arena_.add(std::move(node));
  }

  /// What a parameter or a value is: a type, `fixed`, a value known when the program is loaded, or
  /// both, `fixed number[3]`.
  TypeId level() {
    if (peek().kind != TokenKind::Fixed) {
      return typeExpression();
    }
    TypeExpression type;
    type.kind = TypeExpression::Kind::Fixed;
    type.position = peek().position;
    eat(TokenKind::Fixed);
    if (peek().kind == TokenKind::Name || (peek().kind == TokenKind::Op && valueIs("{"))) {
      type.items.push_back(typeExpression());
    }
    return arena_.addType(std::move(type));
  }

  [[nodiscard]] bool atSignature() const { return peek().kind == TokenKind::Op && valueIs("("); }

  /// `(number[n], number) -> number[n]`: the signature of a parameter that takes a function, of
  /// values, one at least, and of a value.
  TypeId signature() {
    TypeExpression type;
    type.kind = TypeExpression::Kind::Function;
    type.position = peek().position;
    eat(TokenKind::Op, "(");
    if (peek().kind == TokenKind::Op && valueIs(")")) {
      throw SderivError("parse",
                        "a function takes an argument at least, `(number) -> number`; without one, "
                        "it is a value",
                        peek().position);
    }
    type.items.push_back(level());
    while (valueIs(",")) {
      eat(TokenKind::Op, ",");
      type.items.push_back(level());
    }
    eat(TokenKind::Op, ")");
    eat(TokenKind::Op, "->");
    type.items.push_back(level());
    return arena_.addType(std::move(type));
  }

  /// A type: `number`, the name of a type, a record of fields `{rho, mu : number, v : vector}`,
  /// each followed by the lengths of the arrays of it, the outermost first: `number[3][n]`.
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
      if (name.kind == TokenKind::Fixed) {
        throw SderivError("parse",
                          "`fixed` says what a parameter or a value is as a whole, before its "
                          "type, and is no part of a type",
                          name.position);
      }
      if (atSignature()) {
        throw SderivError("parse",
                          "a signature, as `(number) -> number`, says what a parameter of a "
                          "definition takes that is a function, and is no type of a value; a "
                          "function that takes one is no argument",
                          name.position);
      }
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
    // arrays of it, the first length the outermost: numbers, or expressions the program fixes
    std::vector<SurfaceId> lengths;
    while (peek().kind == TokenKind::Op && valueIs("[")) {
      eat(TokenKind::Op, "[");
      const Token& first = peek();
      const SurfaceId length = expression();
      if (arena_[length].kind == SurfaceKind::Num &&
          (first.value.find_first_not_of("0123456789") != std::string::npos ||
           first.value.size() > 6 || std::stoul(first.value) == 0)) {
        throw SderivError("parse",
                          "the length of an array is a whole number from 1, not " + first.value,
                          first.position);
      }
      eat(TokenKind::Op, "]");
      lengths.push_back(length);
    }
    for (auto length = lengths.rbegin(); length != lengths.rend(); ++length) {
      TypeExpression array;
      array.kind = TypeExpression::Kind::Array;
      array.length = *length;
      array.items = {id};
      array.position = arena_[*length].position;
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
  /// and checks of it, `check a > 0, "message"`, and after `in` its value.
  SurfaceId block() {
    SurfaceNode node;
    node.kind = SurfaceKind::Block;
    node.position = peek().position;
    std::set<std::string> names;
    std::vector<SurfaceId> conditions;
    while (atBlock()) {
      if (peek().kind == TokenKind::Check) {
        auto [condition, message] = check();
        conditions.push_back(condition);
        node.params.push_back(std::move(message));
        continue;
      }
      const SurfaceId id = definition(DefinitionOf::Block);
      if (!names.insert(arena_[id].text).second) {
        throw SderivError(
            "parse", "duplicate definition `" + arena_[id].text + "`", arena_[id].position);
      }
      node.args.push_back(id);
    }
    if (peek().kind != TokenKind::In) {
      throw SderivError("parse",
                        std::string("after the ") + (names.empty() ? "checks" : "definitions") +
                            " of an expression, `in` and its value are expected, not " +
                            (peek().kind == TokenKind::Eof ? "the end" : "'" + peek().value + "'") +
                            (peek().kind == TokenKind::State
                                 ? "; a state is an expression, as in `def v = state s = c next e`"
                                 : ""),
                        peek().position);
    }
    eat(TokenKind::In);
    node.a = expression();
    node.args.insert(node.args.end(), conditions.begin(), conditions.end());
    return arena_.add(std::move(node));
  }

  /// `check c, "message"`: the condition and the message.
  std::pair<SurfaceId, std::string> check() {
    eat(TokenKind::Check);
    const SurfaceId condition = expression();
    eat(TokenKind::Op, ",");
    return {condition, eat(TokenKind::Str).value};
  }

  SurfaceId expression() {
    const Nesting nesting(*this);
    if (atBlock()) {
      return block();
    }
    if (peek().kind == TokenKind::State) {
      return state();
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
    if (peek().kind == TokenKind::Fold) {
      return fold();
    }
    const SurfaceId value = disjunction();
    // `e : elastic`: e as a value of the type, its fields those of the type; `e : fixed`
    if (peek().kind == TokenKind::Op && valueIs(":")) {
      SurfaceNode node;
      node.kind = SurfaceKind::Ascription;
      node.position = peek().position;
      eat(TokenKind::Op, ":");
      node.a = value;
      node.type = level();
      return arena_.add(std::move(node));
    }
    return value;
  }

  /// `state s = c next e`: s is the value of the call before, c in the first, and e the new value,
  /// which is that of the expression, as far as one goes. `state f64 s = c next e` keeps numbers of
  /// that type.
  SurfaceId state() {
    SurfaceNode node;
    node.kind = SurfaceKind::State;
    node.position = peek().position;
    eat(TokenKind::State);
    std::tie(node.text, node.precision) = stateName();
    eat(TokenKind::Op, "=");
    node.a = expression();
    eat(TokenKind::Next);
    node.args.push_back(expression());
    if (peek().kind == TokenKind::Op && valueIs("=")) {
      throw SderivError("parse",
                        "the next value of the state `" + node.text +
                            "` follows `next`, without its name: `state " + node.text +
                            " = c next e`",
                        peek().position);
    }
    return arena_.add(std::move(node));
  }

  /// `fold s = c for k in range(n) next e`: s is c at first, and e after every iteration; the value
  /// is the last e, as far as an expression goes.
  SurfaceId fold() {
    SurfaceNode node;
    node.kind = SurfaceKind::Fold;
    node.position = peek().position;
    const Token& word = eat(TokenKind::Fold);
    if (peek().kind != TokenKind::Name) {
      throw SderivError("parse",
                        "a loop is `fold s = c for k in range(n) next e`, and `" + peek().value +
                            "` is no name" + reservedNote(word),
                        peek().position);
    }
    node.text = next().value;
    eat(TokenKind::Op, "=");
    node.a = expression();
    eat(TokenKind::For);
    const Token& index = eat(TokenKind::Name);
    if (index.value == node.text) {
      throw SderivError("parse",
                        "the loop has `" + index.value + "` as its value and as its index",
                        index.position);
    }
    node.params.push_back(index.value);
    eat(TokenKind::In);
    node.b = expression();
    eat(TokenKind::Next);
    node.args.push_back(expression());
    return arena_.add(std::move(node));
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
      // `m.rho(x, y, z)`, a sample of the component rho of the dataset m, or `lib.m.rho(x, y, z)`,
      // of one of a module: a call of `m.rho`, a name no declaration can have; without the call,
      // `p.rho` is the field of a record (postfix())
      const auto isAt = [&](std::size_t ahead, const char* value) {
        return peekAt(ahead).kind == TokenKind::Op && peekAt(ahead).value == value;
      };
      std::size_t parts = 0;
      while (isAt(2 * parts, ".") && peekAt(2 * parts + 1).kind == TokenKind::Name) {
        ++parts;
      }
      for (; isAt(2 * parts, "(") && parts > 0; --parts) {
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
          argument(node);
          while (valueIs(",")) {
            eat(TokenKind::Op, ",");
            argument(node);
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
    // what goes as far as an expression does, after an operator, say
    if (atBlock() || token.kind == TokenKind::State || token.kind == TokenKind::If ||
        token.kind == TokenKind::Fold) {
      throw SderivError("parse",
                        "an expression of `" + token.value + "` stands in parentheses here, `(" +
                            token.value + " ...)`, as it goes as far as an expression does",
                        token.position);
    }
    throw SderivError(
        "parse", "unexpected '" + token.value + "'" + reservedNote(token), token.position);
  }

  /// An argument of the Call `node`: by position, or, after those, by the name of its parameter,
  /// `n = 210`.
  void argument(SurfaceNode& node) {
    // `=` is no operator of an expression, so a name before it is one of a parameter
    if (peek().kind == TokenKind::Name && peekAt(1).kind == TokenKind::Op &&
        peekAt(1).value == "=") {
      const Token& name = next();
      if (std::find(node.params.begin(), node.params.end(), name.value) != node.params.end()) {
        throw SderivError("parse",
                          "the parameter `" + name.value + "` of `" + node.text +
                              "` is given twice",
                          name.position);
      }
      node.params.push_back(name.value);
      eat(TokenKind::Op, "=");
    } else if (!node.params.empty()) {
      throw SderivError(
          "parse", "the arguments by position come before those by name", peek().position);
    }
    node.args.push_back(expression());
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

} // namespace

ParsedProgram parseModule(const std::string& text,
                          int base,
                          SurfaceArena& arena,
                          const std::string& qualifier) {
  std::vector<Token> tokens;
  try {
    tokens = tokenize(text);
  } catch (const SderivError& error) {
    throw SderivError("lex", std::string(error.what()).substr(5), error.position() + base);
  }
  for (auto& token : tokens) {
    token.position += base;
  }
  return Parser(tokens, arena, qualifier).program();
}

} // namespace seissol::expr::sderiv
