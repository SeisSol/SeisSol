// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_SDERIVFRONTEND_H_
#define SEISSOL_SRC_EXPR_SDERIVFRONTEND_H_

// The full language of sderiv, translated into a program (Program.h), as Lua models are
// (Reader/Scripting/LuaFrontend.h): every backend, the binding layer and the kernel cache are
// shared.
//
// WHY A LANGUAGE OF ITS OWN. It has no statements, and that is the feature: an `if` is an
// expression of both its branches and a loop its unrolling, there are no side effects and no order
// of execution, and what a module computes at a point does not depend on what is computed at
// another one. What is left is a grammar and a set of name checks. For a new model this is the
// language to reach for; Lua stays for the models that exist in it.
//
// `select`, `lt`, `le`, `eq`, `land`, `lor`, `lnot` are ordinary builtins spelled
// exactly as on the Lua side, so a model can be transliterated between the two
// without renaming.
//
// GRAMMAR (deltas against the derived-output frontend marked +):
//
//   + program    := { metadecl } { inputdecl | definition | spread | named | typedecl |
//                     importdecl | datasetdecl | statedecl | nextdecl | check | interval } EOF
//   + inputdecl  := 'in' NAME [ ':' type ] { ',' NAME [ ':' type ] }
//   + importdecl := 'import' NAME [ 'as' NAME ] | 'import' STR 'as' NAME
//   + definition := [ 'out' ] 'def' NAME [ ':' level ] [ interval ] '=' expr
//                 | [ 'out' ] [ 'state' ] 'def' NAME '(' param { ',' param } ')' [ ':' level ]
//                   [ interval ] '=' expr    // the interval after 'out' or 'state' only
//   + param      := NAME [ ':' ( level | signature ) ]
//   + level      := 'fixed' [ type ] | type     // `n : fixed`, a value the program fixes
//   + signature  := '(' level { ',' level } ')' '->' level    // of a parameter that is a function
//   + spread     := 'out' expr          // the fields of a record, an output each
//   + typedecl   := 'type' NAME '=' type
//   + type       := ( 'number' | NAME | '{' NAME [ ':' type ] { ',' NAME [ ':' type ] } '}' )
//                   { '[' expr ']' }    // number[3][n]: 3 arrays of n numbers, which are fixed
//   + datasetdecl := 'dataset' NAME '(' attribute { ',' attribute } ')'
//   + attribute  := NAME '=' ( STR | NUM | '(' value { ',' value } ')' )
//                    // those of the core format; an ASAGI file's variable and the boundary have
//                    // defaults ("z", "clamp")
//   + statedecl  := 'state' [ TYPE ] NAME '=' expr    // the first value, which is fixed
//   + check      := 'check' expr ',' STR    // a condition every point meets (Program::checks())
//   + nextdecl   := 'next' NAME '=' expr     // the next value of a state
//   + named      := 'out' NAME [ interval ] '=' expr    // an output, which is no definition
//   + interval   := 'every' expr         // of the calls (Program::callInterval()), fixed
//   + metadecl   := 'meta' NAME '=' ( STR | WHOLE ) { ',' ( STR | WHOLE ) }
//   + comment    := '#' { any } NEWLINE
//
//   + expr       := block | 'if' expr 'then' expr 'else' expr | fold | state | or [ ':' level ]
//   + block      := ( definition | check ) { definition | check } 'in' expr
//                    // no definition with 'out'
//   + fold       := 'fold' NAME '=' expr 'for' NAME 'in' expr 'next' expr
//   + state      := 'state' [ TYPE ] NAME '=' expr 'next' expr
//   + or         := and { 'or' and }
//   + and        := not { 'and' not }
//   + not        := 'not' not | comparison
//   + comparison := add [ ( '<' | '<=' | '>' | '>=' | '==' | '!=' ) add ]
//     add        := mul { ('+'|'-') mul }
//     mul        := unary { ('*'|'/'|'@') unary }
//     unary      := '-' unary | power
//     power      := postfix [ '**' unary ]           // right-associative
//   + postfix    := primary { '.' NAME | '[' expr ']' }
//     primary    := NUM | NAME [ '(' args ')' ] | NAME '.' NAME '(' args ')' | '(' expr ')'
//                 | '{' NAME '=' expr { ',' NAME '=' expr } '}' | '[' expr { ',' expr } ']'
//                 | '[' expr 'for' NAME 'in' expr ']'
//   + args       := arg { ',' arg }
//   + arg        := [ NAME '=' ] expr    // by position, and after those by a parameter's name
//
// The declarations stand in any order, but for the meta lines, which come first.
//
// INPUTS are declared: `in x, y, t` names what the module reads of the point, and `in material :
// elastic` a record of numbers, whose fields are inputs of their names -- the names the consumer
// supplies the parameters of its material by. The inputs of the program are those, in their order,
// whether anything reads them or not. A name that is nothing is an error, which says every name the
// module does not declare; it is one in every definition, also in those nothing reads and in the
// modules it imports. So a name misspelt is found where it is written, and not as an input the
// consumer does not know. Or they are the parameters of the outputs, `out def f(x, y) = ...`.
//
// RECORDS AND ARRAYS. A value is a number, a record of named values ({rho = 2600, mu = 1e10}),
// or an array of values ([x, y, z]); a matrix is an array of arrays. `p.rho` is a field, `a[0]` an
// element, its index a whole number the program fixes. They exist only here: the program has
// their numbers, each its own, so the core format and the backends see numbers only. Operators,
// the builtins and the conversions take them leaf by leaf: a number with every number of a
// record or an array, records of the same fields field by field (by name, in the order of the
// first), arrays of one length element by element -- so select(c, deep, shallow) of two records
// of a material selects every parameter, and a definition with parameters takes any of them, as
// its body is substituted at the call. `m(x, y, z)` samples every component of the dataset m, a
// record of their names. `out e` gives the fields of the record e as outputs of their names. The
// intrinsics of arrays (Intrinsics): sum, min and max of one array; dot, norm and cross of
// vectors; matmul of matrices and vectors, transpose, trace and det (to 3 by 3) of matrices;
// eye(n), len(a) and range(n); `a @ b` is matmul(a, b), and [f(v) for v in a] an element per
// element of the array a. A definition may take the name of an intrinsic, which it hides. A state
// may be an array or a record: a state of the program per number, `s[0]`, `s.v`.
//
// BLOCKS. `def a = 1 def f(v) = a * v in f(2)` is an expression with definitions of its own, values
// and functions, which it alone reads; one `in` ends them, before its value. The rules are those
// of the module: they stand in any order, each name once, and none reads itself, directly or
// through others. A name of a block comes before one from outside, also within the definitions of
// the block: `def x = x + 1` reads itself. What nothing reads is not evaluated, but its names are
// checked. After `out`, `def` declares an output; so a block whose record gives the outputs stands
// in parentheses, `out (def a = x in {u = a, v = 2 * a})`.
//
// CHECKS. `check c, "message"` is a condition that every point meets, a NaN included
// (Program::checks()). Among the definitions of a block, `def root(v) = check v >= 0, "no root" in
// sqrt(v)`, it is one of the value of the block, so that a function says what it is defined for. It
// counts where that value is used, as the check of a sample does beyond the volume of a dataset
// (Branches.h): where the point takes the branch of an `if` that has it, and nowhere if nothing
// reads it. A condition that the program fixes, `check n > 1, "two values at least"`, is decided
// when it is loaded: one that holds is no part of the program, and one that does not is an error,
// of the call whose arguments do not meet it. The value under a check of the point is none that
// the program fixes. The message of a point that does not meet one names where the check stands,
// and the calls of the module that lead there.
//
// FIXED VALUES are known when the program is loaded. The form of a program depends on them, so an
// index, a length, the n of range(n) and of eye(n) and the initial value of a state have to be.
// Fixed are numbers, lengths, the elements of range(n), and what the exact and the IEEE operations,
// the comparisons, `and`, `or`, `not` and `if` make of them, computed in binary64. `exp`, `sin` and
// the other elementary functions are not among these, since their last bits depend on the math
// library, and the conversions are not. An `if` whose condition is a fixed number is its branch,
// and the other is no part of the program: `if k == 0 then x else w[k - 1]` is valid at k = 0. The
// second operand of `and` and `or` is none either, where the first decides. What is wrong with the
// value of a definition is an error where that is read, so the definition may stand before the
// `if`. The names are checked in all of them. `n : fixed` says that an argument has to be fixed,
// and makes one of the point an error of the call; without it, a parameter is as fixed as its
// argument.
//
// LOOPS. `fold s = c for k in range(n) next e` has the last e as its value, where s is c at first,
// and then the e of the iteration before. It runs over an array, as a comprehension, and is its
// unrolling: the iterations are operations of the program each. s has the form of c in all of them,
// but a number of c stands for every number of e at its place: a fold from 0 sums arrays, too. A
// stop is an `if` in e that keeps s.
//
// THE SIZE of a program has no limit, although loops and calls multiply it, as one would refuse on
// one machine what another computes. A program of unusually many operations (sizeWarning()) is
// reported to the consumer (SderivOptions::warn), with the call or the loop that most are of.
//
// FUNCTIONS AS ARGUMENTS. `def heun(f : (number[n], number) -> number[n], x : number[n], u, h)`
// takes a function of the signature of f, which its body calls as any other: `heun(rhs, x, u, dt)`.
// The argument is the name of a function: of a definition with parameters of a module or a block,
// of a function of the language (`max`), of a dataset (`m`, `m.rho`), so that a velocity model may
// be a grid or a formula, or of a parameter that takes one. All of it is static, the body being
// substituted: functions are no values, so no record, array or `if` has one, and one that takes a
// function is no argument. The signature is checked at every call of f, so that a function that
// does not fit is an error where it is given and not in the body of a library. The functions given
// are pure. A `state def` is an error: a scheme that calls its argument twice would keep two
// states, which nothing at the call shows. The function gets the first value and the step instead.
//
// TYPES. `type elastic = {rho, mu, lambda}` names the form of a value, structurally: a record of
// those fields (a field without a type is a number), `number[3]` an array of 3 numbers. The
// materials of SeisSol are types of their parameters (registerRecordType()). `e : t` is e as a
// value of t: checked, and of the fields of t, in its order -- a record may have more, which it
// leaves out. An input, a definition, its parameters and an output (`out e : elastic`) may give a
// type. None of it reaches the program: types are checked and resolved here.
//
// A length may be any fixed expression, of the other parameters, too: `def f(w : number[n], n :
// fixed)`. A name alone that is nothing else where the definition stands is bound by the
// arguments, `def mean(w : number[n]) = sum(w) / n`: the length of the first that has it, which
// all others then have. Where it stands in a signature only, every call of that function binds it.
//
// IMPORT. `import stress` imports a module of the library (SderivLibrary.h), `import "lib.sderiv"
// as lib` a file, relative to the importing one; its definitions, types and datasets are read
// qualified, `stress.andersonian(...)`, `lib.v`, `stress.normalized`, `lib.m.rho(x, y, z)`. A
// module imported declares definitions, types, datasets and imports only, and a definition of it
// reads its parameters, the definitions and datasets of its module, the modules it imports and
// constants -- no input, and no state but its own. The path of a dataset is relative to the module
// that declares it. In the program it has its qualified name, and is a part of it only if what is
// evaluated samples it, whereas those of the module compiled all are, as in the core format.
// One whose outputs are functions, `out def f(x) = ...`, is a module of definitions, too, so it may
// be a model by itself or be imported by another one; its mark `out` counts for nothing there.
// Every module is loaded once; an error in one names its file, line and column, and, where it is
// one of the evaluation, the call of the module compiled that leads there.
//
// `out` IS A MODIFIER ON def, not a sibling keyword, and the grammar says so
// with one production rather than two that happen to look alike. An exported
// definition binds exactly like an ordinary one -- same symbol table, same
// visibility, same reuse -- so a later output can read an earlier one by name:
//
//     def vs     = m.vs(x, y, z)          # internal
//     out def rho    = m.rho(x, y, z)
//     out def mu     = rho * vs * vs      # reads the output above
//
// The alternative -- a separate `export rho, mu` list -- was rejected because it
// is a hand-maintained parallel list to the definitions, which is the same
// defect class as Lua's M.output_parameters against the actual return values.
// A marker on the definition cannot drift.
//
// A number is an output of the name of the definition, and a record an output per
// field, of its name.
//
// A FUNCTION AS AN OUTPUT, `out def f(x, m : elastic) = e`, takes the inputs of the module as its
// parameters: it is short for `in x, m : elastic`, `def f(x, m : elastic) = e` and the output of
// f(x, m). There are no other inputs, so the module has no `in`, and what a definition reads of the
// point it is given: the module says at one place what depends on what. Several of them are one
// program, and share the inputs of a name. A parameter may have the name of an output, `out def
// ghost(v1, s_xy) = {v1 = -v1, s_xy = s_xy}`. One that keeps a state is an `out state def`.
//
// STATE is a value per point that survives from one call to the next (Program::state()).
// `state s = c next e` is an expression of one: in e, and there only, s is the value of the
// previous call, c in the first; e is what the state keeps, and the value of the expression. A
// maximum over time, written with every call, where the consumer reads it at its own cadence, and
// one that restarts whenever a window counter advances:
//
//     out pgv = state s = 0 next max(s, sqrt(v1*v1 + v2*v2 + v3*v3))
//     out peak = (state s = {window = -1, v = 0}
//                 next {window = window, v = if s.window < window then v else max(s.v, v)}).v
//
// c is fixed, and as in a loop, a number of it stands for every number of e at its place. The value
// of the previous call is a part of the value where it is wanted: `{now = x, before = s.now}`.
//
// A definition with parameters whose value has a state is a `state def`. Every call keeps a state
// of its own, as the operations of the call are its own as well. The mark is checked in both
// directions, in every definition: that a function keeps a state is a part of what it is, unlike
// the length of its body. A definition without parameters is one value, with one state however many
// read it, and has no mark. A state is updated in every call at every point, so one in a branch
// that depends on the point, of an `if` or behind `and` or `or`, is an error; its value may be read
// there.
//
// THE NAMES OF STATES are what is on the way to them: the output or the definition, the functions
// and the definitions of blocks, the fields and elements, and the state, `pgv.largest.s`,
// `w.window.w[0]`. A second state of a name, from a second call of the function in one definition,
// is `pgv.largest~2.s`; what holds no state is not counted. So a definition of its own gives a
// state a name that lasts while the script changes. A state nothing reads, number by number, is no
// part of the program.
//
// The module declares one for all of it as the core format does, `state NAME = initial` and
// `next NAME = e`. Every reference to NAME, also the one in e, reads the value of the previous
// call, so these states update as one parallel assignment. They come first, and stay if nothing
// reads them:
//
//     state pgv = 0.0
//     def now = max(pgv, sqrt(v1*v1 + v2*v2 + v3*v3))
//     next pgv = now
//     out pgv = now
//
// THE INTERVAL OF THE CALLS. The consumer chooses when a program is called, unless the program says
// so: `out state def f(v) every 0.1 = e` is called at 0, 0.1, 0.2 and so on in the time `t`, and at
// no other time (Program::callInterval()). It is one of the program, a fixed and positive number.
// So every output gives the same one in its head, or `every 0.1`, a declaration of the module,
// gives it for all of them. In the head of a function that keeps a state, it is what the function
// asks for: `state def zerophase(u, fc, h : fixed, n : fixed) every h` is right for calls that are
// h apart. If the program has a state of a call of it, another interval is an error of the call,
// and so is none. A module imported has no interval: `every` in the head of a `state def` asks for
// one there as well, and in that of an output without a state, it counts for nothing, as its `out`.
// `every` is no reserved word: it is one where a declaration starts and in these heads, and a name
// elsewhere.
//
// A NAME IS OF ONE THING in a module: an input, a state, a definition, a dataset or an imported
// module. The outputs have names of their own: `out v1 = e` makes no definition, so it may have
// the name of an input, which every expression reads. So a module may map a state onto the next one
// name by name, the inner state of a boundary onto its ghost state, say, as one parallel
// assignment:
//
//     in v1, s_xy
//     out v1 = -v1
//     out s_xy = s_xy + 0.1 * v1      # v1 is the input here too
//
// A definition that reads itself, directly or through others, is an error.
//
// EVERY CORE FILE IS A MODULE TOO (Core.h): without its header, it reads here as the same program.
// So this language has the declarations of the core format -- `in`, `next`, `out v = e`, `meta`
// and names in backquotes, which are never keywords -- and the same reserved words. What a module
// declares comes before
// what the language has: an input or a definition `pi` is read where its name is, not the
// constant; a definition without parameters is read where its name is, and a call of its name is
// the function of that name -- `def max = x` and `max(max, 2)`, as the core format, whose names of
// operations are no reserved words, has them. A definition with parameters may not take the name of
// a constant or a function. `out v = e` makes no definition: a later `v` reads what a name reads.
// A `meta line` takes the place of the position in the module of what it names, and the other meta
// lines record the provenance, which is checked as that of a core file.
//
// `g` IS AN INPUT, not a constant: the gravitational acceleration varies with the parameter file
// (scaled units, say). SeisSol gives it to every script that declares it (supplyRunInputs()).
//
// STRINGS stand in the declarations of datasets, meta lines and imports and as the messages of
// checks only: one in an expression is an error that says so. So `asagi`, `linear` and the names of
// the components are no reserved words.
//
// A DATASET COMPONENT IS SAMPLED AS A CALL. `dataset m (kind = "asagi", path = "model.nc",
// components = ("rho", "vp", "vs"), interpolation = "linear")` makes m.rho, m.vp and m.vs callable
// with one to six coordinates, each call one Kind::Lookup, as in the core format. There is
// deliberately no `sample(field, ...)` special form: a special form would not compose, whereas a
// plain call does -- a function takes `m.rho`, or `m`, for a parameter, as any other function. A
// dotted name is no name a declaration can have, so a component collides with nothing; the dataset
// itself shares the namespace of the definitions.

#include "Expr/Program.h"

#include <functional>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

// Carries a byte offset into the source so the caller can point at the right
// place in a parameter file rather than saying "syntax error".
class SderivError : public std::runtime_error {
  public:
  /// The call of a function in the module, whose evaluation has the error: in the function, or in
  /// one that it calls, which may be of another module. None without a position.
  struct Call {
    std::string function;
    int position{-1};
  };

  SderivError(const std::string& stage, const std::string& what, int position)
      : SderivError(stage, what, position, Call{}) {}
  SderivError(const std::string& stage, const std::string& what, int position, Call call)
      : std::runtime_error(stage + ": " + what), position_(position), call_(std::move(call)) {}
  [[nodiscard]] int position() const { return position_; }
  [[nodiscard]] const Call& call() const { return call_; }

  private:
  int position_;
  Call call_;
};

/// The program of the module `source`, whose file may be a `.sderiv` file. Throws SderivError on
/// any lexing, parsing, name-resolution or dataset-check failure. Unlike the Lua path there is no
/// fallback to fall back TO, so a failure here is a hard configuration error and the caller should
/// logError.
[[nodiscard]] Program compileSderivModule(const std::string& source);

/// What a consumer tells the compiler of a module beyond its source.
struct SderivOptions {
  /// The file the source comes from, if any: a source in the core format (Core.h) names it in its
  /// errors, and its relative dataset paths are relative to its directory.
  std::string file;
  /// What receives a warning, about a program that is unusually large (sizeWarning()): a sentence
  /// on the program, `it has 23456 operations, ...`, which also says of which call or loop most of
  /// them are. Nothing, if it is empty.
  std::function<void(const std::string&)> warn;
};

/// Registers the record type `name` of the fields `fields`, numbers, in their order: a type every
/// module of the full language knows by its name, as SeisSol registers its materials
/// (model::registerScriptTypes()). A module may not declare a type of the name of one.
void registerRecordType(const std::string& name, const std::vector<std::string>& fields);

/// The record types registered so far, by name.
[[nodiscard]] std::map<std::string, std::vector<std::string>> recordTypes();

/// The same, with `options`. A source that starts with the header `#!sderiv` is in the core format
/// (Core.h).
[[nodiscard]] Program compileSderivModule(const std::string& source, const SderivOptions& options);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_SDERIVFRONTEND_H_
