// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_REWRITE_H_
#define SEISSOL_SRC_EXPR_REWRITE_H_

// Rewrites of a Program by its consumer.
//
// A model is written pointwise: it reads `v1`, `s_xx`, `x` or `t` as ordinary channels and knows
// nothing about basis functions. Which of those channels a consumer supplies as a column and which
// it obtains from the degrees of freedom of a cell is the consumer's decision, not the model's --
// so the same program runs against already projected columns (one buffer more) or against the
// modal coefficients themselves (fused, no buffer), and only the binding differs.

#include "Expr/Ir.h"
#include "Expr/Program.h"

#include <functional>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace seissol::expr {

/// Builds the replacement of a channel in the arena of the rewritten program.
using ChannelBuilder = std::function<NodeId(Arena& arena)>;

/// Replaces every read of an input channel named in `builders` by the node its builder makes in
/// the rewritten arena -- an expression over other channels, a contraction, a constant. The
/// replacement is not rewritten again, so a builder may read the channel it replaces.
///
/// State channels are never replaced, and a name the program does not read is not an error.
/// Inputs nothing reads any more are dropped from the signature -- with `keepInputs` only those it
/// replaces, the others keep their places --, and the channels the builders introduce are added to
/// it, in the order they are first created; the result is validated again.
///
/// Throws std::invalid_argument when the rewritten program does not validate.
void substituteChannels(Program& program,
                        const std::map<std::string, ChannelBuilder>& builders,
                        bool keepInputs = false);

/// `program` with the inputs whose values the run gives every script (ScriptSettings::runInputs)
/// read as those values: an input `g` is the gravitational acceleration of the parameter file, and
/// no input of the program any more. Its other inputs keep their places. What a consumer does with
/// every program it builds from a script, so that a script reads them as it reads any input.
void supplyRunInputs(Program& program);

/// Replaces every read of an input channel named in `blocks` by a contraction of the block mapped
/// to it against `matrix` (cf. Kind::Contract). A mapping, not a list: the assignment is by name.
///
/// A name the program does not read is not an error, and a channel that is not mapped stays an
/// ordinary column; state channels are never replaced. Inputs nothing reads any more are dropped
/// from the signature, which therefore changes along with the fingerprint, and the result is
/// validated again. The matrix and the blocks have to be declared in `program` beforehand
/// (Program::internMatrix, Program::internBlock).
///
/// Throws std::invalid_argument when the rewritten program does not validate, e.g. for a block
/// whose length does not match the columns of `matrix`.
void substituteByContraction(Program& program,
                             MatrixId matrix,
                             const std::map<std::string, BlockId>& blocks);

/// `root` with every read of a channel in `replacements` replaced by the node mapped to it, in the
/// same arena. A subtree that reads none of them stays the node it is, so a program that holds both
/// the original and the replaced expression computes the shared part once -- e.g. one instance of a
/// script per time, in which only what depends on `t` is computed for each. The replacements are
/// not rewritten again. `memo` keeps the rewritten nodes; one memo serves one set of replacements,
/// across any number of roots.
///
/// Throws std::invalid_argument for a node of a kind it does not rewrite (the derived-output
/// kinds, which only the derived-output lowering has).
NodeId replaceChannels(Arena& arena,
                       NodeId root,
                       const std::unordered_map<int, NodeId>& replacements,
                       std::unordered_map<NodeId, NodeId>& memo);

/// The outputs and the states of `second` added to those of `first`, as one program on one DAG:
/// a channel of the same name is one channel, so an input both read is read once, and an
/// expression both compute is computed once. The grids and the contractions of `second` are
/// declared in the result as well. It computes in F64 if either does.
///
/// Throws std::invalid_argument for an output or a state both have, for a state of one that the
/// other reads as an input, for an input both read with different types, and for different
/// intervals of their calls (Program::callInterval()), which one program cannot have.
[[nodiscard]] Program mergePrograms(const Program& first, const Program& second);

/// The nodes `roots` of `source`, built in `target`: a channel is the channel of the same name in
/// `target`, and a grid, matrix or block is declared in `target` where it is first used. A node of
/// `source` is one node of `target`, across all roots.
///
/// With `standsFor`, a node it maps to another one is that one.
///
/// Throws std::invalid_argument for a node of a kind it does not rebuild (those of a written-out
/// lookup).
[[nodiscard]] std::vector<NodeId> importNodes(Program& target,
                                              const Program& source,
                                              const std::vector<NodeId>& roots,
                                              const std::function<NodeId(NodeId)>& standsFor = {});

/// The contractions of `program` (Kind::Contract) that its outputs, states and checks read, by
/// NodeId in ascending order, and a name for each: `<matrix>.<block>`.
struct Contractions {
  std::vector<NodeId> nodes;
  std::vector<std::string> names;
};
[[nodiscard]] Contractions contractionsOf(const Program& program);

/// `program` with every contraction of `contractions` read as an input of its name, F64, after the
/// inputs of the program: the program as a record replays it, whose contractions it cannot form
/// (the core format has none), from their values at the points of its sample.
[[nodiscard]] Program contractionsAsInputs(const Program& program,
                                           const Contractions& contractions);

/// What restrictProgram leaves out of a program, by name.
struct Restriction {
  /// the outputs that are not wanted
  std::vector<std::string> unwanted;
  /// the outputs that read a channel that is not available, each with that channel
  std::vector<std::pair<std::string, std::string>> unavailable;
};

/// `program` reduced to what it computes where only some of its inputs are there, and only some of
/// its outputs are asked for: an output that `wanted` does not accept is left out, and so is one
/// that reads an input `available` does not accept -- directly, or through a state whose update
/// reads one. A state that no output kept reads is left out as well, and so are the inputs, grids
/// and contractions nothing kept reads. The outputs and states kept keep their order; there may be
/// none, in a program that computes nothing. `restriction`, if given, collects what was left out.
///
/// In a program with an interval of its calls (Program::callInterval()), an output also reads a
/// state where it reads its next value: until the next call, that is where its value is.
///
/// Throws std::invalid_argument if a result that computes something does not validate.
[[nodiscard]] Program restrictProgram(const Program& program,
                                      const std::function<bool(const std::string&)>& available,
                                      const std::function<bool(const std::string&)>& wanted,
                                      Restriction* restriction = nullptr);

/// What the state of `program` depends on: its states, in their order, with their initial values
/// and their updates, and the inputs (in their order), grids and contractions these read, and the
/// interval of its calls; no output and no check. Without state, a program that computes nothing.
[[nodiscard]] Program stateOf(const Program& program);

/// What `program` does at every step where its outputs wait for the write (outputsOfStates()): the
/// update of its states, as stateOf() has it, and all of its checks, with what they read. A part of
/// the program that its consumer calls, at the interval of the program: it has none itself.
[[nodiscard]] Program stepsOf(const Program& program);

/// The outputs of `program` computed from its states as a step leaves them -- the next value of
/// every state read as the state, which holds it after the step --, with its states, which it keeps
/// (each its own next value, which the lowering does not write back), and the inputs its outputs
/// read. With stepsOf(), the program in two kernels: stepsOf() after every time step, which has
/// tested the checks there, and this one when the outputs are written, which computes them as the
/// last step would have (to the bit, with the inputs of that step), and only then: a median over
/// the peaks along 180 angles once per write, not after every step, and a kernel for the steps
/// without the arrays it takes.
///
/// Empty for a program without state or output, and for one with an output that reads a state
/// other than through its next value (`peak + x`, of the previous value of `peak`), whose value
/// would differ after the step. As stepsOf(), without an interval of its calls.
[[nodiscard]] std::optional<Program> outputsOfStates(const Program& program);

/// `program` with outputs that keep the values of its last call until the next one: outputs of the
/// next values of its states, and otherwise only of inputs that `lasting` accepts, whose values are
/// the same in both calls, or in the program that computes the outputs later (outputsOfStates(),
/// which this one always has). Every other output -- one that reads an input of the call (`v1`), or
/// a state before it (the previous peak), or no state at all -- becomes a state of its own, `out.v`
/// of the output `v`, whose next value it is, after the states of the program. What a consumer does
/// that calls a program at an interval (Program::callInterval()) and writes its outputs in between.
///
/// The program itself where every output is one already.
[[nodiscard]] Program holdingOutputs(const Program& program,
                                     const std::function<bool(const std::string&)>& lasting);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_REWRITE_H_
