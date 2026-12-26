// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
#ifndef SEISSOL_SRC_EXPR_PROOFS_H_
#define SEISSOL_SRC_EXPR_PROOFS_H_

// Proofs of the checks of a program (CheckSpec) on a domain: which of them hold at every point, so
// that a run need not test them.
//
// THE VERDICTS. A check is proven where the intervals of its condition (Bounds.h) say that it holds
// at every point of the domain, on every backend. It fails where there is a point of the domain at
// which it does not hold, computed as it is written, and at which no check before it is known to
// fail. And it is open otherwise: a run tests it as if there were no proofs. So what is valid does
// not depend on the proofs, only what a run has to test.
//
// IN CASES. An interval has the values of an operation for all values of its operands, also for
// those that do not occur together: of `vp * vp - 2 * vs * vs`, the smallest vp with the largest
// vs. What stays open for the whole domain is therefore tried in parts of it: at the constants
// that the program compares a value with, at the knots of its tables, between the groups of the
// mesh, and else at the middle of a value it uses more than once. A few points of a case come
// first: where one of them is open, no case that holds it can be proven.
//
// WHAT A PROOF MAY USE: that the checks before it hold at the point, in the order of the program,
// and that all checks held at the calls before (for the states). It may use neither the check
// itself nor those after it. A run tests in the same order and ends with the first that fails. What
// a check says of the inputs bounds them for all points together; one that says more, as
// `group == 1 or group == 2` does, is looked at again in every case and at every point.

#include "Expr/Bounds.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"

#include <cstddef>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

namespace seissol::expr {

enum class Verdict : std::uint8_t { Proven, Open, Fails };

/// What is known of a check on a domain.
struct Proof {
  Verdict verdict{Verdict::Open};
  /// Of a check that fails: a point where it does, the inputs its condition depends on and their
  /// values there. An input of which nothing is known is not among them: it fails for any value.
  std::vector<std::pair<std::string, double>> point;
  /// Of a check that fails: whether it does at every point that passes the checks before it.
  bool everywhere{false};
  /// Of a check that is open: what stands in the way of a proof, a clause as "`x - 15000` may be 0
  /// in `3000 / (x - 15000)`".
  std::string reason;
};

/// What is known of a program on a domain.
struct Proofs {
  /// per check of the program
  std::vector<Proof> checks;
  /// per output its values at the points that pass the checks (ProofOptions::outputCases)
  std::vector<Interval> outputs;
  /// per state its values at the start of any call
  std::vector<Interval> states;
  /// what it took, in operations on intervals
  std::size_t operations{0};

  [[nodiscard]] std::size_t count(Verdict verdict) const;
};

/// How much a proof may take, in operations on intervals (some tens of nanoseconds each).
struct ProofOptions {
  /// per check
  std::size_t checkBudget{1000000};
  /// for the values of the states
  std::size_t stateBudget{4000000};
  /// The cases in which the values of an output are told apart, for ends as they occur; 0 for those
  /// of the whole domain, which may be far wider.
  std::size_t outputCases{0};
};

/// The proofs of the checks of `program` on `domain`. They are the same wherever they are made of
/// the same: on every rank, for one.
[[nodiscard]] Proofs
    prove(const Program& program, const Domain& domain, const ProofOptions& options = {});

/// `program` without the checks that are proven.
[[nodiscard]] Program withoutProven(const Program& program, const Proofs& proofs);

/// The expression of `node` as the full language has it, for a message: what goes beyond `most`
/// characters is left out, as `...`.
[[nodiscard]] std::string
    expressionText(const Program& program, NodeId node, std::size_t most = 80);

/// `x = 15000, y = -2.5, group = 3`
[[nodiscard]] std::string pointText(const std::vector<std::pair<std::string, double>>& point);

/// `2 hold, 1 is open, 1 fails`: how many checks each verdict has, but for those of none.
[[nodiscard]] std::string verdictsText(std::size_t proven, std::size_t open, std::size_t fails);

} // namespace seissol::expr

#endif // SEISSOL_SRC_EXPR_PROOFS_H_
