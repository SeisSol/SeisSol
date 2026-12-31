// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Physics/ScriptDomain.h"

#include "Common/ConfigRegistry.h"
#include "Common/Constants.h"
#include "Expr/Bounds.h"
#include "Expr/Interval.h"
#include "Expr/Program.h"
#include "Expr/Proofs.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <utils/logger.h>
#include <vector>

namespace seissol::physics {

namespace {

/// How far a point of a cell may be computed beyond the box of the vertices, by the size of their
/// coordinates: in binary32, it is off by some 1e-7 of them.
constexpr double CoordinateMargin = 1e-5;

/// The same for a time: it is the sum of the time steps, of which there are fewer than 1e9.
constexpr double TimeMargin = 1e-6;

/// Far below a second for a script: every run takes it, on every rank.
constexpr std::size_t CheckBudget = 100000;
constexpr std::size_t StateBudget = 1000000;

} // namespace

void ScriptDomain::setBox(const Point& lower, const Point& upper) {
  const std::array<const char*, Cell::Dim> names{"x", "y", "z"};
  for (std::size_t axis = 0; axis < Cell::Dim; ++axis) {
    const double margin = CoordinateMargin * std::max(std::abs(lower[axis]), std::abs(upper[axis]));
    if (lower[axis] <= upper[axis]) {
      points_[names[axis]] = Range{.least = lower[axis] - margin, .greatest = upper[axis] + margin};
    }
  }
}

void ScriptDomain::setEndTime(double endTime) {
  // the time since the last evaluation, too, is a part of the run
  for (const char* name : {"t", "dt"}) {
    if (endTime >= 0) {
      points_[name] = Range{.least = 0.0, .greatest = endTime * (1 + TimeMargin)};
    }
  }
}

void ScriptDomain::setParameter(ConfigId config,
                                const std::string& name,
                                double least,
                                double greatest) {
  if (least <= greatest) {
    parameters_[config][name] = Range{.least = least, .greatest = greatest};
  }
}

expr::Domain ScriptDomain::domain(std::optional<ConfigId> material) const {
  expr::Domain domain;
  const auto add = [&](const std::map<std::string, Range>& ranges) {
    for (const auto& [name, range] : ranges) {
      domain.inputs[name] = {expr::Interval::number(range.least, range.greatest)};
    }
  };
  if (material.has_value()) {
    if (const auto found = parameters_.find(*material); found != parameters_.end()) {
      add(found->second);
    }
  }
  add(points_);
  domain.statesFromElsewhere = restarted_;
  // a device contracts products into sums and divides less exactly in binary32, unless it is to
  // compute as written, and its functions may be those of OpenCL C; the host computes as written,
  // and proves no more, so that both test alike
  const bool strict = expr::scriptSettings().strict;
  domain.arithmetic.contracts = !strict;
  domain.arithmetic.openCl = true;
  domain.arithmetic.quotientUlps = strict ? 0 : 3;
  return domain;
}

expr::Domain ScriptDomain::atCallsOf(const expr::Program& program, expr::Domain known) {
  if (const auto& interval = program.callInterval(); interval.has_value()) {
    known.inputs["dt"] = {expr::Interval::of(0.0), expr::Interval::of(*interval)};
  }
  return known;
}

expr::Program ScriptDomain::withoutProven(const expr::Program& program,
                                          const std::string& name,
                                          const std::vector<expr::ComputeType>& types,
                                          std::optional<ConfigId> material,
                                          bool log) const {
  const std::size_t count = program.checks().size();
  if (count == 0 || types.empty()) {
    return program;
  }
  const auto known = atCallsOf(program, domain(material));
  std::vector<bool> open(count, false);
  for (auto type = types.begin(); type != types.end(); ++type) {
    if (std::find(types.begin(), type, *type) != type) {
      continue;
    }
    auto computed = program;
    computed.setComputeType(*type);
    const auto proofs =
        expr::prove(computed, known, {.checkBudget = CheckBudget, .stateBudget = StateBudget});
    for (std::size_t i = 0; i < count; ++i) {
      open[i] = open[i] || proofs.checks[i].verdict != expr::Verdict::Proven;
    }
  }
  const auto left = static_cast<std::size_t>(std::count(open.begin(), open.end(), true));
  if (left == count) {
    return program;
  }
  if (log) {
    logInfo() << "Checks of the script" << name << ":" << count - left << "of" << count
              << "hold at every point of the run, which does not test them.";
  }
  auto rest = program;
  rest.keepChecks(open);
  return rest;
}

} // namespace seissol::physics
