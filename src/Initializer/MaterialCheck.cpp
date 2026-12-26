// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "MaterialCheck.h"

#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Model/MaterialType.h"

#include <cstddef>
#include <string>
#include <vector>

namespace seissol::initializer {

namespace {

using expr::Fn;
using expr::NodeId;

/// Conditions on the outputs of a program, as expressions of it.
class Conditions {
  public:
  explicit Conditions(expr::Program& program)
      : program_(&program), zero_(program.arena().konst(0.0)),
        infinity_(program.arena().konst(expr::Interval::Infinity)) {}

  [[nodiscard]] bool has(const std::string& name) const { return outputOf(name) >= 0; }

  /// The output `name` in binary64, in which a run tests it.
  [[nodiscard]] NodeId value(const std::string& name) {
    const auto output = static_cast<std::size_t>(outputOf(name));
    return arena().cast(expr::ValueType::F64, program_->roots().at(output));
  }

  [[nodiscard]] NodeId both(NodeId a, NodeId b) { return arena().pw(Fn::Select, a, b, zero_); }
  [[nodiscard]] NodeId positive(NodeId x) { return arena().pw(Fn::Lt, zero_, x); }
  [[nodiscard]] NodeId notNegative(NodeId x) { return arena().pw(Fn::Le, zero_, x); }
  [[nodiscard]] NodeId belowInfinity(NodeId x) { return arena().pw(Fn::Lt, x, infinity_); }
  [[nodiscard]] NodeId finite(NodeId x) { return belowInfinity(arena().pw(Fn::Abs, x)); }

  /// `condition`, as a check: by the text a violation of it is reported with.
  void set(NodeId condition, const std::string& text) { program_->addCheck(condition, text); }

  void setPositive(const std::string& name) {
    set(both(positive(value(name)), belowInfinity(value(name))), "0 < " + name + " < inf");
  }

  expr::Arena& arena() { return program_->arena(); }

  private:
  [[nodiscard]] int outputOf(const std::string& name) const {
    const auto& outputs = program_->outputs();
    for (std::size_t o = 0; o < outputs.size(); ++o) {
      if (outputs[o].name == name) {
        return static_cast<int>(o);
      }
    }
    return -1;
  }

  expr::Program* program_;
  NodeId zero_;
  NodeId infinity_;
};

} // namespace

bool addConditions(expr::Program& program, model::MaterialType type) {
  using model::MaterialType;
  Conditions conditions(program);

  conditions.setPositive("rho");

  if (type == MaterialType::Anisotropic) {
    std::vector<std::string> moduli;
    for (int i = 1; i <= 6; ++i) {
      for (int j = i; j <= 6; ++j) {
        moduli.push_back("c" + std::to_string(i) + std::to_string(j));
      }
    }
    NodeId finite = conditions.finite(conditions.value(moduli.front()));
    for (std::size_t i = 1; i < moduli.size(); ++i) {
      finite = conditions.both(finite, conditions.finite(conditions.value(moduli[i])));
    }
    conditions.set(finite, "-inf < c11, ..., c66 < inf");
    conditions.set(conditions.both(conditions.both(conditions.positive(conditions.value("c11")),
                                                   conditions.positive(conditions.value("c22"))),
                                   conditions.positive(conditions.value("c33"))),
                   "0 < c11, c22, c33");
    // that all waves have a real speed takes the eigenvalues of a matrix
    return false;
  }

  if (type == MaterialType::Acoustic || type == MaterialType::Viscoacoustic) {
    conditions.setPositive("lambda");
  } else {
    const NodeId mu = conditions.value("mu");
    const NodeId lambda = conditions.value("lambda");
    conditions.set(conditions.both(conditions.notNegative(mu), conditions.belowInfinity(mu)),
                   "0 <= mu < inf");
    auto& arena = conditions.arena();
    const NodeId normal = arena.pw(Fn::Add, lambda, arena.pw(Fn::Mul, arena.konst(2.0), mu));
    conditions.set(conditions.both(conditions.finite(lambda), conditions.positive(normal)),
                   "0 < lambda + 2 mu < inf");
  }

  if (type == MaterialType::Viscoacoustic || type == MaterialType::Viscoelastic) {
    conditions.set(conditions.notNegative(conditions.value("Qp")), "0 <= Qp");
  }
  if (type == MaterialType::Viscoelastic) {
    conditions.set(conditions.notNegative(conditions.value("Qs")), "0 <= Qs");
  }

  if (type == MaterialType::Poroelastic) {
    conditions.setPositive("bulk_solid");
    auto& arena = conditions.arena();
    const NodeId porosity = conditions.value("porosity");
    conditions.set(conditions.both(conditions.positive(porosity),
                                   arena.pw(Fn::Le, porosity, arena.konst(1.0))),
                   "0 < porosity <= 1");
    conditions.set(conditions.positive(conditions.value("permeability")), "0 < permeability");
    conditions.setPositive("tortuosity");
    conditions.setPositive("bulk_fluid");
    conditions.setPositive("rho_fluid");
    const NodeId viscosity = conditions.value("viscosity");
    conditions.set(
        conditions.both(conditions.notNegative(viscosity), conditions.belowInfinity(viscosity)),
        "0 <= viscosity < inf");
    // a file may leave it out
    if (conditions.has("interface_conductance")) {
      conditions.set(conditions.notNegative(conditions.value("interface_conductance")),
                     "0 <= interface_conductance");
    }
    const NodeId one = arena.konst(1.0);
    const auto plus = [&](NodeId a, NodeId b) { return arena.pw(Fn::Add, a, b); };
    const auto minus = [&](NodeId a, NodeId b) { return arena.pw(Fn::Sub, a, b); };
    const auto times = [&](NodeId a, NodeId b) { return arena.pw(Fn::Mul, a, b); };
    const auto over = [&](NodeId a, NodeId b) { return arena.pw(Fn::Div, a, b); };
    // a value that is no number, of factors that overflow, violates neither
    const auto unless = [&](NodeId a) { return arena.pw(Fn::Eq, a, arena.konst(0.0)); };
    const NodeId bulkSolid = conditions.value("bulk_solid");
    const NodeId bulkFrame =
        plus(conditions.value("lambda"),
             over(times(arena.konst(2.0), conditions.value("mu")), arena.konst(3.0)));
    const NodeId bulkMost =
        times(bulkSolid,
              plus(minus(one, porosity),
                   over(times(porosity, bulkSolid), conditions.value("bulk_fluid"))));
    conditions.set(
        unless(arena.pw(Fn::Le, bulkMost, bulkFrame)),
        "lambda + 2/3 mu < bulk_solid (1 - porosity + porosity bulk_solid / bulk_fluid)");
    const NodeId density = plus(times(minus(one, porosity), conditions.value("rho")),
                                times(times(porosity, conditions.value("rho_fluid")),
                                      minus(one, over(one, conditions.value("tortuosity")))));
    conditions.set(unless(arena.pw(Fn::Le, density, arena.konst(0.0))),
                   "0 < (1 - porosity) rho + porosity rho_fluid (1 - 1 / tortuosity)");
  }
  return true;
}

} // namespace seissol::initializer
