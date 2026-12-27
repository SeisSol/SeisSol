// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_PHYSICS_SCRIPTDOMAIN_H_
#define SEISSOL_SRC_PHYSICS_SCRIPTDOMAIN_H_

#include "Common/ConfigRegistry.h"
#include "Common/Constants.h"
#include "Expr/Program.h"

#include <array>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace seissol::expr {
struct Domain;
} // namespace seissol::expr

namespace seissol::physics {

/// What a run knows, before its first step, of the points its scripts are evaluated at in the time
/// loop: the box around the mesh, the simulated time, and the values of the parameters of the
/// materials. It is the same on every rank. A check of a script that holds for all of it
/// (expr::prove()) needs no test at every point in every step.
///
/// What a run accepts does not depend on it: a check that is not proven is tested as if this did
/// not exist. That includes one that fails somewhere in the box, where no point of the run may
/// lie; the first evaluation at such a point reports it.
class ScriptDomain {
  public:
  using Point = std::array<double, Cell::Dim>;

  /// The box around the vertices of the mesh, those of all ranks.
  void setBox(const Point& lower, const Point& upper);

  /// The end of the simulated time, which starts at 0 or later.
  void setEndTime(double endTime);

  /// The states of the scripts come from a checkpoint, maybe of another program or another mesh.
  void setRestarted() { restarted_ = true; }

  /// The least and the greatest value of a parameter among the cells of the configuration `config`,
  /// by the name and in the types scripts read it, if the run does not change it. One whose least
  /// value is above its greatest one is not known.
  void setParameter(ConfigId config, const std::string& name, double least, double greatest);

  /// What the prover is told of the inputs of a script: `x`, `y`, `z`, `t` and `dt`, and the
  /// parameters of the material of the configuration `material`, for a script that reads these by
  /// their names. Any other input may have any value.
  [[nodiscard]] expr::Domain domain(std::optional<ConfigId> material) const;

  /// `known`, of the points of `program`: one with an interval of its calls
  /// (expr::Program::callInterval()) reads that as `dt`, or 0 in its first call.
  [[nodiscard]] static expr::Domain atCallsOf(const expr::Program& program, expr::Domain known);

  /// `program`, the script `name`, without the checks that hold at every point of the run in every
  /// one of the types `types`, which it may be computed in; the log says how many, if any and if
  /// `log`.
  [[nodiscard]] expr::Program withoutProven(const expr::Program& program,
                                            const std::string& name,
                                            const std::vector<expr::ComputeType>& types,
                                            std::optional<ConfigId> material,
                                            bool log = true) const;

  private:
  struct Range {
    double least{0};
    double greatest{0};
  };
  /// by the names of the inputs
  std::map<std::string, Range> points_;
  std::map<ConfigId, std::map<std::string, Range>> parameters_;
  bool restarted_{false};
};

} // namespace seissol::physics

#endif // SEISSOL_SRC_PHYSICS_SCRIPTDOMAIN_H_
