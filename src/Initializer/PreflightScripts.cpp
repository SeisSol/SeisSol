// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PreflightScripts.h"

#include "Common/Concat.h"
#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "Common/ConfigValue.h"
#include "Common/Constants.h"
#include "Common/Json.h"
#include "Common/Real.h"
#include "Equations/Datastructures.h"
#include "Expr/Backend.h"
#include "Expr/Bounds.h"
#include "Expr/Interval.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Proofs.h"
#include "Geometry/MeshFileSample.h"
#include "Initializer/InitProcedure/DerivedOutput.h"
#include "Initializer/MaterialCheck.h"
#include "Initializer/ParameterDB.h"
#include "Initializer/Parameters/InitializationParameters.h"
#include "Initializer/Parameters/SeisSolParameters.h"
#include "Model/CommonDatastructures.h"
#include "Physics/ScriptDomain.h"
#include "Physics/ScriptScope.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/ReaderBuilder.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <functional>
#include <iterator>
#include <optional>
#include <set>
#include <string>
#include <system_error>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::initializer {

namespace {

using expr::Interval;
using expr::Verdict;
using reader::scripting::ScriptCalls;

/// How much evaluating a material may take, in operations of its program at a point: some seconds.
constexpr std::size_t MostOperations = 2000000000;

/// The points evaluated at a time.
constexpr std::size_t PointsAtOnce = std::size_t{1} << 17;

/// The values of a grid that is loaded for this: some gigabytes.
constexpr std::size_t MostGridValues = 500000000;

/// How far a point on a face of a cell may be computed beyond the box of the vertices at setup, in
/// binary64, by the size of their coordinates.
constexpr double SetupMargin = 1e-12;

using PointValues = std::vector<std::pair<std::string, double>>;

/// What a run asks of an easi file, at points of the dimensions `dimensions`: the parameters
/// `required`, which it has to give, and those of `optional` it gives; all it gives, if neither
/// names any.
struct EasiRequest {
  std::vector<std::string> dimensions{"x", "y", "z"};
  std::vector<std::string> required;
  std::vector<std::string> optional;
};

/// What the points of a material tell of the checks of its program.
struct Evaluation {
  std::size_t cells{0};
  std::size_t points{0};
  /// Whether these are all points at which a run evaluates it.
  bool complete{false};
  /// Per check: the points where it is the first that does not hold, and the first of them.
  std::vector<std::size_t> failing;
  std::vector<PointValues> firstPoint;
  /// What a sample of a grid that fails beyond its data reports.
  std::string error;
};

/// How bad what is known of a check is.
int rank(const expr::Proof& proof) {
  switch (proof.verdict) {
  case Verdict::Proven:
    return 0;
  case Verdict::Open:
    return 1;
  case Verdict::Fails:
    break;
  }
  return proof.everywhere ? 3 : 2;
}

/// What is known of the checks of `program` on `domain` in all of `types`, in one of which a run
/// computes it: the worst of each.
std::vector<expr::Proof> proofsIn(expr::Program program,
                                  const expr::Domain& domain,
                                  const std::vector<expr::ComputeType>& types) {
  expr::Proof holds;
  holds.verdict = Verdict::Proven;
  std::vector<expr::Proof> worst(program.checks().size(), holds);
  for (auto type = types.begin(); type != types.end(); ++type) {
    if (std::find(types.begin(), type, *type) != type) {
      continue;
    }
    program.setComputeType(*type);
    const auto proofs = expr::prove(program, domain);
    for (std::size_t c = 0; c < worst.size(); ++c) {
      if (rank(proofs.checks[c]) > rank(worst[c])) {
        worst[c] = proofs.checks[c];
      }
    }
  }
  return worst;
}

/// The parameters `names` of an easi file, those it gives.
EasiRequest whatItHasOf(const std::vector<std::string>& names) {
  EasiRequest request;
  request.optional = names;
  return request;
}

/// What a run of the configurations `configs` asks of the easi file of the initial condition, which
/// reads the time if `hasTime`: the quantities of each material, and its memory variables.
EasiRequest stateRequest(const std::vector<ConfigId>& configs, bool hasTime) {
  EasiRequest request;
  if (hasTime) {
    request.dimensions.emplace_back("t");
  }
  std::set<std::string> asked;
  for (const auto config : configs) {
    for (const auto& name : physics::quantityNamesOf(config)) {
      if (asked.insert(name).second) {
        request.required.push_back(name);
      }
    }
  }
  for (const auto config : configs) {
    for (const auto& name : physics::stateNamesOf(config)) {
      if (asked.insert(name).second) {
        request.optional.push_back(name);
      }
    }
  }
  return request;
}

/// The part of a message that says where something is, ` (from file:3:1)`, without what surrounds
/// the place.
std::string placeOf(const expr::Program& program, expr::NodeId node) {
  const std::string text = expr::fromText(program.sourcesOfNode(node));
  const std::string before = " (from ";
  return text.size() > before.size() + 1
             ? text.substr(before.size(), text.size() - before.size() - 1)
             : std::string();
}

class ScriptCheck {
  public:
  ScriptCheck(const parameters::SeisSolParameters& parameters,
              const std::optional<geometry::MeshFileSample>& mesh,
              bool restarted)
      : parameters_(&parameters), mesh_(mesh.has_value() ? &mesh.value() : nullptr) {
    if (mesh_ != nullptr) {
      loop_.setBox(mesh_->lower, mesh_->upper);
    }
    loop_.setEndTime(parameters.timeStepping.endTime);
    if (restarted) {
      loop_.setRestarted();
    }
    for (const auto config : parameters.model.configs()) {
      dispatchConfig(config, [&](auto cfg) {
        stepTypes_.push_back(expr::stepComputeType<Real<decltype(cfg)>>());
      });
    }
  }

  /// Points inside the cells of the mesh, of the groups `among`: not beyond the box of its
  /// vertices.
  [[nodiscard]] expr::Domain inCells(const std::function<bool(int)>& among) const {
    return inBox(0.0, among);
  }

  /// Points of its cells at setup that may lie on their faces.
  [[nodiscard]] expr::Domain onCells(const std::function<bool(int)>& among = {}) const {
    return inBox(SetupMargin, among);
  }

  /// The points of a script in the time loop, as the run knows them, but for the parameters of the
  /// materials; with the groups of the mesh, if the script is given that of the cell.
  [[nodiscard]] expr::Domain inTimeLoop(bool groups = false) const {
    auto domain = loop_.domain(std::nullopt);
    if (groups) {
      addGroups(domain, {});
    }
    return domain;
  }

  [[nodiscard]] const std::vector<expr::ComputeType>& stepTypes() const { return stepTypes_; }

  /// The types of a script that is evaluated at setup and in the time loop.
  [[nodiscard]] std::vector<expr::ComputeType> allTypes() const {
    auto types = stepTypes_;
    types.push_back(expr::ComputeType::F64);
    return types;
  }

  /// The script `path` that the parameter `parameter` names, on `domain`; `types` gives in which
  /// types a run computes its program, `request` what it asks of an easi file.
  void script(const std::string& parameter,
              const std::string& path,
              const expr::Domain& domain,
              const std::function<std::vector<expr::ComputeType>(const expr::Program&)>& types,
              const EasiRequest& request = {}) {
    if (!looksAt(path)) {
      return;
    }
    auto entry = entryOf(parameter, path);
    if (const auto program = programOf(path, entry, request, ScriptCalls::ByConsumer)) {
      report(std::move(entry), path, *program, domain, types(*program));
    }
  }

  /// The script `path` of an output, which the parameter `<output>script` names, with the sampling
  /// interval `sampling` that `<output>scriptinterval` gives.
  void outputScript(const std::string& output, const std::string& path, double sampling) {
    if (!looksAt(path)) {
      return;
    }
    auto entry = entryOf("output." + output + "script", path);
    const auto program = programOf(path, entry, {}, ScriptCalls::ByScript);
    if (!program.has_value()) {
      return;
    }
    if (auto conflict = samplingConflict(*program, path, output + "scriptinterval", sampling);
        !conflict.empty()) {
      findings_.problems.push_back(std::move(conflict));
    }
    // one that keeps states computes in binary64: its own, or those of its outputs until its next
    // call (loadDerivedProgram())
    const bool keeps = !program->state().empty() || program->callInterval().has_value();
    report(std::move(entry),
           path,
           *program,
           physics::ScriptDomain::atCallsOf(*program, inTimeLoop()),
           keeps ? std::vector<expr::ComputeType>{program->computeType()} : stepTypes_);
  }

  /// The material file, for the cells of the configuration `Cfg`.
  template <typename Cfg>
  void material() {
    using MaterialT = model::MaterialOf<Cfg>;
    const auto& model = parameters_->model;
    const auto& path = model.materialFileName;
    const auto config = configIdOf<Cfg>();
    const bool single = model.configs().size() == 1;
    const auto here = [&](int group) { return single || model.configOfGroup(group) == config; };
    if (!looksAt(path) ||
        (mesh_ != nullptr && std::none_of(mesh_->groups.begin(), mesh_->groups.end(), here))) {
      return;
    }

    auto entry = entryOf("equations.materialfilename", path);
    entry["configuration"] = configName(configValue(config));
    std::string reason;
    std::optional<MaterialSource> source;
    std::set<std::string> supplied;
    auto program = reader::scripting::buildProgram(
        path,
        {"x", "y", "z"},
        [&](const std::set<std::string>& given) {
          supplied = given;
          source = materialSourceOf<MaterialT>(given);
          return source.has_value() ? source->parameters
                                    : std::vector<std::string>(given.begin(), given.end());
        },
        &reason);
    if (!program.has_value()) {
      leaveOut(std::move(entry), reason);
      return;
    }
    if (!source.has_value()) {
      std::string given;
      for (const auto& name : supplied) {
        given += (given.empty() ? "" : ", ") + name;
      }
      findings_.problems.push_back("The material file " + path + " gives no " + MaterialT::Text +
                                   " material: it supplies " +
                                   (given.empty() ? std::string("nothing") : given) + ".");
      findings_.scripts.push(std::move(entry));
      return;
    }
    // what a run evaluates of it, and the conditions on that
    const std::size_t own = program->checks().size();
    const bool all = addConditions(*program, source->type);

    reader::datafield::GridStore store;
    const auto grids = gridsOf(*program, store, entry);
    auto domain = inCells(here);
    domain.inputs["sim"] = {Interval::of(0.0)};
    domain.grid = grids.view();
    auto proofs = proofsIn(*program, domain, {program->computeType()});
    if (!all) {
      entry["note"] = "the run also tests whether all waves have a real speed";
    }

    // at the points of the run what is not proven
    std::optional<Evaluation> evaluation;
    const bool open = std::any_of(proofs.begin(), proofs.end(), [](const auto& proof) {
      return proof.verdict != Verdict::Proven;
    });
    if (open && mesh_ != nullptr && grids.complete()) {
      std::vector<std::size_t> cells;
      for (std::size_t i = 0; i < mesh_->cells.size(); ++i) {
        if (here(mesh_->cells[i].group)) {
          cells.push_back(i);
        }
      }
      evaluation = evaluate<MaterialT>(*program, store, std::move(cells), Cfg::ConvergenceOrder);
    }
    if (evaluation.has_value()) {
      entry["cells"] = evaluation->cells;
      entry["points"] = evaluation->points;
      if (!evaluation->error.empty()) {
        findings_.problems.push_back(
            "The material file " + path +
            " cannot be evaluated in the cells of the mesh: " + evaluation->error + ".");
      }
    }
    report(std::move(entry), path, *program, std::move(proofs), evaluation, own);
  }

  ScriptFindings finish() && { return std::move(findings_); }

  private:
  /// Whether there is a script to look at: that a file is missing, the check of the files reports.
  [[nodiscard]] static bool looksAt(const std::string& path) {
    std::error_code error;
    return !path.empty() &&
           std::filesystem::is_regular_file(reader::scripting::scriptFileOf(path), error);
  }

  /// The program of the script `path`, of an easi file for `request`; nothing, with a note in the
  /// findings, for one that is not looked at, whose `entry` it is.
  std::optional<expr::Program> programOf(const std::string& path,
                                         json::Value& entry,
                                         const EasiRequest& request,
                                         ScriptCalls calls) {
    std::string reason;
    auto program = reader::scripting::buildProgram(
        path,
        request.dimensions,
        [&](const std::set<std::string>& supplied) {
          if (request.required.empty() && request.optional.empty()) {
            return std::vector<std::string>(supplied.begin(), supplied.end());
          }
          auto asked = request.required;
          std::ranges::copy_if(request.optional, std::back_inserter(asked), [&](const auto& name) {
            return supplied.contains(name);
          });
          return asked;
        },
        &reason,
        calls);
    if (!program.has_value()) {
      leaveOut(std::move(entry), reason);
    }
    return program;
  }

  static json::Value entryOf(const std::string& parameter, const std::string& path) {
    json::Value entry;
    entry["parameter"] = parameter;
    entry["path"] = path;
    return entry;
  }

  /// Notes that the script of `entry` is not looked at, and why.
  void leaveOut(json::Value entry, const std::string& reason) {
    logInfo() << "The script" << entry["path"].asString() << "is not looked at:" << reason.c_str();
    entry["note"] = "not looked at: " + reason;
    findings_.scripts.push(std::move(entry));
  }

  /// The box of the mesh, wider by `margin` of the size of its coordinates, and its groups `among`,
  /// all without.
  [[nodiscard]] expr::Domain inBox(double margin, const std::function<bool(int)>& among) const {
    expr::Domain domain;
    if (mesh_ != nullptr) {
      const std::array<const char*, Cell::Dim> names{"x", "y", "z"};
      for (std::size_t d = 0; d < Cell::Dim; ++d) {
        const double lower = mesh_->lower[d];
        const double upper = mesh_->upper[d];
        const double beyond = margin * std::max(std::abs(lower), std::abs(upper));
        domain.inputs[names[d]] = {Interval::number(lower - beyond, upper + beyond)};
      }
      addGroups(domain, among);
    }
    return domain;
  }

  void addGroups(expr::Domain& domain, const std::function<bool(int)>& among) const {
    if (mesh_ == nullptr) {
      return;
    }
    std::vector<Interval> groups;
    for (const int group : mesh_->groups) {
      if (!among || among(group)) {
        groups.push_back(Interval::of(group));
      }
    }
    if (!groups.empty()) {
      domain.inputs["group"] = std::move(groups);
    }
  }

  /// Loads the grids of `program`, the script of `entry`, of which it notes the ones that are not
  /// known. A run does not start without the file of one.
  expr::KnownGrids gridsOf(const expr::Program& program,
                           reader::datafield::GridStore& store,
                           json::Value& entry) {
    // nothing is recorded of what is evaluated here
    store.setHashing(false);
    auto grids = expr::loadKnownGrids(program, store, MostGridValues);
    for (std::size_t g = 0; g < grids.unknown.size(); ++g) {
      if (grids.unknown[g].empty()) {
        continue;
      }
      const auto& path = program.grids()[g].path;
      entry["unknown"].push(path + ": " + grids.unknown[g]);
      std::error_code error;
      if (!path.empty() && !std::filesystem::exists(path, error)) {
        findings_.problems.push_back("The file " + path + " that the script " +
                                     entry["path"].asString() + " reads does not exist.");
      }
    }
    return grids;
  }

  /// Evaluates the checks of `program`, that of a material file, at the points of the cells `cells`
  /// of the mesh at which a run evaluates it for the material `MaterialT`, or in every k-th of them
  /// where that would take long. Nothing for a program that reads what a point alone does not have.
  template <typename MaterialT>
  std::optional<Evaluation> evaluate(const expr::Program& program,
                                     reader::datafield::GridStore& store,
                                     std::vector<std::size_t> cells,
                                     std::size_t order) const {
    for (const auto& input : program.inputs()) {
      if (input.name != "x" && input.name != "y" && input.name != "z" && input.name != "group" &&
          input.name != "sim") {
        return std::nullopt;
      }
    }
    const auto cellsAt = [&](const std::vector<std::size_t>& indices) {
      return CellToVertexArray(
          indices.size(),
          [this, indices](std::size_t i) {
            std::array<Eigen::Vector3d, Cell::NumVertices> vertices;
            for (std::size_t k = 0; k < Cell::NumVertices; ++k) {
              const auto& vertex = mesh_->cells[indices[i]].vertices[k];
              vertices[k] = Eigen::Vector3d(vertex[0], vertex[1], vertex[2]);
            }
            return vertices;
          },
          [this, indices](std::size_t i) { return mesh_->cells[indices[i]].group; });
    };
    const auto pointsOf = [&](const std::vector<std::size_t>& indices) {
      return getBestQueryGenerator<MaterialT>(
          parameters_->model.useCellHomogenizedMaterial, cellsAt(indices), order);
    };
    const std::size_t perCell = pointsOf({})->pointsPerCell();
    const std::size_t cost = std::max<std::size_t>(expr::operationsOf(program), 1) * perCell;
    const std::size_t step = (cells.size() * cost + MostOperations - 1) / MostOperations;
    if (step > 1) {
      std::size_t kept = 0;
      for (std::size_t i = 0; i < cells.size(); i += step) {
        cells[kept++] = cells[i];
      }
      cells.resize(kept);
    }

    // the conditions as outputs, which report nothing
    std::vector<std::string> names;
    std::vector<expr::NodeId> roots;
    for (const auto& check : program.checks()) {
      names.push_back("$check_" + std::to_string(names.size()));
      roots.push_back(check.root);
    }
    const auto conditions = program.withRoots(names, roots);

    Evaluation evaluation;
    evaluation.cells = cells.size();
    evaluation.complete = step <= 1 && mesh_->cells.size() == mesh_->cellCount;
    evaluation.failing.assign(roots.size(), 0);
    evaluation.firstPoint.resize(roots.size());
    const std::size_t atOnce = std::max<std::size_t>(PointsAtOnce / perCell, 1);
    for (std::size_t first = 0; first < cells.size(); first += atOnce) {
      const std::vector<std::size_t> block(
          cells.begin() + static_cast<std::ptrdiff_t>(first),
          cells.begin() + static_cast<std::ptrdiff_t>(std::min(first + atOnce, cells.size())));
      const auto generator = pointsOf(block);
      const auto table = generator->generate();
      const std::size_t points = table.numPoints();
      evaluation.points += points;

      const auto& entries = table.dataEntries();
      const auto columnOf = [&](const std::string& name) {
        return std::find_if(
            entries.begin(), entries.end(), [&](const auto& entry) { return entry.name == name; });
      };
      std::vector<double> inputs;
      inputs.reserve(program.inputs().size() * points);
      for (const auto& input : program.inputs()) {
        const auto column = columnOf(input.name);
        for (std::size_t p = 0; p < points; ++p) {
          inputs.push_back(column == entries.end() ? 0.0 : column->template getValueAs<double>(p));
        }
      }
      std::vector<double> values;
      try {
        values = expr::interpretValues(conditions, store, inputs, points, nullptr, nullptr, true);
      } catch (const expr::EvaluationError& error) {
        evaluation.error = error.what();
        evaluation.complete = false;
        return evaluation;
      }
      for (std::size_t p = 0; p < points; ++p) {
        for (std::size_t c = 0; c < roots.size(); ++c) {
          if (values[c * points + p] != 0) {
            continue;
          }
          if (evaluation.failing[c]++ == 0) {
            // with its group, whether the file reads it or not
            for (const std::string name : {"x", "y", "z", "group"}) {
              if (const auto column = columnOf(name); column != entries.end()) {
                evaluation.firstPoint[c].emplace_back(name, column->template getValueAs<double>(p));
              }
            }
          }
          break;
        }
      }
    }
    return evaluation;
  }

  /// Notes in `entry`, the script `path`, what is known of the checks of `program` on `domain`, in
  /// all of the types `types`.
  void report(json::Value entry,
              const std::string& path,
              const expr::Program& program,
              expr::Domain domain,
              const std::vector<expr::ComputeType>& types) {
    reader::datafield::GridStore store;
    domain.grid = gridsOf(program, store, entry).view();
    report(std::move(entry), path, program, proofsIn(program, domain, types), {}, {});
  }

  /// Notes in `entry`, the script `path`, what is known of the checks of `program`: `proofs`, and
  /// what the points of a material tell of them. From the check `own` on, they are the conditions
  /// of a run on a material.
  void report(json::Value entry,
              const std::string& path,
              const expr::Program& program,
              std::vector<expr::Proof> proofs,
              const std::optional<Evaluation>& evaluation,
              std::optional<std::size_t> own) {
    const bool everyPoint = evaluation.has_value() && evaluation->complete;
    std::size_t holding = 0;
    std::vector<std::string> open;
    auto& checks = entry["checks"] = json::Value::array();
    for (std::size_t c = 0; c < proofs.size(); ++c) {
      const auto& proof = proofs[c];
      const auto& spec = program.checks()[c];
      const bool condition = own.has_value() && c >= *own;
      auto& known = checks.push(json::Value::object());
      known["text"] = spec.message;
      known["from"] = condition ? std::string("SeisSol") : placeOf(program, spec.root);

      const std::size_t failing = evaluation.has_value() ? evaluation->failing[c] : 0;
      const auto& point = failing > 0 ? evaluation.value().firstPoint[c] : proof.point;
      const std::string at = expr::pointText(point);
      if (failing == 0 && (proof.verdict == Verdict::Proven || everyPoint)) {
        ++holding;
        known["verdict"] = "holds";
        known["by"] = proof.verdict == Verdict::Proven ? "proof" : "evaluation";
        continue;
      }
      if (failing > 0 || (proof.verdict == Verdict::Fails && proof.everywhere)) {
        known["verdict"] = "fails";
        known["point"] = at;
        const std::string where =
            failing > 0
                ? " at " + at + " (and at " + std::to_string(failing - 1) + " more of the " +
                      std::to_string(evaluation.value().points) + " points looked at)"
                : " anywhere" + (at.empty() ? std::string() : ", as at " + at);
        findings_.problems.push_back(condition ? concat({"The material file ",
                                                         path,
                                                         " gives no valid material",
                                                         where,
                                                         ": ",
                                                         spec.message,
                                                         " does not hold."})
                                               : concat({"The script ",
                                                         path,
                                                         " does not meet its check \"",
                                                         spec.message,
                                                         "\"",
                                                         where,
                                                         "."}));
        continue;
      }
      known["verdict"] = "open";
      std::string reason = proof.reason;
      if (proof.verdict == Verdict::Fails) {
        known["point"] = at;
        reason = "it does not hold at " + at + ", if the run evaluates it there";
      }
      known["reason"] = reason;
      open.push_back("\"" + spec.message + "\"" + (reason.empty() ? "" : ": " + reason));
    }
    if (!proofs.empty()) {
      const std::size_t fails = proofs.size() - holding - open.size();
      const std::string summary = "The checks of " + path + " (" + entry["parameter"].asString() +
                                  "): " + expr::verdictsText(holding, open.size(), fails) + ".";
      logInfo() << summary.c_str();
      for (const auto& text : open) {
        logInfo() << "  open:" << text.c_str();
      }
    }
    findings_.scripts.push(std::move(entry));
  }

  const parameters::SeisSolParameters* parameters_;
  const geometry::MeshFileSample* mesh_;
  physics::ScriptDomain loop_;
  std::vector<expr::ComputeType> stepTypes_;
  ScriptFindings findings_;
};

} // namespace

ScriptFindings checkScripts(const parameters::SeisSolParameters& parameters,
                            const std::optional<geometry::MeshFileSample>& mesh,
                            bool restarted) {
  ScriptCheck check(parameters, mesh, restarted);
  const auto& model = parameters.model;
  const auto& output = parameters.output;
  const auto& fault = parameters.drParameters;

  for (const auto config : model.configs()) {
    dispatchConfig(config, [&](auto cfg) { check.material<decltype(cfg)>(); });
  }

  // at setup, in binary64
  const auto setup = [](const expr::Program& program) {
    return std::vector<expr::ComputeType>{program.computeType()};
  };
  if (model.plasticity) {
    std::vector<std::string> names;
    names.reserve(model::Plasticity::ParameterList.size());
    for (const auto& parameter : model::Plasticity::ParameterList) {
      names.push_back(parameter.first);
    }
    auto domain =
        check.onCells([&](int group) { return !model.plasticityDisabledGroups.contains(group); });
    domain.inputs["sim"] = {Interval::of(0.0)};
    std::set<std::string> seen;
    for (const auto& path : model.plasticityFileNames) {
      if (seen.insert(path).second) {
        check.script("equations.plasticityfilename", path, domain, setup, whatItHasOf(names));
      }
    }
  }
  if (model.hasBoundaryFile) {
    check.script("equations.boundaryfilename", model.boundaryFileName, check.onCells(), setup);
  }
  if (model.itmParameters.itmEnabled) {
    check.script("equations.itmmaterialscript",
                 model.itmParameters.itmMaterialScript,
                 check.onCells(),
                 setup);
  }
  if (fault.isDynamicRuptureEnabled) {
    // the group of a point of the fault is the tag of its face, not the group of a cell
    auto domain = check.onCells();
    domain.inputs.erase("group");
    for (std::size_t i = 0; i < fault.faultFileNames.size(); ++i) {
      check.script("dynamicrupture.modelfilename" + (i > 0 ? std::to_string(i) : std::string()),
                   fault.faultFileNames[i].value_or(""),
                   domain,
                   setup);
    }
  }
  std::vector<std::string> regions;
  if (output.waveFieldParameters.enabled) {
    regions.emplace_back(OutputRegions::WaveField);
  }
  if (output.freeSurfaceParameters.enabled) {
    regions.emplace_back(OutputRegions::Surface);
  }
  if (!regions.empty()) {
    check.script("output.outputregionfilename",
                 output.regionFileName,
                 check.onCells(),
                 setup,
                 whatItHasOf(regions));
  }

  // in the time loop, in the precision of the configurations
  const auto all = [&](const expr::Program& /*program*/) { return check.allTypes(); };
  if (parameters.initialization.type == parameters::InitializationType::Script) {
    check.script("inicondition.filename",
                 parameters.initialization.filename,
                 check.inTimeLoop(true),
                 all,
                 stateRequest(model.configs(), parameters.initialization.hasTime));
  }
  check.script("equations.nonlineardirichletfilename",
               model.nonlinearDirichletFileName,
               check.inTimeLoop(),
               [&](const expr::Program& /*program*/) { return check.stepTypes(); });
  if (fault.isDynamicRuptureEnabled) {
    check.script("dynamicrupture.slipratescript", fault.slipRateScript, check.inTimeLoop(), all);
  }
  if (output.waveFieldParameters.enabled) {
    check.outputScript(
        "wavefield", output.waveFieldParameters.script, output.waveFieldParameters.scriptInterval);
  }
  if (output.freeSurfaceParameters.enabled) {
    check.outputScript("surface",
                       output.freeSurfaceParameters.script,
                       output.freeSurfaceParameters.scriptInterval);
  }
  return std::move(check).finish();
}

} // namespace seissol::initializer
