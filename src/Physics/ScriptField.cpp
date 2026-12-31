// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "ScriptField.h"

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Program.h"
#include "Initializer/Typedefs.h"
#include "Model/ScriptParameters.h"
#include "Parallel/OpenMP.h"
#include "Physics/ScriptScope.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/CompiledReader.h"
#include "Reader/Scripting/DataReader.h"
#include "Reader/Scripting/DataTable.h"
#include "Reader/Scripting/ReaderBuilder.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::physics {

namespace {

using reader::scripting::DataTable;
using reader::scripting::Direction;
using reader::scripting::EasiMode;

/// Points a kernel is bound for; a call with more runs in pieces.
constexpr std::size_t Capacity = 1024;

/// What a field reads besides the point.
enum class Input : std::uint8_t { X, Y, Z, Time, Simulation, Parameter };

std::optional<Input> inputOf(const std::string& name) {
  const std::array<std::pair<const char*, Input>, 5> inputs{{{"x", Input::X},
                                                             {"y", Input::Y},
                                                             {"z", Input::Z},
                                                             {"t", Input::Time},
                                                             {"sim", Input::Simulation}}};
  for (const auto& [channel, input] : inputs) {
    if (name == channel) {
      return input;
    }
  }
  return std::nullopt;
}

} // namespace

struct ScriptField::Impl {
  std::string path;
  // why the script cannot be evaluated as a field, if it cannot
  std::string error;
  std::vector<std::string> quantities;
  std::vector<std::string> parameters;
  double simulation{0};
  // a condition on the material of the cells
  MaterialCheck check;

  // a compiled script: per program input what it reads (and which parameter of the material), per
  // program output its quantity
  std::optional<expr::Program> program;
  std::vector<Input> inputs;
  std::vector<std::size_t> inputParameter;
  std::vector<std::size_t> outputQuantity;
  // the storage the tables are bound to; every call moves the bases
  std::vector<std::array<double, 3>> boundPoints;
  std::vector<double> boundValues;
  double boundScalar{0};

  struct Thread {
    std::unique_ptr<DataTable> table;
    std::unique_ptr<expr::Binding> binding;
    std::unique_ptr<expr::Kernel> kernel;
    std::vector<const void*> inputBases;
    std::vector<void*> outputBases;
    std::vector<double> scratch;
    std::vector<double> parameters;
    // easi, where it evaluates the field or compares its values: with the calls so far then, and
    // the values of the last one
    std::unique_ptr<reader::scripting::DataReader> easi;
    std::size_t calls{0};
    std::vector<double> compared;
  };
  std::vector<Thread> threads;
  // whether the values of easi differed from those of the program, which it then replaces
  std::atomic<bool> distrusted{false};

  Thread& thread() {
    const auto id = seissol::OpenMP::threadId();
    if (id >= threads.size()) {
      logError() << "A scripted field was evaluated by thread" << id << "of" << threads.size()
                 << ".";
    }
    return threads[id];
  }

  /// The values of the quantities the easi file gives into `values`, as evaluateValues() has them;
  /// those of the others stay.
  void evaluateByEasi(Thread& thread,
                      double time,
                      const std::array<double, 3>* points,
                      std::size_t count,
                      double* values) const;

  /// Compares `values`, those of the program, with the ones of easi. Where they differ, easi's take
  /// their place, now and from the next call on.
  void compareWithEasi(Thread& thread,
                       double time,
                       const std::array<double, 3>* points,
                       std::size_t count,
                       double* values);
};

void ScriptField::Impl::evaluateByEasi(Thread& thread,
                                       double time,
                                       const std::array<double, 3>* points,
                                       std::size_t count,
                                       double* values) const {
  DataTable table(count);
  table.bindViewConst<double>("x", Direction::In, points->data(), 3, 0);
  table.bindViewConst<double>("y", Direction::In, points->data(), 3, 1);
  table.bindViewConst<double>("z", Direction::In, points->data(), 3, 2);
  table.bindConstant<double>("t", time);
  for (const auto& name : thread.easi->outputVars()) {
    const auto found = std::find(quantities.begin(), quantities.end(), name);
    if (found != quantities.end()) {
      table.bindView<double>(name,
                             Direction::Out,
                             values + static_cast<std::size_t>(found - quantities.begin()) * count);
    }
  }
  thread.easi->call(table);
}

void ScriptField::Impl::compareWithEasi(Thread& thread,
                                        double time,
                                        const std::array<double, 3>* points,
                                        std::size_t count,
                                        double* values) {
  auto& expected = thread.compared;
  expected.assign(count * quantities.size(), 0.0);
  evaluateByEasi(thread, time, points, count, expected.data());
  double worst = 0;
  std::size_t worstIndex = 0;
  for (std::size_t i = 0; i < expected.size(); ++i) {
    const double deviation = reader::scripting::relativeDeviation(values[i], expected[i]);
    if (deviation > worst) {
      worst = deviation;
      worstIndex = i;
    }
  }
  if (worst <= reader::scripting::CompiledReaderOptions{}.differentialTolerance) {
    return;
  }
  if (!distrusted.exchange(true)) {
    const auto& point = points[worstIndex % count];
    std::ostringstream where;
    where.precision(std::numeric_limits<double>::max_digits10);
    where << quantities[worstIndex / count] << " at x = " << point[0] << ", y = " << point[1]
          << ", z = " << point[2] << ", t = " << time << ": " << values[worstIndex]
          << " rather than " << expected[worstIndex];
    logWarning() << "The program of the scripted field" << path << "differs from easi by" << worst
                 << "(relative) in" << where.str() << "-- easi evaluates the field from here on.";
  }
  std::copy(expected.begin(), expected.end(), values);
}

ScriptField::ScriptField(const std::string& path,
                         std::vector<std::string> quantities,
                         std::vector<std::string> parameters,
                         std::size_t simulation,
                         bool hasTime,
                         const ProgramFilter& filter)
    : impl_(std::make_unique<Impl>()) {
  impl_->path = path;
  impl_->quantities = std::move(quantities);
  impl_->parameters = std::move(parameters);
  impl_->simulation = static_cast<double>(simulation);
  impl_->threads.resize(std::max<std::size_t>(1, seissol::OpenMP::threadCount()));

  // an easi file is given the position, and the time if it reads it, and asked for the quantities
  // it supplies: a script of another kind says itself what it reads and gives
  const auto dimensions = hasTime ? std::vector<std::string>{"t", "x", "y", "z"}
                                  : std::vector<std::string>{"x", "y", "z"};
  const auto supplied = [this](const std::set<std::string>& names) {
    std::vector<std::string> asked;
    std::copy_if(impl_->quantities.begin(),
                 impl_->quantities.end(),
                 std::back_inserter(asked),
                 [&](const auto& name) { return names.contains(name); });
    return asked;
  };
  const bool easi = reader::scripting::isEasiFile(path);
  const auto mode = easi ? reader::scripting::easiMode() : EasiMode::Walker;
  std::string reason = "SEISSOL_EASI=easi";
  if (mode != EasiMode::Easi) {
    impl_->program = reader::scripting::buildProgram(path, dimensions, supplied, &reason);
  }
  if (!impl_->program.has_value() && !easi) {
    // a Lua model the frontend does not translate: there is no interpreter of Lua
    logError() << "The scripted field" << path << "is not translated:" << reason;
  }
  if (!impl_->program.has_value() || mode == EasiMode::Check) {
    for (auto& thread : impl_->threads) {
      thread.easi = reader::scripting::buildEasiReader(path, dimensions);
    }
  }
  if (!impl_->program.has_value()) {
    logInfo() << "easi evaluates the scripted field" << path
              << "a few points at a time, which is slow:" << reason;
    return;
  }
  if (filter) {
    impl_->program = filter(*impl_->program);
  }
  setUp();
}

ScriptField::ScriptField(const expr::Program& program,
                         const std::string& name,
                         std::vector<std::string> quantities,
                         std::vector<std::string> parameters,
                         std::size_t simulation)
    : impl_(std::make_unique<Impl>()) {
  impl_->path = name;
  impl_->quantities = std::move(quantities);
  impl_->parameters = std::move(parameters);
  impl_->simulation = static_cast<double>(simulation);
  impl_->threads.resize(std::max<std::size_t>(1, seissol::OpenMP::threadCount()));
  impl_->program = program;
  setUp();
  if (!impl_->error.empty()) {
    logError() << impl_->error;
  }
}

void ScriptField::setUp() {
  const auto& path = impl_->path;
  const auto& program = *impl_->program;
  if (!program.state().empty()) {
    impl_->error =
        "the scripted field " + path + " keeps state, which a field of position and time cannot";
    return;
  }
  for (const auto& input : program.inputs()) {
    const auto meaning = inputOf(input.name);
    const auto parameter = model::parameterIndexOf(impl_->parameters, input.name);
    if (!meaning.has_value() && !parameter.has_value()) {
      impl_->error = "the scripted field " + path + " reads `" + input.name +
                     "`; a field evaluated at arbitrary points reads x, y, z, t, sim and the "
                     "parameters of the material: " +
                     model::parameterList(impl_->parameters);
      return;
    }
    impl_->inputs.push_back(meaning.value_or(Input::Parameter));
    impl_->inputParameter.push_back(parameter.value_or(0));
  }
  for (const auto& output : program.outputs()) {
    const auto found = std::find(impl_->quantities.begin(), impl_->quantities.end(), output.name);
    if (found == impl_->quantities.end()) {
      impl_->error = "the scripted field " + path + " gives `" + output.name +
                     "`, which is not a quantity of the material";
      return;
    }
    impl_->outputQuantity.push_back(static_cast<std::size_t>(found - impl_->quantities.begin()));
  }
  if (program.outputs().empty()) {
    // it gives nothing here -- in a configuration of a run whose material has none of it, say
    return;
  }

  impl_->boundPoints.assign(Capacity, {0, 0, 0});
  impl_->boundValues.assign(Capacity * program.outputs().size(), 0);

  expr::BackendOptions options;
  options.preferred = expr::BackendKind::RtcCpu;
  for (auto& thread : impl_->threads) {
    thread.table = std::make_unique<DataTable>(Capacity);
    auto& table = *thread.table;
    for (std::size_t i = 0; i < program.inputs().size(); ++i) {
      const auto& name = program.inputs()[i].name;
      switch (impl_->inputs[i]) {
      case Input::X:
        table.bindViewConst<double>(name, Direction::In, impl_->boundPoints.data()->data(), 3, 0);
        break;
      case Input::Y:
        table.bindViewConst<double>(name, Direction::In, impl_->boundPoints.data()->data(), 3, 1);
        break;
      case Input::Z:
        table.bindViewConst<double>(name, Direction::In, impl_->boundPoints.data()->data(), 3, 2);
        break;
      default:
        table.bindViewConst<double>(name, Direction::In, &impl_->boundScalar, 0);
        break;
      }
    }
    for (std::size_t j = 0; j < program.outputs().size(); ++j) {
      table.bindView<double>(
          program.outputs()[j].name, Direction::Out, impl_->boundValues.data() + j * Capacity);
    }
    thread.binding = std::make_unique<expr::Binding>(expr::Binding::bind(program, table));
    thread.kernel =
        expr::makeKernel(program, *thread.binding, reader::datafield::sharedGridStore(), options);
    thread.kernel->precompute(table);
    // the first kernel says how it went; the others follow it quietly
    options.preferred = thread.kernel->kind();
    options.quiet = true;
    thread.inputBases.resize(program.inputs().size());
    thread.outputBases.resize(program.outputs().size());
  }
}

ScriptField::~ScriptField() = default;

std::size_t ScriptField::quantityCount() const { return impl_->quantities.size(); }

void ScriptField::checkMaterial(MaterialCheck check) { impl_->check = std::move(check); }

bool ScriptField::compiled() const { return impl_->program.has_value(); }

bool ScriptField::comparedWithEasi() const {
  return impl_->program.has_value() && impl_->threads.front().easi != nullptr;
}

const expr::Program* ScriptField::program() const {
  return impl_->program.has_value() ? &*impl_->program : nullptr;
}

std::size_t ScriptField::simulation() const { return static_cast<std::size_t>(impl_->simulation); }

const std::string& ScriptField::error() const { return impl_->error; }

std::vector<double>& ScriptField::scratch(std::size_t count) const {
  auto& values = impl_->thread().scratch;
  values.resize(count * impl_->quantities.size());
  return values;
}

void ScriptField::evaluateValues(double time,
                                 const std::array<double, 3>* points,
                                 std::size_t count,
                                 const CellMaterialData& materialData,
                                 double* values) const {
  if (!impl_->error.empty()) {
    logError() << impl_->error;
  }
  auto& thread = impl_->thread();
  // the parameters of the material as scripts read them; NaN where a caller has no material
  auto& parameters = thread.parameters;
  parameters.assign(impl_->parameters.size(), std::numeric_limits<double>::quiet_NaN());
  if (materialData.local != nullptr) {
    materialData.local->scriptParameters(parameters.data());
    if (impl_->check) {
      if (const auto reason = impl_->check(parameters.data())) {
        logError() << impl_->path << ":" << *reason;
      }
    }
  }
  std::fill_n(values, count * impl_->quantities.size(), 0.0);

  if (!impl_->program.has_value() || impl_->distrusted) {
    impl_->evaluateByEasi(thread, time, points, count, values);
    return;
  }
  if (impl_->outputQuantity.empty()) {
    return;
  }

  for (std::size_t first = 0; first < count; first += Capacity) {
    const std::size_t pieceCount = std::min(Capacity, count - first);
    for (std::size_t i = 0; i < impl_->inputs.size(); ++i) {
      switch (impl_->inputs[i]) {
      case Input::X:
      case Input::Y:
      case Input::Z:
        // the base of the array; the binding adds the offset of the coordinate
        thread.inputBases[i] = points[first].data();
        break;
      case Input::Time:
        thread.inputBases[i] = &time;
        break;
      case Input::Simulation:
        thread.inputBases[i] = &impl_->simulation;
        break;
      case Input::Parameter:
        thread.inputBases[i] = parameters.data() + impl_->inputParameter[i];
        break;
      }
    }
    for (std::size_t j = 0; j < impl_->outputQuantity.size(); ++j) {
      thread.outputBases[j] = values + impl_->outputQuantity[j] * count + first;
    }
    expr::KernelArgs args;
    args.inputs = thread.inputBases.data();
    args.inputCount = thread.inputBases.size();
    args.outputs = thread.outputBases.data();
    args.outputCount = thread.outputBases.size();
    args.first = 0;
    args.count = pieceCount;
    thread.kernel->run(args);
  }
  if (thread.easi != nullptr && std::has_single_bit(++thread.calls)) {
    impl_->compareWithEasi(thread, time, points, count, values);
  }
}

} // namespace seissol::physics
