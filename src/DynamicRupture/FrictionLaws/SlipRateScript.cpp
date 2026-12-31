// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SlipRateScript.h"

#include "Expr/Backend.h"
#include "Expr/Binding.h"
#include "Expr/Cost.h"
#include "Expr/Ir.h"
#include "Expr/Program.h"
#include "Expr/Rewrite.h"
#include "Memory/MemoryAllocator.h"
#include "Parallel/OpenMP.h"
#include "Physics/ScriptScope.h"
#include "Reader/Datafield/Grid.h"
#include "Reader/Scripting/DataTable.h"
#include "Reader/Scripting/ReaderBuilder.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Kernels/DeviceAux/TimePointsAux.h"
#endif

namespace seissol::dr::friction_law {

namespace {

using expr::Fn;
using expr::NodeId;
using reader::scripting::DataTable;
using reader::scripting::DataType;
using reader::scripting::Direction;

constexpr const char* SlipStrike = "slip_strike";
constexpr const char* SlipDip = "slip_dip";
constexpr const char* SlipRateStrike = "slip_rate_strike";
constexpr const char* SlipRateDip = "slip_rate_dip";

bool readsInput(const expr::Program& program, const std::string& name) {
  return std::any_of(program.inputs().begin(),
                     program.inputs().end(),
                     [&](const expr::VarSpec& input) { return input.name == name; });
}

/// The number of points a host kernel evaluates per call.
constexpr std::size_t Capacity = 1024;

std::size_t elementSize(DataType type) {
  return type == DataType::F32 ? sizeof(float) : sizeof(double);
}

} // namespace

SlipRateScript::SlipRateScript(const std::string& path, const physics::ProgramFilter& filter)
    : path_(path) {
  std::string reason;
  const auto read = reader::scripting::buildProgram(path, &reason);
  if (!read.has_value()) {
    logError() << "imposed slip rates: the script" << path << "cannot be used --" << reason
               << "; it is an sderiv module or a Lua model.";
  }
  const auto& script = read.value();
  try {
    *this = SlipRateScript(filter ? filter(script) : script, path);
  } catch (const std::invalid_argument& error) {
    logError() << "imposed slip rates:" << error.what();
  }
  if (cumulative_ && !readsInput(script, Time)) {
    logWarning() << "imposed slip rates: the slip of" << path
                 << "does not depend on the time t, so nothing slips.";
  }
}

SlipRateScript::SlipRateScript(const expr::Program& script, const std::string& path) : path_(path) {
  const auto rootOf = [&](const char* name) -> std::optional<NodeId> {
    for (std::size_t i = 0; i < script.outputs().size(); ++i) {
      if (script.outputs()[i].name == name) {
        return script.roots()[i];
      }
    }
    return std::nullopt;
  };
  for (const auto& output : script.outputs()) {
    const auto& name = output.name;
    if (name != SlipStrike && name != SlipDip && name != SlipRateStrike && name != SlipRateDip) {
      std::string message = "the script ";
      message += path;
      message += " gives `";
      message += name;
      message += "`; a slip rate script gives slip_strike and slip_dip, or slip_rate_strike and "
                 "slip_rate_dip";
      throw std::invalid_argument(message);
    }
  }
  const auto slipStrike = rootOf(SlipStrike);
  const auto slipDip = rootOf(SlipDip);
  const auto rateStrike = rootOf(SlipRateStrike);
  const auto rateDip = rootOf(SlipRateDip);
  if (slipStrike.has_value() && slipDip.has_value() && !rateStrike.has_value() &&
      !rateDip.has_value()) {
    cumulative_ = true;
  } else if (rateStrike.has_value() && rateDip.has_value() && !slipStrike.has_value() &&
             !slipDip.has_value()) {
    cumulative_ = false;
  } else {
    throw std::invalid_argument("the script " + path +
                                " gives neither both of slip_strike and slip_dip nor both of "
                                "slip_rate_strike and slip_rate_dip");
  }
  if (!script.state().empty()) {
    throw std::invalid_argument("the script " + path +
                                " keeps state, which the slip at a point and time cannot");
  }
  if (!script.matrices().empty() || !script.blocks().empty()) {
    throw std::invalid_argument("the script " + path + " reads contractions");
  }

  expr::Program program;
  program.arena() = script.arena();
  program.setComputeType(script.computeType());
  for (const auto& grid : script.grids()) {
    program.internGrid(grid);
  }
  for (const auto& input : script.inputs()) {
    program.addInput(input.name, input.type);
  }
  auto& arena = program.arena();

  NodeId strike = cumulative_ ? *slipStrike : *rateStrike;
  NodeId dip = cumulative_ ? *slipDip : *rateDip;
  if (cumulative_) {
    // the increment over the sub-step, from its start to its end t, divided by its length
    NodeId strikeStart = strike;
    NodeId dipStart = dip;
    if (readsInput(script, Time)) {
      program.addInput(StartTime, DataType::F64);
      const NodeId start = arena.field(StartTime);
      const int time = arena.findChannel(Time);
      const std::unordered_map<int, NodeId> replacements{{time, start}};
      std::unordered_map<NodeId, NodeId> memo;
      strikeStart = expr::replaceChannels(arena, strike, replacements, memo);
      dipStart = expr::replaceChannels(arena, dip, replacements, memo);
      // a check that reads the time has to hold at the start as well, as the slip there does
      for (auto check : script.checks()) {
        const NodeId atStart = expr::replaceChannels(arena, check.root, replacements, memo);
        if (atStart != check.root) {
          check.names.emplace(StartTime, Time);
          program.addCheckOf(script, check, atStart);
        }
      }
    }
    if (!readsInput(script, TimeStep)) {
      program.addInput(TimeStep, DataType::F64);
    }
    const NodeId length = arena.field(TimeStep);
    strike = arena.pw(Fn::Div, arena.pw(Fn::Sub, strike, strikeStart), length);
    dip = arena.pw(Fn::Div, arena.pw(Fn::Sub, dip, dipStart), length);
  }

  program.addChecksOf(script);
  if (!script.checks().empty()) {
    // where and when a point does not meet a check, for the message
    for (const char* name : {"x", "y", "z", Time}) {
      if (!readsInput(program, name)) {
        program.addInput(name, DataType::F64);
      }
    }
  }

  // from strike and dip into the directions of the face, as FL 33 rotates its slip
  program.addInput(RotationCos, DataType::F64);
  program.addInput(RotationSin, DataType::F64);
  const NodeId cos = arena.field(RotationCos);
  const NodeId sin = arena.field(RotationSin);
  const NodeId rate1 =
      arena.pw(Fn::Add, arena.pw(Fn::Mul, cos, strike), arena.pw(Fn::Mul, sin, dip));
  const NodeId rate2 =
      arena.pw(Fn::Sub, arena.pw(Fn::Mul, cos, dip), arena.pw(Fn::Mul, sin, strike));
  program.addOutput(Output1, DataType::F64, rate1);
  program.addOutput(Output2, DataType::F64, rate2);
  expr::validate(program);

  for (const auto& input : program.inputs()) {
    const auto& name = input.name;
    if (name == Time || name == TimeStep || name == StartTime) {
      continue;
    }
    rowNames_.push_back(name);
    if (name == "x") {
      rowKinds_.push_back(Row::X);
    } else if (name == "y") {
      rowKinds_.push_back(Row::Y);
    } else if (name == "z") {
      rowKinds_.push_back(Row::Z);
    } else if (name == "sim") {
      rowKinds_.push_back(Row::Simulation);
    } else if (name == RotationCos) {
      rowKinds_.push_back(Row::Cos);
    } else if (name == RotationSin) {
      rowKinds_.push_back(Row::Sin);
    } else {
      rowKinds_.push_back(Row::Parameter);
    }
  }
  program_ = std::move(program);
}

struct SlipRateEvaluator::Impl {
  /// What an input of the program reads: a row, or a time of the sub-step.
  enum class Input : std::uint8_t { Row, End, Length, Start };

  /// The arrays of the layer as the program reads and writes them, a point of the layer per point
  /// of the table.
  struct Columns {
    std::unique_ptr<DataTable> table;
    std::unique_ptr<expr::Binding> binding;
  };

  /// A kernel over the points of some Columns, with the bases of a call, which move to a sub-step.
  struct Kernel {
    std::unique_ptr<expr::Kernel> kernel;
    std::vector<const void*> inputs;
    std::vector<void*> outputs;
  };

  std::shared_ptr<const SlipRateScript> script;
  /// the program of the script, in the compute type of this evaluator
  expr::Program program;
  DataType slipRateType{DataType::F64};
  std::size_t timeSteps{0};
  std::size_t points{0};
  LayerData host;
  LayerData device;

  std::vector<Input> inputKinds;
  std::vector<std::size_t> inputRows;

  /// End, length and start of the sub-steps of the current step.
  std::vector<double> ends;
  std::vector<double> lengths;
  std::vector<double> starts;

  /// those of the kernels of all threads
  Columns hostColumns;
  std::vector<Kernel> hostKernels;
  Columns deviceColumns;
  Kernel deviceKernel;
  bool deviceTried{false};

  /// The starts of the sub-steps of the current step on the device, and then their ends, which
  /// the device kernel reads (see evaluate()).
  memory::MemkindArray<double> deviceTimes{memory::Memkind::DeviceGlobalMemory};

  /// The columns of the arrays of `data`; a call moves their bases. With `times`, a kernel reads
  /// the start and the end of a sub-step from there, where it runs; otherwise, they are passed by
  /// value.
  [[nodiscard]] Columns makeColumns(const LayerData& data, const double* times = nullptr) const {
    auto table = std::make_unique<DataTable>(points);
    for (std::size_t i = 0; i < program.inputs().size(); ++i) {
      const auto& name = program.inputs()[i].name;
      if (inputKinds[i] == Input::Row) {
        table->bindViewConst<double>(
            name, Direction::In, data.parameters + inputRows[i] * points, 1);
      } else if (times != nullptr && inputKinds[i] != Input::Length) {
        // the same at all points
        table->bindViewConst<double>(name, Direction::In, times, 0);
      } else {
        table->bindConstant<double>(name, 0.0);
      }
    }
    for (std::size_t d = 0; d < 2; ++d) {
      const char* name = d == 0 ? SlipRateScript::Output1 : SlipRateScript::Output2;
      if (slipRateType == DataType::F32) {
        table->bindView<float>(
            name, Direction::Out, static_cast<float*>(data.slipRates) + d * points);
      } else {
        table->bindView<double>(
            name, Direction::Out, static_cast<double*>(data.slipRates) + d * points);
      }
    }
    auto binding = std::make_unique<expr::Binding>(expr::Binding::bind(program, *table));
    return Columns{.table = std::move(table), .binding = std::move(binding)};
  }

  /// The bases of the calls for sub-step `step` over points of `data`; with `times`, the start and
  /// the end of the sub-step are read from there (see makeColumns()).
  void setBases(Kernel& kernel,
                const LayerData& data,
                std::size_t step,
                const double* times = nullptr) const {
    for (std::size_t i = 0; i < inputKinds.size(); ++i) {
      switch (inputKinds[i]) {
      case Input::Row:
        kernel.inputs[i] = data.parameters + inputRows[i] * points;
        break;
      case Input::End:
        kernel.inputs[i] = times != nullptr ? times + timeSteps + step : &ends[step];
        break;
      case Input::Length:
        kernel.inputs[i] = &lengths[step];
        break;
      case Input::Start:
        kernel.inputs[i] = times != nullptr ? times + step : &starts[step];
        break;
      }
    }
    const std::size_t width = elementSize(slipRateType);
    for (std::size_t d = 0; d < 2; ++d) {
      kernel.outputs[d] = static_cast<char*>(data.slipRates) + (2 * step + d) * points * width;
    }
  }

  static void run(Kernel& kernel, std::size_t first, std::size_t count, void* stream) {
    expr::KernelArgs args;
    args.inputs = kernel.inputs.data();
    args.inputCount = kernel.inputs.size();
    args.outputs = kernel.outputs.data();
    args.outputCount = kernel.outputs.size();
    args.first = first;
    args.count = count;
    args.stream = stream;
    // to another sub-step, of the same points
    args.fixedPoints = true;
    kernel.kernel->run(args);
  }

  /// One kernel per thread.
  void prepareHost() {
    const std::size_t threads = std::max<std::size_t>(1, seissol::OpenMP::threadCount());
    if (hostKernels.size() >= threads) {
      return;
    }
    if (hostColumns.binding == nullptr) {
      hostColumns = makeColumns(host);
    }
    expr::BackendOptions options;
    options.preferred =
        hostKernels.empty() ? expr::BackendKind::RtcCpu : hostKernels.front().kernel->kind();
    options.quiet = !hostKernels.empty();
    const std::size_t made = hostKernels.size();
    hostKernels.resize(threads);
    for (std::size_t i = made; i < threads; ++i) {
      auto& kernel = hostKernels[i];
      kernel.kernel = expr::makeKernel(
          program, *hostColumns.binding, reader::datafield::sharedGridStore(), options);
      kernel.kernel->precompute(*hostColumns.table);
      kernel.inputs.resize(inputKinds.size());
      kernel.outputs.resize(2);
      // the first kernel says how it went; the others follow it quietly
      options.preferred = kernel.kernel->kind();
      options.quiet = true;
    }
  }

  void evaluateHost() {
    prepareHost();
    const std::size_t chunks = (points + Capacity - 1) / Capacity;
#pragma omp parallel for schedule(static)
    for (std::size_t chunk = 0; chunk < chunks; ++chunk) {
      auto& kernel = hostKernels[seissol::OpenMP::threadId()];
      const std::size_t first = chunk * Capacity;
      const std::size_t count = std::min(Capacity, points - first);
      for (std::size_t step = 0; step < timeSteps; ++step) {
        setBases(kernel, host, step);
        run(kernel, first, count, nullptr);
      }
    }
  }

  /// Whether a kernel runs on the device; tried once.
  bool prepareDevice(void* stream) {
    if (deviceTried) {
      return deviceKernel.kernel != nullptr;
    }
    deviceTried = true;
    const auto backend = expr::deviceBackendOfBuild();
    if (backend == expr::BackendKind::RtcCpu) {
      return false;
    }
    deviceTimes = memory::MemkindArray<double>(2 * timeSteps, memory::Memkind::DeviceGlobalMemory);
    auto columns = makeColumns(device, deviceTimes.data());
    expr::BackendOptions options;
    options.preferred = backend;
    options.deviceQueue = stream;
    auto kernel =
        expr::makeKernel(program, *columns.binding, reader::datafield::sharedGridStore(), options);
    if (kernel->kind() != backend) {
      logWarning() << "imposed slip rates: the script" << script->path()
                   << "is evaluated on the host, and its slip rates are copied to the device.";
      return false;
    }
    kernel->precompute(*columns.table);
    deviceColumns = std::move(columns);
    deviceKernel.kernel = std::move(kernel);
    deviceKernel.inputs.resize(inputKinds.size());
    deviceKernel.outputs.resize(2);
    return true;
  }
};

SlipRateEvaluator::SlipRateEvaluator(std::shared_ptr<const SlipRateScript> script,
                                     DataType slipRateType,
                                     std::size_t timeSteps)
    : impl_(std::make_unique<Impl>()) {
  impl_->script = std::move(script);
  impl_->slipRateType = slipRateType;
  impl_->timeSteps = timeSteps;
  // The rates of a script that gives them follow the precision of the slip rates of the friction
  // law. The rates of one that gives the slip are differences of it over a sub-step, which binary32
  // would cancel to a few bits: they are computed in binary64.
  impl_->program = impl_->script->program();
  impl_->program.setComputeType(impl_->script->cumulative() ? expr::ComputeType::F64
                                                            : expr::stepComputeType(slipRateType));
  const auto& program = impl_->program;
  const auto& rowNames = impl_->script->rowNames();
  for (const auto& input : program.inputs()) {
    const auto& name = input.name;
    if (name == SlipRateScript::Time) {
      impl_->inputKinds.push_back(Impl::Input::End);
    } else if (name == SlipRateScript::TimeStep) {
      impl_->inputKinds.push_back(Impl::Input::Length);
    } else if (name == SlipRateScript::StartTime) {
      impl_->inputKinds.push_back(Impl::Input::Start);
    } else {
      impl_->inputKinds.push_back(Impl::Input::Row);
    }
    const auto row = std::ranges::find(rowNames, name);
    impl_->inputRows.push_back(static_cast<std::size_t>(row - rowNames.begin()));
  }
  impl_->ends.resize(timeSteps);
  impl_->lengths.resize(timeSteps);
  impl_->starts.resize(timeSteps);
  // on every rank, as all scripts are loaded (see the class)
  static_cast<void>(expr::internGrids(program, reader::datafield::sharedGridStore()));
}

SlipRateEvaluator::~SlipRateEvaluator() = default;

void SlipRateEvaluator::setLayer(std::size_t points,
                                 const LayerData& host,
                                 const LayerData& device) {
  impl_->points = points;
  impl_->host = host;
  impl_->device = device;
  impl_->hostKernels.clear();
  impl_->hostColumns = Impl::Columns{};
  impl_->deviceKernel = Impl::Kernel{};
  impl_->deviceColumns = Impl::Columns{};
  impl_->deviceTried = false;
}

std::uint64_t SlipRateEvaluator::flopsPerPoint() const {
  return expr::flopsPerPoint(impl_->program);
}

void SlipRateEvaluator::prepareHost() {
  if (impl_->points > 0) {
    impl_->prepareHost();
  }
}

bool SlipRateEvaluator::prepareDevice(void* stream) {
  return impl_->points == 0 || impl_->prepareDevice(stream);
}

bool SlipRateEvaluator::evaluate(double startTime,
                                 const std::vector<double>& deltaT,
                                 void* stream,
                                 bool onDevice,
                                 [[maybe_unused]] const double* clock) {
  auto& impl = *impl_;
  if (impl.points == 0) {
    return true;
  }
  if (deltaT.size() < impl.timeSteps) {
    logError() << "imposed slip rates: a step of" << deltaT.size() << "sub-steps, expected"
               << impl.timeSteps;
  }
  // the start of a sub-step is the very end of the previous one, so that the increments of the
  // slip add up to it exactly
  double time = startTime;
  for (std::size_t step = 0; step < impl.timeSteps; ++step) {
    impl.starts[step] = time;
    impl.lengths[step] = deltaT[step];
    time += deltaT[step];
    impl.ends[step] = time;
  }

  if (onDevice && impl.prepareDevice(stream)) {
    // the starts and the ends of the sub-steps, where the kernels read them: from the clock on the
    // device if there is one, so that a replay of the work of a step evaluates the script at the
    // time of the step it runs in; the offsets into the step depend on its width alone
#ifdef ACL_DEVICE
    if (clock != nullptr) {
      if (2 * impl.timeSteps > kernels::timepoints::MaxTimeOffsets) {
        logError() << "imposed slip rates: a step of" << impl.timeSteps
                   << "sub-steps has more times than the device computes from its clock.";
      }
      kernels::timepoints::TimeOffsets offsets;
      offsets.count = 2 * impl.timeSteps;
      double offset = 0;
      for (std::size_t step = 0; step < impl.timeSteps; ++step) {
        offsets.values[step] = offset;
        offset += deltaT[step];
        offsets.values[impl.timeSteps + step] = offset;
      }
      kernels::timepoints::timePoints(clock, offsets, impl.deviceTimes.data(), stream);
    } else
#endif
    {
      // without a clock, from the host (which a replay of a recorded step does not see)
      std::vector<double> hostTimes(impl.starts);
      hostTimes.insert(hostTimes.end(), impl.ends.begin(), impl.ends.end());
      impl.deviceTimes.copyFrom(hostTimes);
    }
    const double* times = impl.deviceTimes.data();
    for (std::size_t step = 0; step < impl.timeSteps; ++step) {
      impl.setBases(impl.deviceKernel, impl.device, step, times);
      Impl::run(impl.deviceKernel, 0, impl.points, stream);
    }
    return true;
  }
  impl.evaluateHost();
  return false;
}

} // namespace seissol::dr::friction_law
