// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Proxy.h"

#include "Alignment.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Json.h"
#include "Core/Monitoring/Energy/Discovery.h"
#include "Core/Monitoring/Energy/Sensor.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/MPI.h"
#include "Simulation/Bench/Cycles.h"
#include "Simulation/Bench/LoopBench.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <memory>
#include <mpi.h>
#include <optional>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <utils/env.h>
#include <utils/stringutils.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::proxy {

namespace {

using KernelName = std::pair<Kernel, std::string_view>;

/// the kernels by their names, in the order the help lists them
constexpr std::array<KernelName, 11> KernelNames{{
    {Kernel::All, "all"},
    {Kernel::AllDR, "all_dr"},
    {Kernel::Local, "local"},
    {Kernel::Neighbor, "neigh"},
    {Kernel::NeighborDR, "neigh_dr"},
    {Kernel::GodunovDR, "godunov_dr"},
    {Kernel::Ader, "ader"},
    {Kernel::LocalWOAder, "localwoader"},
    {Kernel::Plasticity, "plast"},
    {Kernel::PlasticityYield, "plast_yield"},
    {Kernel::FrictionLaw, "fl"},
}};

/// the friction laws the proxy has parameters for, and those of them with thermal pressurization,
/// with the dilatancy and the flow of the shear zone (rate and state), with faults that open, and
/// with the regularization after Prakash and Clifton
constexpr std::array<std::uint32_t, 11> FrictionLawTypes{0, 3, 4, 6, 7, 16, 33, 34, 35, 103, 1058};
constexpr std::array<std::uint32_t, 6> ThermalPressurizationTypes{3, 4, 6, 7, 16, 103};
constexpr std::array<std::uint32_t, 4> RateAndStateTypes{3, 4, 7, 103};
constexpr std::array<std::uint32_t, 5> OpeningTypes{3, 4, 7, 16, 103};
constexpr std::array<std::uint32_t, 7> RegularizedTypes{3, 4, 6, 7, 16, 103, 1058};

/// Whether only the kernel mode runs `kernel`: a part of the loops of a cluster.
constexpr auto kernelModeOnly(Kernel kernel) -> bool {
  return kernel == Kernel::Ader || kernel == Kernel::LocalWOAder || kernel == Kernel::Plasticity ||
         kernel == Kernel::PlasticityYield || kernel == Kernel::FrictionLaw;
}

/// The entry of KernelNames that `matches`; nullptr if there is none.
template <typename F>
auto findKernel(const F& matches) -> const KernelName* {
  for (const auto& entry : KernelNames) {
    if (matches(entry)) {
      return &entry;
    }
  }
  return nullptr;
}

auto makeBench(const ProxyConfig& config) -> std::unique_ptr<LoopBench> {
  checkConfig(config);
  // a real mesh layer gives the number of cells
  const auto meshLayer = config.layer.empty() ? nullptr : readProxyLayer(config.layer);
  const BenchSetup setup{.config = config.config,
                         .cells = meshLayer != nullptr ? meshLayer->neighbors.size() : config.cells,
                         .dynamicRupture = needsDynamicRupture(config.kernels),
                         .plasticity = cellPlasticity(config),
                         .frictionLaw = config.frictionLaw,
                         .executor = config.executor,
                         .meshLayer = meshLayer};
  return makeLoopBench(config.mode, setup);
}

/// The work of one step of the kernels of `config`.
auto stepEstimate(const LoopBench& bench, const ProxyConfig& config) -> PerformanceEstimate {
  PerformanceEstimate estimate{};
  for (const auto kernel : config.kernels) {
    estimate += bench.estimate(kernel);
  }
  return estimate;
}

//! @brief The sensors of the node, and what they read at the start of the run.
struct EnergyMeasurement {
  std::vector<std::unique_ptr<monitoring::energy::Sensor>> sensors;
  std::vector<std::optional<monitoring::energy::EnergyReading>> start;
};

/**
 * @brief Starts to measure the energy of the node, if @p measure is set (in the engine mode, the
 * first rank of each node measures it for all ranks on it).
 */
auto startEnergy(bool measure) -> EnergyMeasurement {
  EnergyMeasurement measurement;
  if (measure && utils::Env("SEISSOL_").get<bool>("ENERGY", true)) {
    measurement.sensors = monitoring::energy::nodeSensors("/");
  }
  for (auto& sensor : measurement.sensors) {
    measurement.start.push_back(sensor->read());
  }
  return measurement;
}

/**
 * @brief Puts the energy since startEnergy() into @p output , over @p time seconds of the run; with
 * @p acrossNodes (the engine mode; collective), the sum over the nodes, of the parts that all nodes
 * measure.
 *
 * A part whose sensors share a clock that did not advance during the run is not counted: the run
 * was too short for them to update.
 */
void endEnergy(EnergyMeasurement& measurement,
               double time,
               double nonzeroFlops,
               double hardwareFlops,
               bool acrossNodes,
               ProxyOutput& output) {
  using monitoring::energy::Part;
  constexpr std::array<Part, 5> Parts{
      Part::Node, Part::Cpu, Part::Memory, Part::Accelerators, Part::Devices};
  // two spans of the clocks of sensors closer than this, in seconds, are the same
  constexpr double SameTime = 1e-6;
  std::array<std::optional<double>, Parts.size()> joules{};
  // the span of the clock of the sensors of a part, if they all have the same, as the files of the
  // HPE Cray counters have
  std::array<std::optional<double>, Parts.size()> seconds{};
  std::array<bool, Parts.size()> shared{};
  shared.fill(true);
  for (std::size_t i = 0; i < measurement.sensors.size(); ++i) {
    const auto end = measurement.sensors[i]->read();
    const auto& start = measurement.start[i];
    if (!start.has_value() || !end.has_value()) {
      continue;
    }
    for (std::size_t part = 0; part < Parts.size(); ++part) {
      if (measurement.sensors[i]->part() != Parts[part]) {
        continue;
      }
      joules[part] = joules[part].value_or(0.0) + end.value().joules - start.value().joules;
      if (!start.value().seconds.has_value() || !end.value().seconds.has_value()) {
        shared[part] = false;
        continue;
      }
      const double span = end.value().seconds.value() - start.value().seconds.value();
      if (seconds[part].has_value() && std::abs(seconds[part].value() - span) > SameTime) {
        shared[part] = false;
      }
      seconds[part] = span;
    }
  }
  // a part whose sensors share a clock takes its power over it, and is not counted if they did
  // not update during the run, which was too short then
  std::array<int, Parts.size()> counted{};
  std::array<double, Parts.size()> energy{};
  std::array<double, Parts.size()> power{};
  for (std::size_t part = 0; part < Parts.size(); ++part) {
    const bool clocked = shared[part] && seconds[part].has_value();
    counted[part] = joules[part].has_value() && (!clocked || seconds[part].value() > 0.0) ? 1 : 0;
    if (counted[part] != 0) {
      const double span = clocked ? seconds[part].value() : time;
      energy[part] = joules[part].value();
      power[part] = span > 0.0 ? energy[part] / span : 0.0;
    }
  }
  if (acrossNodes) {
    // the first rank of each node measured it: a part counts where all of them counted it
    if (Mpi::mpi.sharedMemMpiRank() != 0) {
      counted.fill(1);
    }
    Mpi::mpi.allreduceContainer(counted, MPI_MIN);
    Mpi::mpi.allreduceContainer(energy, MPI_SUM);
    Mpi::mpi.allreduceContainer(power, MPI_SUM);
  }
  for (std::size_t part = 0; part < Parts.size(); ++part) {
    if (counted[part] != 0) {
      output.partJoules.emplace_back(monitoring::energy::partName(Parts[part]), energy[part]);
    }
  }
  // the basis, as in the run summary: the whole node, else the sum of its CPUs, memory and GPUs
  // (energy::basisParts), with the sum of their powers
  const auto index = [&](Part part) {
    return static_cast<std::size_t>(std::ranges::find(Parts, part) - Parts.begin());
  };
  const auto parts = monitoring::energy::basisParts([&](Part part) {
    const auto i = index(part);
    return counted[i] != 0 && energy[i] > 0.0;
  });
  if (parts.empty()) {
    return;
  }
  std::string basis;
  double total = 0.0;
  double watts = 0.0;
  for (const auto part : parts) {
    const auto i = index(part);
    basis += (basis.empty() ? "" : "+") + std::string(monitoring::energy::partName(part));
    total += energy[i];
    watts += power[i];
  }
  output.energyBasis = basis;
  output.joules = total;
  output.watts = watts;
  output.nonZeroGFlopPerJoule = nonzeroFlops * 1.e-9 / total;
  output.hardwareGFlopPerJoule = hardwareFlops * 1.e-9 / total;
}

} // namespace

auto Aux::kernel2str(const std::vector<Kernel>& kernels) -> std::string {
  std::string output;
  for (std::size_t i = 0; i < kernels.size(); ++i) {
    if (i > 0) {
      output += ',';
    }
    const auto* entry =
        findKernel([&](const KernelName& candidate) { return candidate.first == kernels[i]; });
    if (entry == nullptr) {
      throw std::runtime_error("Unknown kernel type");
    }
    output += entry->second;
  }
  return output;
}

auto Aux::str2kernel(const std::string& kernelStr) -> std::vector<Kernel> {
  auto parts = utils::StringUtils::split(kernelStr, ',');
  for (auto& part : parts) {
    utils::StringUtils::trim(part);
  }

  std::vector<Kernel> kernels(parts.size());
  for (std::size_t i = 0; i < parts.size(); ++i) {
    const auto* entry =
        findKernel([&](const KernelName& candidate) { return candidate.second == parts[i]; });
    if (entry == nullptr) {
      throw std::runtime_error("Unknown kernel string: " + parts[i]);
    }
    kernels[i] = entry->first;
  }

  return kernels;
}

auto Aux::mode2str(Mode mode) -> std::string_view {
  switch (mode) {
  case Mode::Cluster:
    return "cluster";
  case Mode::Engine:
    return "engine";
  case Mode::Kernel:
    break;
  }
  return "kernel";
}

auto Aux::str2frictionLaw(const std::string& frictionLawStr) -> FrictionLaw {
  FrictionLaw frictionLaw{};
  std::string number = frictionLawStr;
  const auto takeSuffix = [&](const std::string& suffix) {
    const bool found = number.ends_with(suffix);
    if (found) {
      number.resize(number.size() - suffix.size());
    }
    return found;
  };
  frictionLaw.prakashClifton = takeSuffix("pc");
  frictionLaw.opening = takeSuffix("open");
  frictionLaw.viscousFlow = takeSuffix("flow");
  frictionLaw.dilatancy = takeSuffix("dil");
  frictionLaw.thermalPressurization = takeSuffix("tp");
  if (number.empty() || !std::ranges::all_of(number, [](char c) { return c >= '0' && c <= '9'; })) {
    throw std::runtime_error("Unknown friction law: " + frictionLawStr);
  }
  frictionLaw.type = static_cast<std::uint32_t>(std::stoul(number));
  return frictionLaw;
}

auto Aux::frictionLaw2str(FrictionLaw frictionLaw) -> std::string {
  return std::to_string(frictionLaw.type) + (frictionLaw.thermalPressurization ? "tp" : "") +
         (frictionLaw.dilatancy ? "dil" : "") + (frictionLaw.viscousFlow ? "flow" : "") +
         (frictionLaw.opening ? "open" : "") + (frictionLaw.prakashClifton ? "pc" : "");
}

auto Aux::getAllowedKernels() -> std::vector<std::string> {
  std::vector<std::string> kernels{};
  kernels.reserve(KernelNames.size());
  for (const auto& [kernel, name] : KernelNames) {
    kernels.emplace_back(name);
  }
  return kernels;
}

void Aux::writeOutput(std::ostream& stream,
                      const ProxyOutput& output,
                      const std::string& kernelStr,
                      OutputFormat format) {
  if (format == OutputFormat::Plain) {
    stream << "=================================================\n";
    stream << "===            PERFORMANCE SUMMARY            ===\n";
    stream << "=================================================\n";
    stream << "seissol proxy mode                  : " << kernelStr << '\n';
    stream << "loops run as                        : " << output.mode << '\n';
    stream << "friction law                        : " << output.frictionLaw << '\n';
    stream << "time for seissol proxy              : " << output.time << '\n';
    stream << "cycles                              : " << output.cycles << '\n';
    stream << '\n';
    stream << "GFLOP (libxsmm)                     : " << output.libxsmmNumTotalGFlop << '\n';
    stream << "GFLOP (pspamm)                      : " << output.pspammNumTotalGFlop << '\n';
    stream << "GFLOP (libxsmm + pspamm)            : " << output.libxsmmAndpspammNumTotalGFlop
           << '\n';
    stream << "GFLOP (non-zero) for seissol proxy  : " << output.actualNonZeroGFlop << '\n';
    stream << "GFLOP (hardware) for seissol proxy  : " << output.actualHardwareGFlop << '\n';
    stream << "GiB (estimate) for seissol proxy    : " << output.gib << '\n';
    stream << "GiB (kernels) for seissol proxy     : " << output.kernelGib << '\n';
    stream << '\n';
    stream << "FLOPS/cycle (non-zero)              : " << output.nonZeroFlopPerCycle << '\n';
    stream << "FLOPS/cycle (hardware)              : " << output.hardwareFlopPerCycle << '\n';
    stream << "Bytes/cycle (estimate)              : " << output.bytesPerCycle << '\n';
    stream << "Bytes/cycle (kernel)                : " << output.kernelBytesPerCycle << '\n';
    stream << '\n';
    stream << "GFLOPS (non-zero) for seissol proxy : " << output.nonZeroGFlops << '\n';
    stream << "GFLOPS (hardware) for seissol proxy : " << output.hardwareGFlops << '\n';
    stream << "GiB/s (estimate) for seissol proxy  : " << output.gibPerSecond << '\n';
    stream << "GiB/s (kernel) for seissol proxy    : " << output.kernelGibPerSecond << '\n';
    stream << '\n';
    if (output.partJoules.empty()) {
      stream << "energy                              : not measured\n";
    }
    for (const auto& [part, joules] : output.partJoules) {
      stream << "energy (" << part << ") [J]" << std::string(23 - part.size(), ' ') << ": "
             << joules << '\n';
    }
    if (output.energyBasis != "none") {
      // the basis may be a sum of parts, e.g. cpu+devices
      const auto padding = std::max<std::size_t>(24, output.energyBasis.size() + 1);
      stream << "power (" << output.energyBasis << ") [W]"
             << std::string(padding - output.energyBasis.size(), ' ') << ": " << output.watts
             << '\n';
      stream << "GFLOP/J (non-zero)                  : " << output.nonZeroGFlopPerJoule << '\n';
      stream << "GFLOP/J (hardware)                  : " << output.hardwareGFlopPerJoule << '\n';
    }
    stream << "=================================================\n";
    stream << '\n';
  } else {
    // Written for machine consumption, on one line. No non-finite value may reach it: JSON has no
    // spelling for those, and the readers expect a number for every field. runProxy keeps every
    // field finite; this is the second line of defence.
    const auto finite = [](double value) { return std::isfinite(value) ? value : 0.0; };
    json::Value document;
    document["name"] = kernelStr;
    document["cycle-source"] = output.cycleSource;
    document["mode"] = output.mode;
    document["friction-law"] = output.frictionLaw;
    document["time"] = finite(output.time);
    document["cycles"] = finite(static_cast<double>(output.cycles));
    document["gflop-libxsmm"] = finite(output.libxsmmNumTotalGFlop);
    document["gflop-pspamm"] = finite(output.pspammNumTotalGFlop);
    document["gflop-libxsmm-pspamm"] = finite(output.libxsmmAndpspammNumTotalGFlop);
    document["gflop-nz"] = finite(output.actualNonZeroGFlop);
    document["gflop-hw"] = finite(output.actualHardwareGFlop);
    document["gib"] = finite(output.gib);
    document["gib-kernel"] = finite(output.kernelGib);
    document["gflopcycle-nz"] = finite(output.nonZeroFlopPerCycle);
    document["gflopcycle-hw"] = finite(output.hardwareFlopPerCycle);
    document["gibcycle"] = finite(output.bytesPerCycle);
    document["gibcycle-kernel"] = finite(output.kernelBytesPerCycle);
    document["gflops-nz"] = finite(output.nonZeroGFlops);
    document["gflops-hw"] = finite(output.hardwareGFlops);
    document["gibs"] = finite(output.gibPerSecond);
    document["gibs-kernel"] = finite(output.kernelGibPerSecond);
    // zero where the node measures no energy, which energy-basis says
    document["energy-basis"] = output.energyBasis;
    document["joules"] = finite(output.joules);
    document["watts"] = finite(output.watts);
    document["gflopj-nz"] = finite(output.nonZeroGFlopPerJoule);
    document["gflopj-hw"] = finite(output.hardwareGFlopPerJoule);
    // the energy of every part of the node that it measures: the basis is the node or a sum of them
    auto& parts = document["energy-parts"] = json::Value::object();
    for (const auto& [part, joules] : output.partJoules) {
      parts[part] = finite(joules);
    }
    stream << document.dump(-1) << '\n';
  }
}

void Aux::displayOutput(const ProxyOutput& output, const std::string& kernelStr) {
  writeOutput(std::cout, output, kernelStr, OutputFormat::Plain);
}

auto needsDynamicRupture(const std::vector<Kernel>& kernels) -> bool {
  return std::ranges::any_of(kernels, [](Kernel kernel) {
    return kernel == Kernel::AllDR || kernel == Kernel::NeighborDR || kernel == Kernel::GodunovDR ||
           kernel == Kernel::FrictionLaw;
  });
}

auto cellPlasticity(const ProxyConfig& config) -> CellPlasticity {
  if (config.mode == Mode::Cluster) {
    return config.plasticity;
  }
  for (const auto kernel : config.kernels) {
    if (kernel == Kernel::Plasticity) {
      return CellPlasticity::Elastic;
    }
    if (kernel == Kernel::PlasticityYield) {
      return CellPlasticity::Yield;
    }
  }
  return CellPlasticity::None;
}

void checkConfig(const ProxyConfig& config) {
  if (std::ranges::find(FrictionLawTypes, config.frictionLaw.type) == FrictionLawTypes.end()) {
    throw std::invalid_argument("The proxy has no parameters for the friction law " +
                                Aux::frictionLaw2str(config.frictionLaw) + ".");
  }
  if (config.frictionLaw.thermalPressurization &&
      std::ranges::find(ThermalPressurizationTypes, config.frictionLaw.type) ==
          ThermalPressurizationTypes.end()) {
    throw std::invalid_argument("Only the friction laws of rate and state (3, 4, 7, 103) and of "
                                "linear slip weakening (6, 16) have thermal pressurization.");
  }
  if ((config.frictionLaw.dilatancy || config.frictionLaw.viscousFlow) &&
      std::ranges::find(RateAndStateTypes, config.frictionLaw.type) == RateAndStateTypes.end()) {
    throw std::invalid_argument("Only the friction laws of rate and state (3, 4, 7, 103) have the "
                                "dilatancy and the flow of the shear zone.");
  }
  if (config.frictionLaw.viscousFlow && config.frictionLaw.prakashClifton) {
    throw std::invalid_argument("The flow of the shear zone and the regularization after Prakash "
                                "and Clifton do not go together.");
  }
  if (config.frictionLaw.opening &&
      std::ranges::find(OpeningTypes, config.frictionLaw.type) == OpeningTypes.end()) {
    throw std::invalid_argument(
        "Only faults with linear slip weakening (16) or with a friction law "
        "of rate and state (3, 4, 7, 103) open.");
  }
  if (config.frictionLaw.opening && config.frictionLaw.prakashClifton) {
    throw std::invalid_argument(
        "The opening of the faults and the regularization after Prakash and "
        "Clifton do not go together.");
  }
  if (config.frictionLaw.prakashClifton &&
      std::ranges::find(RegularizedTypes, config.frictionLaw.type) == RegularizedTypes.end()) {
    throw std::invalid_argument("Only the friction laws of rate and state (3, 4, 7, 103) and of "
                                "linear slip weakening (6, 16, 1058) have a strength to regularize "
                                "after Prakash and Clifton.");
  }
  if (!config.layer.empty() &&
      (config.mode == Mode::Engine || needsDynamicRupture(config.kernels))) {
    throw std::invalid_argument("A mesh layer runs the kernels without dynamic rupture, in the "
                                "kernel and the cluster mode.");
  }
  // the clusters of a GPU build compute on the device, and their halo goes through the buffers
  // there
  if (config.mode != Mode::Kernel &&
      config.executor != (isDeviceOn() ? Executor::Device : Executor::Host)) {
    throw std::invalid_argument("The cluster and the engine mode run on the device in a GPU build, "
                                "and on the host otherwise.");
  }
  if (config.mode == Mode::Engine) {
    if (config.kernels != std::vector<Kernel>{Kernel::All}) {
      throw std::invalid_argument("The engine mode runs whole time steps (the kernels all) only.");
    }
    if (config.plasticity != CellPlasticity::None ||
        config.frictionLaw.type != FrictionLaw{}.type) {
      throw std::invalid_argument(
          "The engine mode runs the wave propagation alone: no plasticity, no friction law.");
    }
    int initialized = 0;
    MPI_Initialized(&initialized);
    if (initialized == 0) {
      throw std::invalid_argument("The engine mode needs MPI, which the proxy app initializes.");
    }
    return;
  }
  if (config.mode == Mode::Cluster) {
    for (const auto kernel : config.kernels) {
      if (kernelModeOnly(kernel)) {
        throw std::invalid_argument("Only the kernel mode runs the kernel " +
                                    Aux::kernel2str({kernel}) + ".");
      }
    }
    return;
  }
  if (config.plasticity != CellPlasticity::None) {
    throw std::invalid_argument(
        "In the kernel mode, the kernels plast and plast_yield run the plasticity.");
  }
  const bool elastic =
      std::ranges::find(config.kernels, Kernel::Plasticity) != config.kernels.end();
  const bool yield =
      std::ranges::find(config.kernels, Kernel::PlasticityYield) != config.kernels.end();
  if (elastic && yield) {
    throw std::invalid_argument(
        "The kernels plast and plast_yield need cells of their own: run them one at a time.");
  }
}

auto estimateProxy(const ProxyConfig& config) -> PerformanceEstimate {
  return stepEstimate(*makeBench(config), config);
}

auto cellsWithinDeviceMemory(const ProxyConfig& config, [[maybe_unused]] double share)
    -> std::uint64_t {
#ifdef ACL_DEVICE
  // what the data of a cell take, from two small runs: some of the data do not grow with the cells
  constexpr std::uint64_t FewCells = 64;
  constexpr std::uint64_t MoreCells = 512;
  if (config.executor == Executor::Device && config.cells > MoreCells) {
    auto& api = device::DeviceInstance::instance().api();
    const auto memoryOf = [&](std::uint64_t cells) {
      auto smallConfig = config;
      smallConfig.cells = cells;
      const auto before = api.getCurrentlyOccupiedMem();
      const auto bench = makeBench(smallConfig);
      return static_cast<double>(api.getCurrentlyOccupiedMem() - before);
    };
    const auto perCell = (memoryOf(MoreCells) - memoryOf(FewCells)) / (MoreCells - FewCells);
    const auto available = share * static_cast<double>(api.getMaxAvailableMem());
    if (perCell * static_cast<double>(config.cells) > available) {
      return std::max(static_cast<std::uint64_t>(available / perCell), std::uint64_t{1});
    }
  }
#endif
  return config.cells;
}

auto runProxy(const ProxyConfig& config) -> ProxyOutput {
  if (config.verbose) {
    std::cerr << "Allocating fake data... ";
  }

  const auto bench = makeBench(config);

  if (config.verbose) {
    std::cerr << "...done" << '\n';
  }

  const auto runSteps = [&](std::size_t steps) {
    for (std::size_t step = 0; step < steps; ++step) {
      for (const auto kernel : config.kernels) {
        bench->run(kernel);
      }
    }
    bench->wait();
  };

  // init OpenMP and LLC
  runSteps(1);

  if (config.warmup > 0) {
    const auto warmupStart = std::chrono::steady_clock::now();
    while (std::chrono::duration<double>(std::chrono::steady_clock::now() - warmupStart).count() <
           config.warmup) {
      runSteps(10);
    }
  }

  // in the engine mode, the first rank of each node measures the energy of the node
  auto energy = startEnergy(config.mode != Mode::Engine || Mpi::mpi.sharedMemMpiRank() == 0);
  const auto startTime = std::chrono::steady_clock::now();
  const auto cyclesStart = readCycles();

  runSteps(config.timesteps);

  const auto cyclesEnd = readCycles();
  const auto endTime = std::chrono::steady_clock::now();
  double total = std::chrono::duration<double>(endTime - startTime).count();
  auto totalCycles = static_cast<double>(cyclesEnd - cyclesStart);
  auto libxsmmFlops = static_cast<double>(libxsmm_num_total_flops);
  auto pspammFlops = static_cast<double>(pspamm_num_total_flops);
  if (config.mode == Mode::Engine) {
    // the ranks step together: the slowest one takes the time, and all of them do the work
    total = Mpi::mpi.allreduce(total, MPI_MAX);
    totalCycles = Mpi::mpi.allreduce(totalCycles, MPI_MAX);
    libxsmmFlops = Mpi::mpi.allreduce(libxsmmFlops, MPI_SUM);
    pspammFlops = Mpi::mpi.allreduce(pspammFlops, MPI_SUM);
  }

  const auto performanceEstimate = stepEstimate(*bench, config);

  const double hardwareFlops = config.timesteps * performanceEstimate.hardwareFlop;
  const double nonzeroFlops = config.timesteps * performanceEstimate.nonzeroFlop;
  const double bytesEstimate = config.timesteps * performanceEstimate.bytes;
  const double bytesKernel = config.timesteps * performanceEstimate.kernelBytes;

  ProxyOutput output{};
  output.time = total;
  output.cycles = totalCycles;
  output.cycleSource = cycleSourceName();
  output.mode = Aux::mode2str(config.mode);
  output.frictionLaw = Aux::frictionLaw2str(config.frictionLaw);
  output.libxsmmNumTotalGFlop = libxsmmFlops * 1.e-9;
  output.pspammNumTotalGFlop = pspammFlops * 1.e-9;
  output.libxsmmAndpspammNumTotalGFlop = (libxsmmFlops + pspammFlops) * 1.e-9;
  output.actualNonZeroGFlop = static_cast<double>(nonzeroFlops) * 1.e-9;
  output.actualHardwareGFlop = static_cast<double>(hardwareFlops) * 1.e-9;
  output.gib = bytesEstimate / (1024.0 * 1024.0 * 1024.0);
  output.kernelGib = bytesKernel / (1024.0 * 1024.0 * 1024.0);

  // Without a tick counter there is nothing to divide by, and on a run short
  // enough to fit between two ticks the elapsed count is legitimately zero.
  // Reporting zero keeps every field finite, which is what the JSON output
  // needs to stay parseable; cycleSource tells a reader which case this is.
  const auto perCycle = [totalCycles](double value) {
    return totalCycles > 0.0 ? value / totalCycles : 0.0;
  };
  output.nonZeroFlopPerCycle = perCycle(static_cast<double>(nonzeroFlops));
  output.hardwareFlopPerCycle = perCycle(static_cast<double>(hardwareFlops));
  output.bytesPerCycle = perCycle(bytesEstimate);
  output.kernelBytesPerCycle = perCycle(bytesKernel);

  const auto perSecond = [total](double value) { return total > 0.0 ? value / total : 0.0; };
  output.nonZeroGFlops = perSecond(static_cast<double>(nonzeroFlops) * 1.e-9);
  output.hardwareGFlops = perSecond(static_cast<double>(hardwareFlops) * 1.e-9);
  output.gibPerSecond = perSecond(bytesEstimate / (1024.0 * 1024.0 * 1024.0));
  output.kernelGibPerSecond = perSecond(bytesKernel / (1024.0 * 1024.0 * 1024.0));

  endEnergy(energy, total, nonzeroFlops, hardwareFlops, config.mode == Mode::Engine, output);

  return output;
}

} // namespace seissol::proxy
