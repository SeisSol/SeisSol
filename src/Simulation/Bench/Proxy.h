// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_BENCH_PROXY_H_
#define SEISSOL_SRC_SIMULATION_BENCH_PROXY_H_

#include "Alignment.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Executor.h"
#include "Core/Monitoring/Metric.h"

#include <cstdint>
#include <ostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace seissol::proxy {

/**
 * The loops of a time step that the proxy measures, on the data of LoopBench; one after the other
 * in each step, as a list of them names them. In both modes:
 *
 *   local        the time and the local integration of the cells
 *   neigh        the contributions of their neighbors (neigh_dr: with all faces on the fault)
 *   godunov_dr   the work of the fault faces
 *   all          local, neigh: a time step without dynamic rupture
 *   all_dr       local, godunov_dr, neigh_dr: a time step with dynamic rupture
 *
 * In the kernel mode only, the parts of these:
 *
 *   ader         the time integration of the cells (the first part of local)
 *   localwoader  their local integration (the second part of local)
 *   plast        the plastic correction of cells that stay within the yield surface
 *   plast_yield  the plastic correction of cells that yield
 *   plast_hysteresis  the same of cells with hysteresis
 *   fl           the friction law of the fault faces (the second part of godunov_dr in the
 *                cluster mode)
 */
enum class Kernel {
  All = 0,
  Local,
  Neighbor,
  Ader,
  LocalWOAder,
  NeighborDR,
  GodunovDR,
  AllDR,
  Plasticity,
  PlasticityYield,
  PlasticityHysteresis,
  FrictionLaw
};

/**
 * The friction law of the fault faces: its number as in the parameter file (FL), and whether it
 * has thermal pressurization (the laws of rate and state). The faces get the parameters of a
 * benchmark of the law, the same on all of them (see docs/miniapp.rst).
 */
struct FrictionLaw {
  std::uint32_t type{0};
  bool thermalPressurization{false};
  /// a law of rate and state solves the time points of a step at once (rstimesolve = 'coupled')
  bool coupledTimeSolve{false};
};

/**
 * How the proxy runs the loops. The kernel mode runs each kernel over all cells or faces on its
 * own, as the proxy did before it ran the clusters; godunov_dr is the space-time interpolation of
 * the faces alone there. The cluster mode runs the loops of the clusters of a simulation
 * (WaveCluster, DynamicRuptureCluster), with all they do around the kernels: godunov_dr is the
 * work of a cluster of fault faces there, the friction law included, and the correction of the
 * cells runs the plasticity with them if they have one. The engine mode runs whole time steps
 * (the kernels all) of the wave propagation in a box of cells with the time manager of a
 * simulation, on all ranks: with local time stepping, the halo exchange and all (see
 * solver::BoxSimulation); the cells are those of each rank.
 */
enum class Mode { Kernel, Cluster, Engine };

/// The plasticity of the cells in the cluster mode; in the kernel mode, the kernels plast,
/// plast_yield and plast_hysteresis choose it.
enum class CellPlasticity : std::uint8_t {
  None,
  //! cells that stay within the yield surface: the correction only checks them
  Elastic,
  //! cells that yield in every step
  Yield,
  //! cells that yield in every step, and have hysteresis (see model::HysteresisData)
  Hysteresis
};

/// How the proxy prints its results: as text to read, or as one line of JSON for programs.
enum class OutputFormat { Plain, Json };

/// What runProxy() runs: which loops, how many steps of them, on how many cells (of each rank, in
/// the engine mode), in which mode and configuration, and where.
struct ProxyConfig {
  std::uint64_t cells{static_cast<std::uint64_t>(1e5)};
  std::uint64_t timesteps{10};
  //! the loops of a step, in the order they run in
  std::vector<Kernel> kernels;
  Mode mode{Mode::Kernel};
  //! (in the cluster mode)
  CellPlasticity plasticity{CellPlasticity::None};
  //! of the faces of dynamic rupture; without friction by default
  FrictionLaw frictionLaw{};
  bool verbose{true};
  //! where the loops run: on the host, or (in a GPU build, by default) on the device; those of the
  //! cluster and the engine mode run on the device in every GPU build
  Executor executor{isDeviceOn() ? Executor::Device : Executor::Host};
  //! The configuration the kernels run in.
  ConfigId config{defaultConfig()};
  //! For how many seconds the kernels run before the timed steps (besides one step in any case): a
  //! device raises its clocks only under load, within some hundred milliseconds.
  double warmup{0};
  //! A file with the cells, neighbors and face relations of a real mesh layer (ProxyLayer), in
  //! place of random ones; it also gives the number of cells. Empty: random neighbors. For the
  //! kernels without dynamic rupture, in the kernel and the cluster mode.
  std::string layer;
};

/// What runProxy() measured: the time of the timed steps in seconds, the ticks of the counter of
/// the CPU meanwhile, the work as the kernels count it, the rates that follow, and the energy.
struct ProxyOutput {
  double time{};
  double cycles{};
  /// Which hardware counter `cycles` came from; see Simulation/Bench/Cycles.h.
  std::string_view cycleSource{"none"};
  //! "kernel", "cluster" or "engine", see Mode
  std::string_view mode{"kernel"};
  //! as Aux::frictionLaw2str() writes it
  std::string frictionLaw{"0"};
  double libxsmmNumTotalGFlop{};
  double pspammNumTotalGFlop{};
  double libxsmmAndpspammNumTotalGFlop{};
  double actualNonZeroGFlop{};
  double actualHardwareGFlop{};
  double gib{};
  double kernelGib{};
  double nonZeroFlopPerCycle{};
  double hardwareFlopPerCycle{};
  double bytesPerCycle{};
  double kernelBytesPerCycle{};
  double nonZeroGFlops{};
  double hardwareGFlops{};
  double gibPerSecond{};
  double kernelGibPerSecond{};
  //! The parts of the node whose energy the run is put against, joined by `+` (e.g. cpu+devices):
  //! the whole node where it measures that, otherwise those of its CPUs, memory and GPUs that it
  //! measures; none if it measures nothing. (In the engine mode, of all nodes of the ranks, the
  //! parts that all of them measure.)
  std::string energyBasis{"none"};
  //! The energy of these parts during the run, in joules, and their mean power, in watts.
  double joules{};
  double watts{};
  double nonZeroGFlopPerJoule{};
  double hardwareGFlopPerJoule{};
  //! The energy of every part of the node that it measures, in joules, by the name of the part.
  std::vector<std::pair<std::string, double>> partJoules;
};

/// The names of the kernels, the modes and the friction laws, as the proxy reads and prints them,
/// and the printing of its results. A kernel it does not know throws std::runtime_error, as does a
/// friction law that is not a number.
struct Aux {
  static auto kernel2str(const std::vector<Kernel>& kernels) -> std::string;

  static auto str2kernel(const std::string& kernelStr) -> std::vector<Kernel>;

  static auto getAllowedKernels() -> std::vector<std::string>;

  static auto mode2str(Mode mode) -> std::string_view;

  /// A friction law by its number, with "tp" after it for thermal pressurization, e.g. 103tp.
  static auto str2frictionLaw(const std::string& frictionLawStr) -> FrictionLaw;
  static auto frictionLaw2str(FrictionLaw frictionLaw) -> std::string;

  static void writeOutput(std::ostream& stream,
                          const ProxyOutput& output,
                          const std::string& kernelStr,
                          OutputFormat format);

  static void displayOutput(const ProxyOutput& output, const std::string& kernelStr);
};

/// Whether one of the loops `kernels` works on the faces of dynamic rupture.
auto needsDynamicRupture(const std::vector<Kernel>& kernels) -> bool;

/// The plasticity the cells of `config` need.
auto cellPlasticity(const ProxyConfig& config) -> CellPlasticity;

/// Throws std::invalid_argument if the loops of `config` do not go together, e.g. a kernel of
/// the kernel mode in the cluster mode.
void checkConfig(const ProxyConfig& config);

/// Times `config.timesteps` steps of the loops `config.kernels` on `config.cells` cells; in the
/// engine mode collectively, the time of the slowest rank and the work of all of them.
auto runProxy(const ProxyConfig& config) -> ProxyOutput;

/// The work of one time step of the kernels of `config` on its cells, as the proxy counts it,
/// without running them.
auto estimateProxy(const ProxyConfig& config) -> PerformanceEstimate;

/// How many of its cells the loops of `config` can have where their data take the part `share` of
/// the memory of the device at most (with the pinned memory of the host that belongs to them): all
/// of them where they fit, and where the loops run on the host; one at least.
auto cellsWithinDeviceMemory(const ProxyConfig& config, double share) -> std::uint64_t;

} // namespace seissol::proxy

#endif // SEISSOL_SRC_SIMULATION_BENCH_PROXY_H_
