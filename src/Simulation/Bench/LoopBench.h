// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_SIMULATION_BENCH_LOOPBENCH_H_
#define SEISSOL_SRC_SIMULATION_BENCH_LOOPBENCH_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Monitoring/Metric.h"
#include "Simulation/Bench/Proxy.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace seissol::proxy {

/// The cells of a real mesh layer, with their neighbors and face relations, as the storage
/// offering's M2 harness writes them (prep_mesh.py): a header of two int64 (the cells, the ghost
/// cells), then per cell int32 neighbor[4] (an index; at or past the cells a ghost; -1 none), int8
/// relation[4] (the neighbor's face) and int8 type[4] (0 regular, 1 boundary, 3 dynamic rupture).
/// It lets the proxy run its kernels on a mesh's neighbors in a given cell order (e.g. the file's
/// or a Morton curve's) instead of random ones.
struct ProxyLayer {
  std::size_t ghosts{0};
  std::vector<std::array<std::int32_t, Cell::NumFaces>> neighbors;
  std::vector<std::array<std::int8_t, Cell::NumFaces>> relations;
  std::vector<std::array<std::int8_t, Cell::NumFaces>> types;
};

/// Reads a ProxyLayer; throws std::runtime_error where the file cannot be read.
std::shared_ptr<const ProxyLayer> readProxyLayer(const std::string& path);

/// What the loops of the proxy run on (see SyntheticData).
struct BenchSetup {
  ConfigId config{};
  std::size_t cells{};
  //! with faces of dynamic rupture: all faces of the cells lie on the fault
  bool dynamicRupture{false};
  CellPlasticity plasticity{CellPlasticity::None};
  //! (with dynamic rupture)
  FrictionLaw frictionLaw{};
  Executor executor{Executor::Host};
  //! the neighbors and relations of a real mesh layer of `cells` cells, or none (random ones)
  std::shared_ptr<const ProxyLayer> meshLayer;
};

/**
 * The loops of a time step of a simulation, one step at a time: on synthetic data (see
 * SyntheticData) kernel by kernel (KernelBench), or as the clusters of a simulation run them
 * (ClusterBench); or the time steps of a simulation in a box (EngineBench).
 */
class LoopBench {
  public:
  LoopBench() = default;
  virtual ~LoopBench() = default;

  LoopBench(const LoopBench&) = delete;
  LoopBench(LoopBench&&) = delete;
  auto operator=(const LoopBench&) = delete;
  auto operator=(LoopBench&&) = delete;

  /// Runs the loops of `kernel` once; on the device, they may still run afterwards (see wait()).
  virtual void run(Kernel kernel) = 0;

  /// Waits until the loops run so far are done.
  virtual void wait() = 0;

  /// The work of one run of the loops of `kernel`, as a simulation counts it.
  [[nodiscard]] virtual auto estimate(Kernel kernel) const -> PerformanceEstimate = 0;
};

/// The loops of the mode `mode` on the data `setup`.
auto makeLoopBench(Mode mode, const BenchSetup& setup) -> std::unique_ptr<LoopBench>;

/// The kernels of the kernel mode, and the clusters of the cluster mode, on the data `setup`; the
/// time steps of the engine mode, with `setup.cells` cells on each rank (collective).
auto makeKernelBench(const BenchSetup& setup) -> std::unique_ptr<LoopBench>;
auto makeClusterBench(const BenchSetup& setup) -> std::unique_ptr<LoopBench>;
auto makeEngineBench(const BenchSetup& setup) -> std::unique_ptr<LoopBench>;

} // namespace seissol::proxy

#endif // SEISSOL_SRC_SIMULATION_BENCH_LOOPBENCH_H_
