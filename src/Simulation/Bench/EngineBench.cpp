// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Core/Common/ConfigDispatch.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Simulation/Bench/LoopBench.h"
#include "Simulation/Bench/Proxy.h"
#include "WavePropagation/Setup/BoxSimulation.h"
#include "WavePropagation/Solver/WaveCluster.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mpi.h>
#include <stdexcept>
#include <utils/env.h>
#include <vector>

namespace seissol::proxy {

namespace {

/// The wave speeds of the rows of cubes of the box along y: three time clusters with a rate of 2,
/// with a quarter, a half and a quarter of the cells.
const std::vector<double> WaveSpeeds{6.0, 2.5, 1.0, 2.5};

/// The constant state the cells start from (see solver::BoxSimulation::setConstantState()).
const std::vector<double> State{1.0, -0.5, 0.25};

/**
 * A box of about `cells` cells on each of `ranks` ranks, about as long as wide and high, with a
 * multiple of WaveSpeeds rows of cubes along y: every rank holds a slab of it along x.
 */
solver::BoxSimulationSpec boxOf(std::size_t cells, int ranks) {
  const auto total = static_cast<double>(cells) * ranks;
  // six cells per cube
  const auto edge = std::cbrt(total / 6.0);
  const auto rowGroups = std::max<std::size_t>(
      1, static_cast<std::size_t>(std::llround(edge / static_cast<double>(WaveSpeeds.size()))));
  const auto rows = WaveSpeeds.size() * rowGroups;
  const auto columns = std::max<std::size_t>(3, static_cast<std::size_t>(std::llround(edge)));
  const auto layers = std::max<std::size_t>(
      3,
      static_cast<std::size_t>(std::llround(total / (6.0 * static_cast<double>(columns * rows)))));
  return solver::BoxSimulationSpec{
      .cubes = {columns, rows, layers}, .waveSpeeds = WaveSpeeds, .rate = 2, .cfl = 0.5};
}

/**
 * The time stepping of a simulation, with the time manager that steps a run of SeisSol: the wave
 * propagation in a box of cells (see solver::BoxSimulation), on all ranks, the local time stepping
 * included. A step of the loops is a step of the largest time cluster, in which the other clusters
 * take as many steps as fit into it, and the ranks exchange their halos.
 */
class EngineBench : public LoopBench {
  public:
  explicit EngineBench(const BenchSetup& setup);

  void run(Kernel kernel) override;

  // the time manager is done with a step once it returns from it
  void wait() override {}

  [[nodiscard]] auto estimate(Kernel kernel) const -> PerformanceEstimate override;

  private:
  RunContext run_;
  solver::BoxSimulation simulation_;
  //! the time the clusters have reached
  double time_{0};
  //! the work of a step on all ranks
  PerformanceEstimate stepEstimate_{};
};

EngineBench::EngineBench(const BenchSetup& setup)
    : run_(utils::Env("SEISSOL_")),
      simulation_(run_, setup.config, boxOf(setup.cells, Mpi::mpi.size())) {
  simulation_.setConstantState(State);

  // each cluster takes the steps of its time step in a step of the largest one
  auto& engine = simulation_.engine();
  const auto& layout = engine.clusterLayout();
  const auto largest = layout.clusterRate(layout.globalClusterCount - 1);
  for (const auto* cluster : engine.timeManager().cellClusters()) {
    const auto& identifier = engine.ltsStorage().layer(cluster->layerId()).getIdentifier();
    const auto steps = largest / layout.clusterRate(identifier.lts);
    dispatchConfig(identifier.config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      const auto& waveCluster = dynamic_cast<const solver::WaveCluster<Cfg>&>(*cluster);
      stepEstimate_ +=
          (waveCluster.predictionEstimate() + waveCluster.correctionEstimate()) * steps;
    });
  }
  std::array<std::uint64_t, 4> work{stepEstimate_.hardwareFlop,
                                    stepEstimate_.nonzeroFlop,
                                    stepEstimate_.bytes,
                                    stepEstimate_.kernelBytes};
  Mpi::mpi.allreduceContainer(work, MPI_SUM);
  stepEstimate_ = PerformanceEstimate{
      .hardwareFlop = work[0], .nonzeroFlop = work[1], .bytes = work[2], .kernelBytes = work[3]};
}

void EngineBench::run(Kernel kernel) {
  if (kernel != Kernel::All) {
    throw std::invalid_argument("The engine mode runs whole time steps (the kernels all) only.");
  }
  const auto& layout = simulation_.engine().clusterLayout();
  time_ += layout.timestepRate(layout.globalClusterCount - 1);
  simulation_.advanceTo(time_);
}

auto EngineBench::estimate(Kernel kernel) const -> PerformanceEstimate {
  if (kernel != Kernel::All) {
    throw std::invalid_argument("The engine mode runs whole time steps (the kernels all) only.");
  }
  return stepEstimate_;
}

} // namespace

auto makeEngineBench(const BenchSetup& setup) -> std::unique_ptr<LoopBench> {
  return std::make_unique<EngineBench>(setup);
}

} // namespace seissol::proxy
