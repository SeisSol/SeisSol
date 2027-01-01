// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_TESTS_ENGINE_ENGINE_T_H_
#define SEISSOL_TESTS_ENGINE_ENGINE_T_H_

// SeisSol as an engine: a small simulation of the core and the wave propagation alone, which the
// test executable links without the features and the composition (see tests/CMakeLists.txt), set
// up in the process without a parameter file or a mesh file (see solver::BoxSimulation).

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Compute/ClusterStage.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Setup/BoxSimulation.h"
#include "WavePropagation/Solver/Storage.h"

#include <cmath>
#include <cstddef>
#include <memory>
#include <mpi.h>
#include <set>
#include <string>
#include <type_traits>
#include <utils/env.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::unit_test {

namespace enginetest {

/// Sets up the device of this rank (in a GPU build), once in the process.
inline void setUpDevice() {
#ifdef ACL_DEVICE
  static const bool DeviceReady = [] {
    const auto& device = ::device::DeviceInstance::instance();
    device.api().setDevice(0);
    device.api().initialize();
    return true;
  }();
  CHECK(DeviceReady);
#endif
}

/// The wave speeds of the rows of cubes along y: three time clusters with a rate of 2, the time
/// steps of neighboring rows (periodically) at most one cluster apart, and none of their ratios a
/// power of two, which could fall on either side of a cluster boundary.
inline const std::vector<double> WaveSpeeds{6.0, 2.5, 1.0, 2.5};

/// The constant state of the cells: a uniform stress (or pressure and velocity), which the scheme
/// keeps whatever time steps the cells and their neighbors take, as long as each face sees the
/// time integral of its neighbor over its own step.
inline const std::vector<double> State{1.0, -0.5, 0.25};

/// What a simulation has done: the unknowns of its cells (on this rank, with their global ids),
/// how far they are from the constant state at most (on all ranks), and the updates of the cells
/// of each time cluster (on all ranks), with the ones their time steps give.
struct Outcome {
  std::vector<std::size_t> globalIds;
  std::vector<std::vector<double>> dofs;
  std::vector<double> updates;
  std::vector<double> expectedUpdates;
  double maxDeviation{0};
};

/// A stage without work, which counts itself in `stages` while it exists.
class IdleStage : public solver::ClusterStage {
  public:
  explicit IdleStage(std::size_t& stages) : stages_(stages) { ++stages_; }
  ~IdleStage() override { --stages_; }

  IdleStage(const IdleStage&) = delete;
  IdleStage(IdleStage&&) = delete;
  auto operator=(const IdleStage&) = delete;
  auto operator=(IdleStage&&) = delete;

  [[nodiscard]] solver::StagePhase phase() const override {
    return solver::StagePhase::AfterPrediction;
  }
  // (a region that the statistics of the loops know)
  [[nodiscard]] std::string name() const override { return "computePointSources"; }
  [[nodiscard]] std::size_t size() const override { return 0; }
  void run(const solver::StepParams& /*params*/,
           parallel::runtime::StreamRuntime& /*runtime*/) override {}

  private:
  std::size_t& stages_;
};

/// A periodic box of 3 x 4 x 3 cubes, whose rows along y have the wave speeds WaveSpeeds.
inline solver::BoxSimulationSpec spec() {
  return solver::BoxSimulationSpec{
      .cubes = {3, 4, 3}, .waveSpeeds = WaveSpeeds, .rate = 2, .cfl = 0.5};
}

/**
 * Sets up and runs the simulation in the configuration `config` on all ranks: the box of spec(),
 * from the constant state State, up to two time steps of the largest time cluster.
 */
inline Outcome simulate(ConfigId config) {
  RunContext run(utils::Env("SEISSOL_"));
  solver::BoxSimulation simulation(run, config, spec());
  auto& engine = simulation.engine();
  const auto& layout = engine.clusterLayout();
  REQUIRE(layout.globalClusterCount == 3);

  simulation.setConstantState(State);
  const double endTime = 2 * layout.timestepRate(layout.globalClusterCount - 1);
  simulation.advanceTo(endTime);

  Outcome outcome;
  const auto updates = engine.timeManager().updates();
  outcome.updates.assign(layout.globalClusterCount, 0);
  for (std::size_t cluster = 0; cluster < updates.cells.size(); ++cluster) {
    outcome.updates[cluster] = updates.cells[cluster];
  }
  Mpi::mpi.allreduceContainer(outcome.updates, MPI_SUM);

  // every cell of a cluster takes as many steps as fit into the time
  outcome.expectedUpdates.assign(layout.globalClusterCount, 0);
  for (const auto& element : simulation.mesh().getElements()) {
    outcome.expectedUpdates[element.clusterId] +=
        std::round(endTime / layout.timestepRate(element.clusterId));
  }
  Mpi::mpi.allreduceContainer(outcome.expectedUpdates, MPI_SUM);

  outcome.maxDeviation = Mpi::mpi.allreduce(simulation.maxDeviationFrom(State), MPI_MAX);

  dispatchConfig(config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    for (auto& layer : engine.ltsStorage().leaves(Ghost)) {
      const auto* dofs = layer.var<LTS::Dofs>(Cfg());
      const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        if (secondaryInformation[cell].duplicate == 0) {
          outcome.globalIds.push_back(secondaryInformation[cell].globalId);
          outcome.dofs.emplace_back(dofs[cell], dofs[cell] + tensor::Q<Cfg>::size());
        }
      }
    }
  });
  return outcome;
}

} // namespace enginetest

TEST_CASE("The core and the wave propagation run a simulation on their own" *
          doctest::test_suite("engine")) {
  enginetest::setUpDevice();
  bool twice = true;
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    // (the unknowns of a damaged solid are strains, so that the constant state is a uniform strain,
    // which the rows of cubes of different stiffness answer with different stresses: that is no
    // equilibrium)
    if constexpr (model::MaterialOf<Cfg>::Type != model::MaterialType::Damage) {
      const auto config = configIdOf<Cfg>();
      CAPTURE(config);
      const auto first = enginetest::simulate(config);

      // the time clusters take the steps their time steps give
      CHECK(first.updates == first.expectedUpdates);
      for (const auto updates : first.expectedUpdates) {
        CHECK(updates > 0);
      }

      // the constant state stays, up to rounding
      const double tolerance = std::is_same_v<Real<Cfg>, float> ? 1e-4 : 1e-10;
      CHECK(first.maxDeviation < tolerance);

      // once more in the same process: nothing of the first simulation may stay behind (in only one
      // configuration, as an unoptimized build takes minutes for each of the larger ones)
      if (twice) {
        const auto second = enginetest::simulate(config);
        CHECK(second.globalIds == first.globalIds);
        CHECK(second.dofs == first.dofs);
        CHECK(second.updates == first.updates);
        twice = false;
      }
    }
  });
}

TEST_CASE("The clusters wait for those that hold face neighbors of their cells, and no others" *
          doctest::test_suite("engine")) {
  enginetest::setUpDevice();
  forEachConfig([&](auto cfg) {
    const auto config = configIdOf<decltype(cfg)>();
    CAPTURE(config);
    std::size_t stages = 0;
    RunContext run(utils::Env("SEISSOL_"));
    solver::BoxSimulation simulation(run, config, enginetest::spec());
    auto& engine = simulation.engine();

    // a layer without cells has no cluster (e.g. the copy layers on a single rank), and the stages
    // that a feature adds to all layers go away there
    std::size_t layersWithCells = 0;
    for (const auto& layer : engine.ltsStorage().leaves(Ghost)) {
      layersWithCells += layer.size() > 0 ? 1 : 0;
      engine.timeManager().addStage(layer.id(), std::make_unique<enginetest::IdleStage>(stages));
    }
    const auto clusters = engine.timeManager().cellClusters();
    CHECK(clusters.size() == layersWithCells);
    CHECK(stages == layersWithCells);

    for (auto* cluster : clusters) {
      auto& layer = engine.ltsStorage().layer(cluster->layerId());
      CAPTURE(cluster->description());
      const auto* secondaryInformation = layer.var<LTS::SecondaryInformation>();
      std::set<std::size_t> neighborLayers;
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        for (const auto& neighbor : secondaryInformation[cell].faceNeighbors) {
          if (neighbor.color != layer.id()) {
            neighborLayers.insert(neighbor.color);
          }
        }
      }
      // (a ghost cluster stands for each ghost layer)
      CHECK(cluster->getNeighborClusters()->size() == neighborLayers.size());
    }
  });
}

} // namespace seissol::unit_test

#endif // SEISSOL_TESTS_ENGINE_ENGINE_T_H_
