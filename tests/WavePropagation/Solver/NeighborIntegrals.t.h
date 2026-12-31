// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

// The correctors that take the traces of a face from the time integrals of the two cells there
// (kernels::ReadsNeighborIntegrals), on a device: which cells do so, what the others leave for them
// (recording::IntegralExchange), which traces nobody writes any more, and that the cells of several
// time clusters get the same from them.

#ifdef ACL_DEVICE

#include <doctest.h>

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/GlobalData.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/ActorState.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Core/TimeStepping/Layout/LtsSetup.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Setup/Buckets.h"
#include "WavePropagation/Setup/DeviceBatches.h"
#include "WavePropagation/Solver/FaceOutputs.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/IntegralExchange.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/LocalIntegrationRecorder.h"
#include "WavePropagation/Solver/NeighIntegrationRecorder.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/Substeps.h"
#include "WavePropagation/Solver/TimeCommon.h"

#include <Device/device.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <optional>
#include <random>
#include <utility>
#include <vector>

namespace seissol::unit_test {

namespace neighborintegralstest {

/// Cells of four time clusters, whose faces lie at each other in pairs as in a mesh, but at random,
/// with random operators and unknowns; the same whenever they are built. A cluster takes 2, 4 and 8
/// steps in one of the next larger one. Some of the cells of a copy layer have a neighbor on
/// another rank, and some faces have none; and some cells have an operator that the kernel for the
/// integrals does not take.
template <typename Cfg>
class ClusteredCells {
  public:
  using real = Real<Cfg>;
  using Solver = kernels::SolverOf<Cfg>;
  using Position = initializer::StoragePosition;

  /// How many steps of the smallest time cluster a run has: with those of the next larger ones, two
  /// steps of the third cluster, and one of the last one, which ends early.
  static constexpr long Steps = 16;

  /// More cells than the copy layer has, and fewer than each of the others has.
  static constexpr std::size_t MoreThanCopy = 9;

  ClusteredCells() : clusters_({2, 4, 8}, TimeStep, ClusterCount) {
    using namespace initializer;
    const LTSColorMap map(
        EnumLayer<HaloType>({HaloType::Ghost, HaloType::Copy, HaloType::Interior}),
        EnumLayer<std::size_t>({0, 1, 2, 3}),
        EnumLayer<ConfigId>({configIdOf<Cfg>()}));
    SimulationSettings settings(false, Cfg::NumSimulations, Cfg::NumSimulations);
    settings.weightAdjusted = AlwaysWeightAdjusted<Cfg>;
    LTS::addTo(storage_);
    LTS::addWavePropagation(storage_, settings);
    storage_.setLayerCount(map);
    storage_.fixate();
    for (const auto& group : Groups) {
      auto& layer = layerOf(group.halo, group.cluster);
      layer.setNumberOfCells(group.cells);
      for (std::size_t cell = 0; cell < group.cells; ++cell) {
        cells_.emplace_back(layer.id(), cell, cells_.size());
      }
    }
    layerOf(HaloType::Ghost, 1).setNumberOfCells(RemoteCells);
    storage_.allocateVariables();
    storage_.touchVariables();

    // NOLINTNEXTLINE(bugprone-random-generator-seed,cert-msc32-c,cert-msc51-cpp)
    std::mt19937 rng(20270101);
    pairFaces(rng);
    layOutBuffers();
    for (const auto& cell : cells_) {
      setCell(cell, rng);
    }
    storage_.synchronizeTo(OnDevice, api().getDefaultStream());
    api().syncDefaultStreamWithHost();
    fillBuffers(rng);
  }

  LTS::Storage& storage() { return storage_; }

  /// The cells of this rank.
  [[nodiscard]] const std::vector<Position>& cells() const { return cells_; }

  CellLocalInformation& informationOf(const Position& cell) {
    return storage_.layer(cell.color).template var<LTS::CellInformation>()[cell.cell];
  }

  /// The neighbor of a cell on a face; none at a boundary.
  Position neighborOf(const Position& cell, std::size_t face) {
    return storage_.layer(cell.color)
        .template var<LTS::SecondaryInformation>()[cell.cell]
        .faceNeighbors[face];
  }

  std::size_t clusterOf(const Position& cell) {
    return storage_.layer(cell.color).getIdentifier().lts;
  }

  bool onOtherRank(const Position& cell) {
    return storage_.layer(cell.color).getIdentifier().halo == HaloType::Ghost;
  }

  /// Whether the cells read integrals in a correction of the form `form`: all that can do so, if
  /// there are enough of them in their layer.
  std::vector<bool> expectedReaders(const recording::CorrectionForm& form) {
    const auto least = recording::leastIntegralReaders<Cfg>(form);
    std::vector<bool> readers(cells_.size());
    std::vector<std::size_t> counts(storage_.getColorMap().size());
    for (std::size_t i = 0; i < cells_.size(); ++i) {
      readers[i] = canRead(cells_[i], least);
      counts[cells_[i].color] += readers[i] ? 1 : 0;
    }
    for (std::size_t i = 0; i < cells_.size(); ++i) {
      readers[i] = readers[i] && counts[cells_[i].color] >= least;
    }
    return readers;
  }

  /// The unknowns of each cell as the device has them.
  std::vector<std::vector<real>> unknowns() {
    std::vector<std::vector<real>> ofCells;
    ofCells.reserve(cells_.size());
    for (const auto& cell : cells_) {
      auto& layer = storage_.layer(cell.color);
      auto& values = ofCells.emplace_back(tensor::Q<Cfg>::size() + MemoryVariables);
      api().copyFrom(values.data(),
                     layer.template var<LTS::Dofs>(Cfg(), OnDevice)[cell.cell],
                     tensor::Q<Cfg>::size() * sizeof(real));
      if constexpr (MemoryVariables > 0) {
        api().copyFrom(values.data() + tensor::Q<Cfg>::size(),
                       layer.template var<LTS::DofsAne>(Cfg(), OnDevice)[cell.cell],
                       MemoryVariables * sizeof(real));
      }
    }
    return ofCells;
  }

  /// Runs the kernels of the wave propagation. None of them finds a number where no other one has
  /// written it: neither in the scratch memory, nor in the buffers of the faces.
  void run(const recording::CorrectionForm& form) {
    initializer::sizeWavePropagationScratchpads(storage_, form);
    storage_.allocateScratchPads(initializer::ScratchpadSharing::PerLayer);
    initializer::recordWavePropagation(storage_, 9.81, nullptr, nullptr, form);
    std::vector<LTS::Layer*> layers;
    for (std::size_t cluster = 0; cluster < ClusterCount; ++cluster) {
      for (const auto halo : {HaloType::Copy, HaloType::Interior}) {
        layers.push_back(&layerOf(halo, cluster));
        clearMemory<LTS::IntegratedDofsScratch>(*layers.back());
        clearMemory<LTS::DerivativesScratch>(*layers.back());
      }
    }

    memory::ManagedAllocator allocator;
    auto onHost = seissol::Pool<Cfg>::host();
    GlobalData<Cfg> onDevice{};
    initializer::GlobalDataInitializerOnDevice::init<Cfg>(
        onDevice, allocator, memory::Memkind::DeviceGlobalMemory);
    Kernels kernels(CompoundGlobalData<Cfg>{.onHost = &onHost, .onDevice = &onDevice});

    std::array<solver::ClusterTimes, ClusterCount> times{};
    for (std::size_t cluster = 0; cluster < ClusterCount; ++cluster) {
      times[cluster].maxTimeStepSize = clusters_.timestepRate(cluster);
      times[cluster].timeStepRate = rateOf(cluster);
      times[cluster].stepsUntilSync = Steps;
    }
    const auto paramsOf = [&](std::size_t cluster) {
      return solver::computeStepParams(times[cluster], Steps * TimeStep, contextOf(cluster));
    };

    parallel::runtime::StreamRuntime runtime;
    for (long step = 0; step < Steps; ++step) {
      for (auto* layer : layers) {
        const auto cluster = layer->getIdentifier().lts;
        if (step % rateOf(cluster) == 0) {
          kernels.predict(*layer, paramsOf(cluster), runtime);
        }
      }
      // (the larger time steps first: what a correction writes into the scratch memory of its layer
      // must not be in the way of those that still read there)
      const auto ends = [&](std::size_t cluster) {
        return (step + 1) % rateOf(cluster) == 0 || step + 1 == Steps;
      };
      std::for_each(layers.rbegin(), layers.rend(), [&](auto* layer) {
        const auto cluster = layer->getIdentifier().lts;
        if (ends(cluster)) {
          kernels.correct(*layer, paramsOf(cluster), runtime);
        }
      });
      for (std::size_t cluster = 0; cluster < ClusterCount; ++cluster) {
        if (ends(cluster)) {
          times[cluster].correctionTime = times[cluster].nextCorrectionTime(Steps * TimeStep);
          times[cluster].stepsSinceLastSync = times[cluster].nextCorrectionSteps();
        }
      }
    }
    runtime.wait();
  }

  /// Whether the last step of a run has written the traces of a cell: all numbers of it, or none.
  bool wroteTraces(const Position& cell) {
    const auto* traces =
        storage_.layer(cell.color).template var<LTS::FaceTracesDevice>(Cfg())[cell.cell][0];
    std::vector<real> values(Cell::NumFaces * Solver::FaceTraceSize);
    api().copyFrom(values.data(), traces, values.size() * sizeof(real));
    std::size_t numbers = 0;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      // (without what pads a trace)
      const auto begin = values.begin() + face * Solver::FaceTraceSize;
      numbers += std::count_if(begin, begin + tensor::faceTrace<Cfg>::size(), [](real value) {
        return std::isfinite(value);
      });
    }
    CHECK((numbers == 0 || numbers == Cell::NumFaces * tensor::faceTrace<Cfg>::size()));
    return numbers > 0;
  }

  private:
  static constexpr auto OnDevice = initializer::AllocationPlace::Device;
  static constexpr double TimeStep = 0.5;
  /// How strong the operators are: the unknowns change by about as much as they are in a run.
  static constexpr double Strength = 0.2;
  static constexpr std::size_t ClusterCount = 4;
  static constexpr std::size_t MemoryVariables = kernels::size<tensor::Qane<Cfg>>();

  /// The layers that have cells.
  struct Group {
    HaloType halo;
    std::size_t cluster;
    std::size_t cells;
  };
  static constexpr std::array<Group, 5> Groups{{{HaloType::Interior, 0, 40},
                                                {HaloType::Copy, 1, MoreThanCopy - 1},
                                                {HaloType::Interior, 1, 60},
                                                {HaloType::Interior, 2, 60},
                                                {HaloType::Interior, 3, 25}}};
  /// The first cells of the copy layer have a neighbor on another rank each.
  static constexpr std::size_t RemoteCells = 3;
  /// How many faces have no neighbor at least.
  static constexpr std::size_t FreeFaces = 12;

  /// A face, as the place of its cell in `cells_` and its number there.
  struct Face {
    std::size_t cell;
    std::size_t side;
  };

  struct Kernels {
    kernels::Spacetime<Cfg> predictor;
    kernels::Time<Cfg> evaluation;
    kernels::Local<Cfg> local;
    kernels::Neighbor<Cfg> neighbor;

    explicit Kernels(const CompoundGlobalData<Cfg>& globalData) {
      predictor.setGlobalData(globalData);
      evaluation.setGlobalData(globalData);
      local.setGlobalData(globalData);
      neighbor.setGlobalData(globalData);
    }

    // both as WaveCluster runs them

    void predict(LTS::Layer& layer,
                 const solver::StepParams& params,
                 parallel::runtime::StreamRuntime& runtime) {
      const auto coefficients = kernels::timeBasis<Cfg>().step(params.timeStepSize);
      const kernels::Substeps<Cfg> substeps(params);
      kernels::LocalTmp<Cfg> tmp(9.81);
      auto& table = layer.getConditionalTable();
      predictor.computeBatchedAder(
          coefficients, params.timeStepSize, layer, tmp, table, substeps, true, runtime);
      local.computeBatchedIntegral(
          table, params.timeStepSize, params.resetBuffers, substeps, runtime);
    }

    void correct(LTS::Layer& layer,
                 const solver::StepParams& params,
                 parallel::runtime::StreamRuntime& runtime) {
      const auto coefficients =
          kernels::timeBasis<Cfg>().integrate(params.subTimeStart,
                                              params.subTimeStart + params.timeStepSize,
                                              params.neighborTimeStepSize);
      auto& table = layer.getConditionalTable();
      kernels::TimeCommon<Cfg>::computeBatchedNeighborTraces(
          evaluation, coefficients, table, runtime.stream());
      neighbor.computeBatchedNeighborsIntegral(table, params.substep, runtime);
    }
  };

  static auto& api() { return ::device::DeviceInstance::instance().api(); }

  LTS::Layer& layerOf(HaloType halo, std::size_t cluster) {
    return storage_.layer(initializer::LayerIdentifier(halo, configIdOf<Cfg>(), cluster));
  }

  [[nodiscard]] long rateOf(std::size_t cluster) const {
    return static_cast<long>(clusters_.clusterRate(cluster));
  }

  [[nodiscard]] solver::StepContext contextOf(std::size_t cluster) const {
    const auto smaller = cluster > 0 ? cluster - 1 : cluster;
    const auto larger = cluster + 1 < ClusterCount ? cluster + 1 : cluster;
    return {.largerNeighborRate = larger != cluster ? rateOf(larger) : 0,
            .largestTimeStepSize = clusters_.timestepRate(larger),
            .smallerNeighborRate = smaller != cluster ? rateOf(smaller) : 0,
            .smallestTimeStepSize = clusters_.timestepRate(smaller)};
  }

  /// Whether a cell can read integrals if a layer needs `least` cells to do so, and to leave more
  /// for its neighbors than the integrals over their own steps.
  bool canRead(const Position& cell, std::size_t least) {
    const auto& information = informationOf(cell);
    if (information.ownTraceFluxes != 0 || (FactoredFlux<Cfg> && !information.factoredFlux)) {
      return false;
    }
    const auto own = clusterOf(cell);
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto neighbor = neighborOf(cell, face);
      if (neighbor == Position::NullPosition) {
        continue;
      }
      if (onOtherRank(neighbor)) {
        return false;
      }
      const auto other = clusterOf(neighbor);
      auto& layer = storage_.layer(neighbor.color);
      if ((other != own && layer.size() < least) ||
          (other > own && rateOf(other) / rateOf(own) > static_cast<long>(MaxSubsteps))) {
        return false;
      }
    }
    return true;
  }

  void pairFaces(std::mt19937& rng) {
    std::vector<Face> faces;
    for (std::size_t cell = 0; cell < cells_.size(); ++cell) {
      auto& layer = storage_.layer(cells_[cell].color);
      const auto& id = layer.getIdentifier();
      describe(cells_[cell], 0);
      for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
        if (id.halo == HaloType::Copy && cells_[cell].cell < RemoteCells && side == 1) {
          // the cell of the other rank, which knows its other neighbors
          auto& ghost = layerOf(HaloType::Ghost, id.lts);
          const Position remote(ghost.id(), cells_[cell].cell, cells_.size() + cells_[cell].cell);
          describe(remote, 1);
          connect(cells_[cell], side, remote, 2);
          connect(remote, 2, cells_[cell], side);
        } else {
          faces.push_back({cell, side});
        }
      }
    }

    std::shuffle(faces.begin(), faces.end(), rng);
    while (!faces.empty()) {
      const auto [cell, side] = faces.back();
      faces.pop_back();
      const auto cluster = clusterOf(cells_[cell]);
      const auto partner = std::find_if(faces.rbegin(), faces.rend(), [&](const Face& other) {
        const auto otherCluster = clusterOf(cells_[other.cell]);
        return other.cell != cell && otherCluster <= cluster + 1 && cluster <= otherCluster + 1;
      });
      if (faces.size() < FreeFaces || partner == faces.rend()) {
        informationOf(cells_[cell]).faceTypes[side] =
            faces.size() % 2 == 0 ? FaceType::FreeSurface : FaceType::Outflow;
        continue;
      }
      connect(cells_[cell], side, cells_[partner->cell], partner->side);
      connect(cells_[partner->cell], partner->side, cells_[cell], side);
      faces.erase(std::next(partner).base());
    }
  }

  /// Sets what a cell of the rank `rank` is, without any neighbor.
  void describe(const Position& cell, int rank) {
    const auto& layer = storage_.layer(cell.color);
    auto& information = informationOf(cell);
    information.faceTypes.fill(FaceType::Regular);
    information.neighborConfigIds.fill(configIdOf<Cfg>());
    information.weightAdjusted = AlwaysWeightAdjusted<Cfg>;
    auto& secondary = storage_.template lookup<LTS::SecondaryInformation>(cell);
    secondary.faceNeighbors.fill(Position::NullPosition);
    secondary.layerId = cell.cell;
    secondary.color = cell.color;
    secondary.configId = configIdOf<Cfg>();
    secondary.clusterId = layer.getIdentifier().lts;
    secondary.halo = layer.getIdentifier().halo;
    secondary.rank = rank;
  }

  /// Makes `other` the neighbor of `cell`.
  void connect(const Position& cell, std::size_t side, const Position& other, std::size_t face) {
    informationOf(cell).faceRelations[side] = {static_cast<std::uint8_t>(face), 0};
    storage_.template lookup<LTS::SecondaryInformation>(cell).faceNeighbors[side] = other;
  }

  void layOutBuffers() {
    auto& copy = layerOf(HaloType::Copy, 1);
    auto& ghost = layerOf(HaloType::Ghost, 1);
    initializer::MeshLayout layout(storage_.getColorMap().size());
    layout[copy.id()].regions.emplace_back(0, copy.id(), ghost.id(), RemoteCells, 1);
    layout[ghost.id()].regions.emplace_back(0, ghost.id(), copy.id(), RemoteCells, 1);

    for (auto& layer : storage_.leaves()) {
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        auto& information = layer.template var<LTS::CellInformation>()[cell];
        const auto& secondary = layer.template var<LTS::SecondaryInformation>()[cell];
        std::array<std::uint64_t, Cell::NumFaces> neighborClusters{};
        neighborClusters.fill(secondary.clusterId);
        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          const auto& neighbor = secondary.faceNeighbors[face];
          if (neighbor != Position::NullPosition) {
            neighborClusters[face] = clusterOf(neighbor);
          }
        }
        information.ltsSetup =
            initializer::getLtsSetup(information, secondary, neighborClusters, clusters_);
      }
    }
    initializer::bucketsAndCommunication(storage_, layout);
  }

  /// Gives a cell random unknowns, and operators that change them by about as much in each step,
  /// however long that is.
  void setCell(const Position& position, std::mt19937& rng) {
    std::normal_distribution<double> gauss(0.0, 1.0);
    const auto random = [&](auto& values, double size) {
      std::generate(std::begin(values), std::end(values), [&] {
        return static_cast<real>(size * gauss(rng));
      });
    };
    const auto randomUnknowns = [&](auto view) {
      // (the rows of the padding hold zeros)
      constexpr auto Modes = tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>];
      view.forall([&](const auto* entry, real& value) {
        value = entry[multisim::BasisDim<Cfg>] < Modes ? static_cast<real>(gauss(rng)) : 0;
      });
    };

    auto& layer = storage_.layer(position.color);
    const auto cell = position.cell;
    randomUnknowns(init::Q<Cfg>::view::create(layer.template var<LTS::Dofs>(Cfg())[cell]));
    if constexpr (MemoryVariables > 0) {
      randomUnknowns(init::Qane<Cfg>::view::create(layer.template var<LTS::DofsAne>(Cfg())[cell]));
    }

    const double step =
        TimeStep * static_cast<double>(std::min(Steps, rateOf(layer.getIdentifier().lts)));
    auto& information = informationOf(position);
    information.factoredFlux = FactoredFlux<Cfg> && position.global % 17 != 3;
    auto& local = layer.template var<LTS::LocalIntegration>(Cfg())[cell];
    for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
      random(local.starMatrices[dim], Strength * 0.05 / step);
      random(local.referenceGradients[dim], Strength * 0.2 / step);
    }
    for (auto& samples : local.materialCoefficients) {
      random(samples, 0.2);
    }
    if constexpr (requires { local.specific.sourceMatrix; }) {
      random(local.specific.sourceMatrix, Strength * 0.05 / step);
    }
    if constexpr (requires { local.specific.W; }) {
      random(local.specific.E, 0.1);
      random(local.specific.w, Strength * 0.2 / step);
      random(local.specific.W, Strength * 0.2 / step);
    }
    for (auto& matrix : local.nApNm1) {
      random(matrix, Strength * 0.01 / step);
    }
    if constexpr (FactoredFlux<Cfg>) {
      for (auto& numbers : local.faceFluxNumbers) {
        random(numbers, 0.5);
      }
      random(local.cellFluxNumbers, Strength * 0.02 / step);
    }
    if (OwnTraceFluxes<Cfg> && position.global % 17 == 5) {
      information.ownTraceFluxes = 0b0101;
      for (auto& matrix : layer.template var<LTS::NeighboringIntegration>(Cfg())[cell].nAmNm1) {
        random(matrix, Strength * 0.01 / step);
      }
    }
  }

  /// Leaves no number in the buffers of the faces but what comes from the other rank, which is the
  /// same in every step.
  void fillBuffers(std::mt19937& rng) {
    for (auto& layer : storage_.leaves()) {
      LTS::withBuffersOf(layer, [&](auto bucket) { clearMemory<decltype(bucket)>(layer); });
    }
    std::normal_distribution<double> gauss(0.0, 0.1);
    std::vector<real> trace(Solver::FaceTraceSize);
    for (std::size_t cell = 0; cell < RemoteCells; ++cell) {
      std::ranges::generate(trace, [&] { return static_cast<real>(gauss(rng)); });
      auto* buffer =
          layerOf(HaloType::Ghost, 1).template var<LTS::FaceBuffersDevice>(Cfg())[cell][2];
      REQUIRE(buffer != nullptr);
      copyToDevice(buffer, trace);
    }
  }

  /// Fills the memory of a bucket or scratchpad of a layer on the device with what is no number.
  template <typename StorageT>
  static void clearMemory(LTS::Layer& layer) {
    const std::vector<real> values(layer.template getEntrySize<StorageT>() / sizeof(real),
                                   std::numeric_limits<real>::quiet_NaN());
    if (!values.empty()) {
      copyToDevice(static_cast<real*>(layer.template var<StorageT>(Cfg(), OnDevice)), values);
    }
  }

  /// The values are there once this returns, for the kernels on any stream.
  static void copyToDevice(real* target, const std::vector<real>& values) {
    memory::memcopyTyped(target,
                         values.data(),
                         values.size(),
                         memory::Memkind::DeviceGlobalMemory,
                         memory::Memkind::Standard);
  }

  initializer::ClusterLayout clusters_;
  LTS::Storage storage_;
  // (with the place in this list as the global number)
  std::vector<Position> cells_;
};

/// Sets from how many cells on a layer keeps the time derivatives that nobody reads on the chip, as
/// long as it exists.
class KeepingThreshold {
  public:
  KeepingThreshold(ConfigId config, std::size_t cells)
      : config_(config), before_(recording::derivativeKeepingThreshold(config)) {
    recording::setDerivativeKeepingThreshold(config, cells);
  }
  ~KeepingThreshold() { recording::setDerivativeKeepingThreshold(config_, before_); }
  KeepingThreshold(const KeepingThreshold&) = delete;
  auto operator=(const KeepingThreshold&) = delete;
  KeepingThreshold(KeepingThreshold&&) = delete;
  auto operator=(KeepingThreshold&&) = delete;

  private:
  ConfigId config_;
  std::size_t before_;
};

/// Which cells read integrals, and that each integral has a place of its own.
template <typename Cfg>
void checkExchange(ClusteredCells<Cfg>& cells, const recording::CorrectionForm& form) {
  using Solver = kernels::SolverOf<Cfg>;
  auto& storage = cells.storage();
  const recording::IntegralExchange integrals(storage, form, true);
  const recording::IntegralExchange atMost(storage, form, false);
  const auto expected = cells.expectedReaders(form);

  std::size_t readers = 0;
  // the readers with a neighbor of a smaller, the same, and a larger time step
  std::array<std::size_t, 3> kinds{};
  std::size_t acrossLayers = 0;
  for (std::size_t i = 0; i < expected.size(); ++i) {
    CAPTURE(i);
    const auto& cell = cells.cells()[i];
    REQUIRE(integrals.reads(cell) == expected[i]);
    if (!expected[i]) {
      continue;
    }
    ++readers;
    CHECK(atMost.reads(cell));
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto neighbor = cells.neighborOf(cell, face);
      if (neighbor != initializer::StoragePosition::NullPosition) {
        const auto own = cells.clusterOf(cell);
        const auto other = cells.clusterOf(neighbor);
        ++kinds[other + 1 - own];
        acrossLayers += own == other && neighbor.color != cell.color ? 1 : 0;
      }
    }
  }
  // (there are cells of each kind)
  CHECK(readers < expected.size());
  CHECK(std::ranges::all_of(kinds, [](auto count) { return count > 0; }));
  CHECK(acrossLayers > 0);

  std::vector<bool> substeps(MaxSubsteps + 1);
  for (auto& layer : storage.leaves(Ghost)) {
    CAPTURE(layer.id());
    const auto& ofLayer = integrals.ofLayer(layer.id());
    const auto count = ofLayer.count(layer.size());
    CHECK(count <= atMost.ofLayer(layer.id()).count(layer.size()));
    substeps[ofLayer.substeps] = true;
    std::vector<int> taken(count);
    const auto take = [&](std::size_t cell, BufferType type, std::size_t places) {
      const initializer::StoragePosition position(layer.id(), cell, 0);
      const auto* memory = integrals.template integralOf<Cfg>(position, type);
      const auto* start = integrals.template integralOf<Cfg>(
          initializer::StoragePosition(layer.id(), 0, 0), BufferType::StepIntegrals);
      REQUIRE(memory >= start);
      const auto offset = static_cast<std::size_t>(memory - start);
      REQUIRE(offset % Solver::IntegralsSize == 0);
      REQUIRE(offset / Solver::IntegralsSize + places <= count);
      for (std::size_t i = 0; i < places; ++i) {
        ++taken[offset / Solver::IntegralsSize + i];
      }
    };
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      take(cell, BufferType::StepIntegrals, 1);
    }
    for (const auto cell : ofLayer.summing) {
      take(cell, BufferType::AccumulatedIntegrals, 1);
    }
    for (const auto cell : ofLayer.dividing) {
      take(cell, BufferType::SubstepIntegrals, ofLayer.substeps);
    }
    CHECK(std::ranges::all_of(taken, [](int times) { return times == 1; }));
  }
  CHECK(substeps[2]);
  CHECK(substeps[4]);
}

/// That the cells have written the traces that somebody reads in a correction of the form `form`,
/// and no others.
template <typename Cfg>
void checkTraces(ClusteredCells<Cfg>& cells, const recording::CorrectionForm& form) {
  using namespace seissol::recording;
  const auto readers = cells.expectedReaders(form);
  const auto& positions = cells.cells();
  const auto reads = [&](const initializer::StoragePosition& cell) {
    return !cells.onOtherRank(cell) && readers[cell.global];
  };
  std::size_t left = 0;
  for (std::size_t i = 0; i < positions.size(); ++i) {
    CAPTURE(i);
    const auto& cell = positions[i];
    bool needed = !readers[i];
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      const auto neighbor = cells.neighborOf(cell, face);
      // (a neighbor with a smaller time step takes what the cell makes of its time derivatives)
      needed = needed || (neighbor != initializer::StoragePosition::NullPosition &&
                          cells.clusterOf(neighbor) >= cells.clusterOf(cell) && !reads(neighbor));
    }
    // the kernel for all outputs of a small layer writes the traces of all cells
    const bool atOnce =
        cells.storage()
            .layer(cell.color)
            .getConditionalTable()
            .contains(ConditionalKey(KernelNames::FaceTrace || KernelNames::FaceDisplacements));
    CHECK(cells.wroteTraces(cell) == (needed || atOnce));
    left += needed || atOnce ? 0 : 1;
  }
  if (kernels::Spacetime<Cfg>::KeepsDerivativesOnDevice &&
      derivativeKeepingThreshold(configIdOf<Cfg>()) == 0) {
    CHECK(left > 0);
  }
}

/// The unknowns after several steps with and without the time integrals of the neighbors.
template <typename Cfg>
void compareForms() {
  using real = Real<Cfg>;
  using Cells = ClusteredCells<Cfg>;
  // the largest unknown of a cell, and the largest difference to that of another run
  const auto compare = [](const std::vector<real>& expected, const std::vector<real>& actual) {
    REQUIRE(actual.size() == expected.size());
    double largest = 0;
    double deviation = 0;
    for (std::size_t i = 0; i < expected.size(); ++i) {
      REQUIRE(std::isfinite(expected[i]));
      REQUIRE(std::isfinite(actual[i]));
      largest = std::max(largest, std::abs(static_cast<double>(expected[i])));
      deviation = std::max(deviation, std::abs(static_cast<double>(actual[i]) - expected[i]));
    }
    return std::pair(largest, deviation);
  };

  std::vector<std::vector<real>> expected;
  {
    Cells cells;
    CHECK(std::ranges::none_of(cells.expectedReaders({}), [](bool reads) { return reads; }));
    const auto initial = cells.unknowns();
    cells.run({});
    expected = cells.unknowns();
    for (std::size_t cell = 0; cell < expected.size(); ++cell) {
      CAPTURE(cell);
      const auto [largest, change] = compare(expected[cell], initial[cell]);
      CHECK(change > 0.01 * largest);
    }
  }

  struct Variant {
    recording::CorrectionForm form;
    std::size_t leastKeeping{recording::NeverKeepDerivatives};
  };
  const std::vector<Variant> variants{
      {.form = {.leastIntegralReaders = 1}},
      // the predictor writes the integrals over the steps of a neighbor along
      {.form = {.leastIntegralReaders = 1}, .leastKeeping = 0},
      // the cells of the copy layer leave no more than the integrals over their own steps
      {.form = {.leastIntegralReaders = Cells::MoreThanCopy}, .leastKeeping = 0},
  };
  for (std::size_t i = 0; i < variants.size(); ++i) {
    CAPTURE(i);
    const auto& [form, leastKeeping] = variants[i];
    const KeepingThreshold threshold(configIdOf<Cfg>(), leastKeeping);
    Cells cells;
    checkExchange<Cfg>(cells, form);
    cells.run(form);
    checkTraces<Cfg>(cells, form);

    const auto result = cells.unknowns();
    for (std::size_t cell = 0; cell < expected.size(); ++cell) {
      CAPTURE(cell);
      const auto [largest, deviation] = compare(expected[cell], result[cell]);
      CHECK(deviation <= 100 * std::numeric_limits<real>::epsilon() * largest);
    }
  }
}

/// When a layer reads the time integrals.
template <typename Cfg>
void checkThreshold() {
  using namespace seissol::recording;
  using kernels::FaceOutputBatches;
  constexpr bool Joins = kernels::Spacetime<Cfg>::JoinsStepsOnDevice;
  constexpr auto Best =
      PrefersIntegrals<Cfg> ? FaceOutputBatches<Cfg>::MostMergedCells + 1 : NeverReadIntegrals;

  CHECK(leastIntegralReaders<Cfg>({}) == NeverReadIntegrals);
  CHECK(leastIntegralReaders<Cfg>({.leastIntegralReaders = std::nullopt}) == Best);
  CHECK(leastIntegralReaders<Cfg>({.leastIntegralReaders = 5}) == 5);
  // with joined steps, the integrals of the next step are in their place
  CHECK(leastIntegralReaders<Cfg>({.joinsSteps = true, .leastIntegralReaders = 5}) ==
        (Joins ? NeverReadIntegrals : 5));

  // the traces of neighbors with a larger time step go behind the integrals that have to stay
  constexpr auto Size = kernels::SolverOf<Cfg>::IntegralsSize;
  CHECK(evaluatedTracesStart<Cfg>(7, {}) == 0);
  CHECK(evaluatedTracesStart<Cfg>(7, {.leastIntegralReaders = 100}) == 7 * Size);
  CHECK(evaluatedTracesStart<Cfg>(7, {.joinsSteps = true}) == (Joins ? 7 * Size : 0));
}

} // namespace neighborintegralstest

TEST_CASE("On GPUs the correctors can read the time integrals of the neighbors" *
          doctest::test_suite("kernel")) {
  auto& api = ::device::DeviceInstance::instance().api();
  api.setDevice(0);
  api.initialize();
  forEachConfig([&](auto cfg) {
    using Cfg = decltype(cfg);
    if constexpr (kernels::ReadsNeighborIntegrals<Cfg>) {
      CAPTURE(configName(configValue(configIdOf<Cfg>())));
      neighborintegralstest::checkThreshold<Cfg>();
      neighborintegralstest::compareForms<Cfg>();
    } else {
      CHECK(recording::leastIntegralReaders<Cfg>({.leastIntegralReaders = 1}) ==
            recording::NeverReadIntegrals);
    }
  });
  // as in main(); otherwise, the device is torn down only by static destructors at exit
  api.finalize();
}

} // namespace seissol::unit_test

#endif // ACL_DEVICE
