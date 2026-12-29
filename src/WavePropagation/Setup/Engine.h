// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_ENGINE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_ENGINE_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/RunConfigs.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/Layout/Halo.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"
#include "Core/TimeStepping/TimeManager.h"
#include "WavePropagation/Output/DofSync.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Setup/FaceSamples.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/WavePropagationParameters.h"

#include <cstddef>
#include <cstdlib>
#include <functional>
#include <memory>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol::solver {

/// What an Engine lays its cells out by (see Engine::layOut()).
struct EngineLayout {
  //! the cells of this rank, with their time clusters, and the ghost cells; has to outlive the
  //! engine
  const geometry::MeshReader& mesh;
  //! the configurations that the cells of the mesh groups compute in, or in companions of
  const initializer::parameters::RunConfigs& configs;
  //! the time clusters, which the mesh is partitioned by
  const initializer::ClusterLayout& clusters;
  //! how the cells hold the simulations
  const SimulationSettings& simulations;
  //! the parameters of the wave propagation
  const initializer::parameters::WavePropagationParameters& wavePropagation;
  //! whether the storage of the cells keeps snapshots of what changes, for outputs on a thread of
  //! their own (see keepOutputSnapshots())
  bool snapshots{false};
  //! moves the interior cells of time clusters into their copy layers, where that pays off (see
  //! initializer::combineCopyInterior()); by default, no layers are combined
  std::function<initializer::CombinedLayers(initializer::MeshLayout&,
                                            const initializer::LTSColorMap&)>
      combineLayers{nullptr};
};

/// What an Engine takes from the model of a simulation besides the materials of the cells (see
/// Engine::initModel()).
struct EngineModel {
  //! the conditions of the Dirichlet faces, and which of them each simulation takes (see
  //! initializer::initializeBoundaryMappings())
  std::vector<std::optional<initializer::DirichletCondition>> dirichletConditions;
  std::vector<std::size_t> conditionOfSimulation;
  //! the material at the points of the faces of the cells, for those that carry their flux there
  initializer::FaceSamples faceSamples;
  //! the cells of the mesh whose faces the output of the surface writes (see
  //! FreeSurfaceIntegrator::initialize()); by default, all of them
  std::function<bool(std::size_t)> isWritten{[](std::size_t /*cell*/) { return true; }};
};

/**
 * What computes a simulation: the cells of this rank in their storage, with those of the faces of
 * their boundary conditions and of the surface; the global data of the kernels and the initial
 * conditions; the features; and the time manager with the clusters that advance all of them.
 *
 * Every simulation has one, whoever composes it: a run of SeisSol, from its parameter file and its
 * mesh (SeisSol::engine()), and a BoxSimulation, from a box in memory. Its parts exist from the
 * start, so that they may refer to each other; they get filled on all ranks together, in this
 * order:
 *
 * 1. addFeature() adds the features, in the order that their hooks run in;
 * 2. layOut() lays the cells out in their layers, with the faces of the features, and makes the
 *    clusters;
 * 3. the composition sets the materials of the cells (LTS::MaterialData and LTS::Material, and
 *    LTS::NodalMaterialData where the run takes the material at the points of the cells);
 * 4. initModel() sets up what the kernels take from the materials, e.g. the matrices of the cells;
 * 5. the composition sets the unknowns of the cells, and the initial conditions if there are any;
 * 6. synchronizeTo() brings all of it to the device, if there is one.
 *
 * From then on, the time manager advances the simulation.
 */
class Engine {
  public:
  /// An engine without cells in the run `run`, which has to outlive it.
  explicit Engine(RunContext& run);

  /// Ends the time manager, which gives back what its clusters hold of the device and of MPI, and
  /// frees the storages; collective, before both get finalized.
  ~Engine();

  Engine(const Engine&) = delete;
  Engine(Engine&&) = delete;
  auto operator=(const Engine&) = delete;
  auto operator=(Engine&&) = delete;

  /// Adds a feature, after those added before; only before layOut().
  void addFeature(std::unique_ptr<Feature> feature);

  /// Sets up the global data of the kernels, lays out the cells of the mesh in their storage and
  /// the faces of the features and of the boundary conditions in theirs, sets up the halo exchange,
  /// and makes the clusters of the time manager, with the work that the features add to them.
  /// Collective.
  void layOut(const EngineLayout& layout);

  /// Sets up what the kernels take from the model, once the cells have their materials: the maps
  /// of the boundary conditions, the faces of the surface, the matrices of the cells, what the
  /// features take from the model, and on a device, the scratchpads and the batches. Collective.
  void initModel(const EngineModel& model);

  /// Copies the data of all storages, those of the features included, to `place` (the device, or
  /// the host); does nothing without a device.
  void synchronizeTo(initializer::AllocationPlace place);

  /// The time clusters of the cells, once they are laid out.
  [[nodiscard]] const initializer::ClusterLayout& clusterLayout() const {
    return clusterLayout_.value();
  }

  /// How the cells hold the simulations, once they are laid out.
  [[nodiscard]] const SimulationSettings& simulationSettings() const {
    return simulationSettings_.value();
  }

  /// The global data of the kernels, of every configuration that cells compute in.
  [[nodiscard]] GlobalDataStore& globalDataStore() { return globalData_; }

  /// The storage of the cells.
  [[nodiscard]] LTS::Storage& ltsStorage() { return ltsStorage_; }

  /// Where the cells of the mesh lie in their storage.
  [[nodiscard]] LTS::Backmap& backmap() { return backmap_; }

  /// The storages of the faces of the boundary conditions that keep data of their own, one per
  /// face type.
  [[nodiscard]] Boundary::Storages& boundaryStorages() { return boundaryStorages_; }

  /// The storage of the faces that keep a displacement.
  [[nodiscard]] SurfaceLTS::Storage& surfaceStorage() { return surfaceStorage_; }

  /// The faces of the surface, for their output.
  [[nodiscard]] FreeSurfaceIntegrator& freeSurfaceIntegrator() { return freeSurfaceIntegrator_; }

  /// What brings the unknowns of the ghost cells up to date, for the outputs that read them.
  [[nodiscard]] writer::DofSync& dofSync() { return dofSync_; }

  /// Sets the initial conditions of the cells of the configuration `config`.
  void setInitialConditions(ConfigId config,
                            std::vector<std::unique_ptr<physics::InitialField>>&& conditions) {
    initialConditions_.at(config) = std::move(conditions);
  }

  /// The initial conditions of the cells of every configuration, by its id; the reference stays
  /// valid.
  [[nodiscard]] const std::vector<std::vector<std::unique_ptr<physics::InitialField>>>&
      initialConditions() const {
    return initialConditions_;
  }

  /// The features, in the order their hooks run in.
  [[nodiscard]] const std::vector<std::unique_ptr<Feature>>& features() const { return features_; }

  /// The feature of the type `FeatureT`, for what the composition sets up of it itself.
  template <typename FeatureT>
  [[nodiscard]] FeatureT& feature() const {
    for (const auto& feature : features_) {
      if (auto* found = dynamic_cast<FeatureT*>(feature.get()); found != nullptr) {
        return *found;
      }
    }
    logError() << "The simulation has no feature of the type it looks for.";
    std::abort();
  }

  /// The time manager, which advances the simulation.
  [[nodiscard]] TimeManager& timeManager() { return timeManager_; }

  private:
  RunContext& run_;

  // not owned; null before layOut()
  const geometry::MeshReader* mesh_{nullptr};
  std::optional<initializer::ClusterLayout> clusterLayout_;
  std::optional<SimulationSettings> simulationSettings_;
  initializer::parameters::WavePropagationParameters wavePropagation_;

  memory::ManagedAllocator allocator_;
  GlobalDataStore globalData_;
  LTS::Storage ltsStorage_;
  LTS::Backmap backmap_;
  Boundary::Storages boundaryStorages_;
  SurfaceLTS::Storage surfaceStorage_;
  FreeSurfaceIntegrator freeSurfaceIntegrator_;
  std::vector<std::vector<std::unique_ptr<physics::InitialField>>> initialConditions_;
  writer::DofSync dofSync_;
  std::vector<std::unique_ptr<Feature>> features_;

  // last, so that it goes first: its clusters work on the members above
  TimeManager timeManager_;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_ENGINE_H_
