// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_SIMULATION_MEMORYMANAGER_H_
#define SEISSOL_SRC_SIMULATION_MEMORYMANAGER_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/InputAux.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/BoundaryStorage.h"

#include <memory>
#include <mpi.h>
#include <optional>
#include <utility>
#include <utils/logger.h>
#include <vector>

namespace seissol {
class SeisSol;
namespace initializer {

/**
 * Holds the storages of a run: those of its cells, of their boundary conditions and of the free
 * surface, with the global data of the kernels, the initial conditions, and the layout of the time
 * clusters. The faces of the features lie in storages of their own.
 */
class MemoryManager {
  private: // explicit private for unit tests
  seissol::SeisSol& seissolInstance_;

  //! memory allocator
  seissol::memory::ManagedAllocator memoryAllocator_;

  /*
   * Cross-cluster
   */
  //! global data of every configuration
  GlobalDataStore globalData_;

  //! Memory organization storage
  LTS::Storage ltsStorage_;
  LTS::Backmap backmap_;

  // the initial conditions of the cells of each configuration, by its id
  std::vector<std::vector<std::unique_ptr<physics::InitialField>>> iniConds_;

  Boundary::Storages boundaryStorages_;

  SurfaceLTS::Storage surfaceStorage_;

  std::optional<ClusterLayout> layout_;

  std::optional<SimulationSettings> simulationSettings_;

  public:
  /**
   * Default constructor
   **/
  explicit MemoryManager(seissol::SeisSol& instance);

  /**
   * Initialization function, which allocates memory for the global matrices and initializes them.
   **/
  void initialize();

  /**
   * Gets the global data of the configuration `Cfg` on both host and device.
   **/
  template <typename Cfg>
  CompoundGlobalData<Cfg> globalData() {
    return globalData_.get<Cfg>();
  }

  /// The global data of all configurations.
  GlobalDataStore& globalDataStore() { return globalData_; }

  void setClusterLayout(const ClusterLayout& extLayout) { layout_.emplace(extLayout); }

  ClusterLayout& clusterLayout() { return layout_.value(); }

  void setSimulationSettings(const SimulationSettings& settings) {
    simulationSettings_.emplace(settings);
  }

  /// The settings of the simulations, as the cells are laid out for them.
  [[nodiscard]] const SimulationSettings& simulationSettings() const {
    return simulationSettings_.value();
  }

  LTS::Storage& ltsStorage() { return ltsStorage_; }

  LTS::Backmap& backmap() { return backmap_; }

  SurfaceLTS::Storage& surfaceStorage() { return surfaceStorage_; }

  Boundary::Storages& boundaryStorages() { return boundaryStorages_; }

  /// Sets the initial conditions of the cells of the configuration `config`.
  void setInitialConditions(ConfigId config,
                            std::vector<std::unique_ptr<physics::InitialField>>&& iniConds) {
    iniConds_.at(config) = std::move(iniConds);
  }

  /// The initial conditions of the cells of the configuration `config`; the reference stays valid.
  const std::vector<std::unique_ptr<physics::InitialField>>& initialConditions(ConfigId config) {
    return iniConds_.at(config);
  }

  /// The initial conditions of the cells of every configuration, by its id.
  const std::vector<std::vector<std::unique_ptr<physics::InitialField>>>& initialConditions() {
    return iniConds_;
  }

  /// Copies the data of the storages of the cells and their faces, and those of the features, to
  /// `place` (the device, or the host).
  void synchronizeTo(seissol::initializer::AllocationPlace place);
};
} // namespace initializer
} // namespace seissol

#endif // SEISSOL_SRC_SIMULATION_MEMORYMANAGER_H_
