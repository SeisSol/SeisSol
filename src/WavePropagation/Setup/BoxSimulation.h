// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOXSIMULATION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOXSIMULATION_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Halo/HaloCommunication.h"
#include "Core/TimeStepping/Layout/ClusterLayout.h"
#include "Core/TimeStepping/TimeManager.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/WaveClusterFactory.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <vector>

namespace seissol::solver {

/// What box BoxSimulation simulates.
struct BoxSimulationSpec {
  //! the unit cubes of the box along x, y and z, each cut into six cells (see
  //! geometry::BoxMeshSpec); the box is periodic, so at least three along each axis
  std::array<std::size_t, Cell::Dim> cubes{6, 4, 3};
  //! the wave speeds of the rows of cubes along y, one after the other, repeated as often as there
  //! are rows: the time steps of their cells, and with them the time clusters
  std::vector<double> waveSpeeds{1.0};
  //! the rate between the time steps of neighboring time clusters
  std::uint64_t rate{2};
  //! the CFL number of the time steps
  double cfl{0.5};
};

/**
 * A simulation of the wave propagation alone, on all ranks, without a parameter file or a mesh
 * file: a periodic box of unit cubes (see geometry::readBoxMesh()) in the configuration `config`,
 * every row of cubes along y of an isotropic material of unit density and a wave speed of its own,
 * set up as a run sets up its cells: the time clusters from the time steps of the cells, the
 * partition (a slab of the box along x on every rank), the layers of the cells with their halo, and
 * their materials and matrices. The time manager of the simulation steps the clusters in the run
 * `run`: on the device of a GPU build (with the batches and scratchpads of the cells there; the
 * halo goes through the buffers on the device, which needs an MPI that reads them), on the host
 * otherwise. The engine test and the proxy run it.
 *
 * It does not run in the configurations with a poroelastic material.
 */
class BoxSimulation {
  public:
  /// Sets up the simulation; collective.
  BoxSimulation(RunContext& run, ConfigId config, const BoxSimulationSpec& spec);
  ~BoxSimulation();

  BoxSimulation(const BoxSimulation&) = delete;
  BoxSimulation(BoxSimulation&&) = delete;
  auto operator=(const BoxSimulation&) = delete;
  auto operator=(BoxSimulation&&) = delete;

  /// The time clusters.
  [[nodiscard]] const initializer::ClusterLayout& clusterLayout() const {
    return clusterLayout_.value();
  }

  /// The cells of the mesh on this rank, with their time clusters.
  [[nodiscard]] const geometry::MeshReader& mesh() const { return *mesh_; }

  /// The layers of the cells.
  [[nodiscard]] LTS::Storage& storage() { return storage_; }

  [[nodiscard]] TimeManager& timeManager() { return *timeManager_; }

  /**
   * Sets the unknowns of all cells to the state that is constant in space with the values `state`
   * of the first quantities (by their order in the configuration), and the others 0, in all
   * simulations.
   */
  void setConstantState(const std::vector<double>& state);

  /// Advances all clusters to the time `time` from where they are (0 at first); collective.
  void advanceTo(double time);

  /// The largest difference of an unknown of a cell of this rank (its copies excepted) from the
  /// constant state `state` (see setConstantState()).
  [[nodiscard]] double maxDeviationFrom(const std::vector<double>& state);

  private:
  /// copies the data of the cells to `place` (on a device; nothing otherwise)
  void synchronizeTo(initializer::AllocationPlace place);

  RunContext& run_;
  ConfigId config_;
  FaceMap faceMap_;
  std::unique_ptr<geometry::MeshReader> mesh_;
  std::optional<initializer::ClusterLayout> clusterLayout_;
  LTS::Storage storage_;
  LTS::Backmap backmap_;
  HaloCommunication halo_;
  memory::ManagedAllocator allocator_;
  GlobalDataStore globalData_;
  std::vector<std::vector<std::unique_ptr<physics::InitialField>>> initialConditions_;
  std::unique_ptr<WaveClusterFactory> cellClusters_;
  // last, so that it goes first: its clusters work on the members above
  std::unique_ptr<TimeManager> timeManager_;
  bool started_{false};
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOXSIMULATION_H_
