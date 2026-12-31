// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOXSIMULATION_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOXSIMULATION_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Constants.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Run/Context.h"
#include "WavePropagation/Setup/Engine.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <vector>

namespace seissol::solver {

/// What box BoxSimulation simulates.
struct BoxSimulationSpec {
  //! the unit cubes of the box along x, y and z, each cut into six cells (see
  //! geometry::BoxMeshSpec); at least three along an axis that the box is periodic along
  std::array<std::size_t, Cell::Dim> cubes{6, 4, 3};
  //! what closes the box at both ends of each axis, e.g. FaceType::Fixed; if FaceType::Regular, it
  //! is periodic along the axis
  std::array<FaceType, Cell::Dim> ends{FaceType::Regular, FaceType::Regular, FaceType::Regular};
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
 * file: a box of unit cubes (see geometry::readBoxMesh()) in the configuration `config`,
 * every row of cubes along y of an isotropic material of unit density (in a porous solid, of the
 * grains) and a wave speed of its own. It composes an Engine as a run of SeisSol does: the time
 * clusters from the time steps of the cells, the partition (a slab of the box along x on every
 * rank), the layers of the cells with their halo, and their materials and matrices. The time
 * manager of the engine steps the clusters: on the device of a GPU build (the halo goes through the
 * buffers on the device, which needs an MPI that reads them), on the host otherwise. The engine
 * test and the proxy run it.
 */
class BoxSimulation {
  public:
  /// Sets up the simulation in the run `run`, which has to outlive it; collective, as is its end.
  BoxSimulation(RunContext& run, ConfigId config, const BoxSimulationSpec& spec);

  /// The cells of the mesh on this rank, with their time clusters.
  [[nodiscard]] const geometry::MeshReader& mesh() const { return *mesh_; }

  /// What computes the simulation: its cells and their time stepping.
  [[nodiscard]] Engine& engine() { return engine_; }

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
  ConfigId config_;
  FaceMap faceMap_;
  std::unique_ptr<geometry::MeshReader> mesh_;
  // after the mesh, which it refers to
  Engine engine_;
  bool started_{false};
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_BOXSIMULATION_H_
