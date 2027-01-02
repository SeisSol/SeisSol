// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_FEATURE_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_FEATURE_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Colormap.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Layout/CellLayout.h"
#include "Core/TimeStepping/Layout/MeshLayout.h"

#include <cstddef>
#include <string>

namespace seissol::monitoring {
class RunSummary;
} // namespace seissol::monitoring

namespace seissol::solver {

class TimeManager;

/**
 * What a feature lays out the faces of a storage of its own by (see Feature::layoutFaces()): the
 * cells of the mesh `mesh` in the storage `cells`, where `backmap` finds them, with the layers
 * `colors` gives them in `colorMap`, in `copyCount` copies each; on a device, the layers of a
 * storage share their scratchpads as `scratchpads` says. `combined` tells which copy layers took
 * the cells of the interior layer of their time cluster (see initializer::combineCopyInterior());
 * its list is empty if the run does not combine its layers.
 */
struct FaceLayout {
  const geometry::MeshReader& mesh;
  const initializer::CellColors& colors;
  const initializer::LTSColorMap& colorMap;
  LTS::Storage& cells;
  LTS::Backmap& backmap;
  std::size_t copyCount;
  initializer::ScratchpadSharing scratchpads;
  const initializer::CombinedLayers& combined;
};

/**
 * What a feature sets up its outputs with (see Feature::initOutputs()): the cells of the mesh
 * `mesh` in the storage `cells`, where `backmap` finds them, for `simulationCount` simulations, of
 * which a cell fuses `fusedCount`, from time steps of at least `minimumTimestep` until `endTime`;
 * the files of earlier runs get backed up with `backupTimeStamp`.
 */
struct OutputSetup {
  geometry::MeshReader& mesh;
  LTS::Storage& cells;
  LTS::Backmap& backmap;
  std::size_t simulationCount;
  std::size_t fusedCount;
  double minimumTimestep;
  double endTime;
  std::string backupTimeStamp;
};

/**
 * A feature of a simulation, such as the plasticity or the dynamic rupture: what it adds to the
 * storage of the cells and to the clusters of the time stepping. The composition of a run makes
 * its features from the parameters, and calls each hook on all of them in their order.
 */
class Feature {
  public:
  Feature() = default;
  virtual ~Feature() = default;

  Feature(const Feature&) = delete;
  Feature(Feature&&) = delete;
  auto operator=(const Feature&) = delete;
  auto operator=(Feature&&) = delete;

  /// the name of the feature, for the log
  [[nodiscard]] virtual const char* name() const = 0;

  /// adds the variables of the feature to the storage of the cells, before it gets allocated
  virtual void addStorage(LTS::Storage& /*cells*/) {}

  /// how many values the feature keeps behind the derivatives of every cell of the configuration
  /// `config`, a multiple of the alignment: what the faces of the cell read with them, also those
  /// on other ranks (see LTS::Derivatives); at most one feature of a run keeps any
  [[nodiscard]] virtual std::size_t valuesBehindDerivatives(ConfigId /*config*/) const { return 0; }

  /// notes what the feature needs on the cells of `cells` (e.g. which of them may yield), once
  /// they are laid out in their layers; before their scratchpads get sized on a device
  virtual void layoutCells(LTS::Storage& /*cells*/) {}

  /// lays out the faces of the feature in a storage of its own (see Faces), once the cells are laid
  /// out, with their scratchpads on a device
  virtual void layoutFaces(const FaceLayout& /*layout*/) {}

  /// the clusters of faces the feature makes, if any; asked for when the clusters get added
  [[nodiscard]] virtual FaceClusterFactory* faceClusters() { return nullptr; }

  /// adds the work of the feature to the clusters of the cells of `cells`, once they exist
  virtual void addStages(TimeManager& /*timeManager*/, LTS::Storage& /*cells*/) {}

  /// sets up what the feature takes from the model of the run, once the cells of the mesh `mesh` in
  /// `cells` (where `backmap` finds them) have their materials and their matrices, e.g. the
  /// matrices and the initial state of its faces
  virtual void initModel(const geometry::MeshReader& /*mesh*/,
                         LTS::Storage& /*cells*/,
                         const LTS::Backmap& /*backmap*/) {}

  /// sets up what the feature adds to the run once the cells of `cells` have their materials (the
  /// side conditions of the run), e.g. its sources in the cells; work it adds to the clusters comes
  /// after that of addStages()
  virtual void initSideConditions(TimeManager& /*timeManager*/, LTS::Storage& /*cells*/) {}

  /// sets the sizes of the scratchpads that the feature needs on a device in the layers of `cells`,
  /// once the cells are set up; the storage allocates them afterwards
  virtual void sizeScratchpads(LTS::Storage& /*cells*/) {}

  /// records the batches of the work of the feature on a device: on the layers of `cells` (once
  /// their scratchpads exist), and on its own storages
  virtual void recordBatches(LTS::Storage& /*cells*/) {}

  /// copies the data of its own storages to `place` (the device, or the host), on the stream
  /// `stream` of the device, as the storage of the cells gets copied
  virtual void synchronizeTo(initializer::AllocationPlace /*place*/, void* /*stream*/) {}

  /// sets up the outputs of the feature, besides those of the wave propagation
  virtual void initOutputs(const OutputSetup& /*setup*/) {}

  /// starts the outputs of the feature with the simulation, at the time `time` (that of the
  /// checkpoint the run starts from, if any), before the first time step
  virtual void startOutputs(double /*time*/) {}

  /// registers what the checkpoints hold of the feature in `checkpoint`, after the variables of
  /// the cells of `cells` (the tree "lts"), e.g. its own variables of the cells or a tree of its
  /// own
  virtual void registerCheckpoint(io::instance::checkpoint::CheckpointManager& /*checkpoint*/,
                                  LTS::Storage& /*cells*/) {}

  /// adds what the feature has to say of the run to the summary of it, at its end
  virtual void summarize(monitoring::RunSummary& /*summary*/) {}
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_FEATURE_H_
