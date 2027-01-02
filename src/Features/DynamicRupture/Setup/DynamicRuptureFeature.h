// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREFEATURE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREFEATURE_H_

#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Modules/Modules.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Compute/FaceClusterFactory.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Output/CohesiveZoneReport.h"
#include "Features/DynamicRupture/Output/ConvergenceReport.h"
#include "Features/DynamicRupture/Output/FaultEnergies.h"
#include "Features/DynamicRupture/Output/FaultOutputParameters.h"
#include "Features/DynamicRupture/Output/OutputManager.h"
#include "Features/DynamicRupture/Setup/Initializer/BaseDRInitializer.h"
#include "Features/DynamicRupture/Solver/DynamicRuptureClusterFactory.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "WavePropagation/Output/DofSync.h"
#include "WavePropagation/Output/Energies.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace seissol::dr {

/// The outputs of a fault that a run writes: its whole surface (elementwise), if it does, and its
/// receivers (pickpoints), by the names of their outputs; written as `writer` says. The energy
/// output stops the run once the faults are at rest as `stop` says.
struct FaultOutputs {
  std::optional<seissol::initializer::parameters::ElementwiseFaultParameters> elementwise;
  std::vector<std::pair<std::string, seissol::initializer::parameters::PickpointParameters>>
      pickpoints;
  output::FaultWriterSettings writer;
  output::FaultStop stop;
};

/**
 * The dynamic rupture as a feature of a run: the faces of the faults of the mesh in a storage of
 * their own, with the friction law and the outputs on the faults, and the clusters of these faces;
 * and the energies of the faults for the energy output (output::FaultEnergies). A run without a
 * fault has no faces, so no clusters.
 */
class DynamicRuptureFeature : public solver::Feature, public writer::EnergyContribution {
  public:
  /// The faults of `mesh` with the friction law that `parameters` describe, in `copyCount` copies
  /// of the faces for the simulations of the run `run`, until `endTime`; with the outputs
  /// `outputs`, of the DOFs that `dofSync` brings up to date.
  DynamicRuptureFeature(RunContext& run,
                        const seissol::initializer::parameters::DRParameters& parameters,
                        const geometry::MeshReader& mesh,
                        const FaultOutputs& outputs,
                        writer::DofSync& dofSync,
                        std::size_t copyCount,
                        GlobalDataStore& globalData,
                        double endTime);

  [[nodiscard]] const char* name() const override { return "dynamic rupture"; }

  /// the faces of the faults: of the plus side, in the layer of the copy cells where one of their
  /// sides is a ghost cell (see layoutDR()), in the order of the faults and of the copies; or all
  /// faces of a time cluster in its interior layer (see combineCopyInteriorDR()), by default where
  /// its cells are in one layer as well
  void layoutFaces(const solver::FaceLayout& layout) override;

  [[nodiscard]] solver::FaceClusterFactory* faceClusters() override { return &clusters_.value(); }

  /// the matrices of the faces, and the initial state of the friction law
  void initModel(const geometry::MeshReader& mesh,
                 LTS::Storage& cells,
                 const LTS::Backmap& backmap) override;

  /// the batches of the faces of the faults (see recordFaceBatches())
  void recordBatches(LTS::Storage& cells) override;

  void synchronizeTo(seissol::initializer::AllocationPlace place, void* stream) override;

  /// the outputs on the faults: their whole surface and their receivers; and in the log, where the
  /// solve of the friction law does not converge, and how well the mesh resolves the cohesive zones
  void initOutputs(const solver::OutputSetup& setup) override;

  /// keeps the state of the faults at the start, which the samples of their receivers in the first
  /// time step need
  void startOutputs(double time) override;

  /// the faces of the faults in a tree of their own ("dynrup"), with the state of the friction law
  void registerCheckpoint(io::instance::checkpoint::CheckpointManager& checkpoint,
                          LTS::Storage& cells) override;

  /// what the outputs in the log have found, under "faults"
  void summarize(monitoring::RunSummary& summary) override;

  void addEnergies(writer::EnergiesStorage& energies, std::size_t simulationCount) override {
    energies_.addEnergies(energies, simulationCount);
  }

  void addHostData(seissol::initializer::HostData& hostData) override {
    energies_.addHostData(hostData);
  }

  void computeEnergies(writer::EnergiesStorage& energies, bool volume) override {
    energies_.computeEnergies(energies, volume);
  }

  void energiesSummed(const writer::EnergiesStorage& energies, double time) override {
    energies_.energiesSummed(energies, time);
  }

  void printEnergies(const writer::EnergiesStorage& energies,
                     std::size_t sim,
                     const writer::EnergyPrinting& printing,
                     bool volume) const override {
    energies_.printEnergies(energies, sim, printing, volume);
  }

  [[nodiscard]] bool mayStop() override { return energies_.mayStop(); }

  /// the faces of the faults
  [[nodiscard]] DynamicRupture::Storage& storage() { return storage_; }

  /// where the faces of the faults of the mesh are in storage()
  [[nodiscard]] DynamicRupture::Backmap& backmap() { return backmap_; }

  /// the outputs on the faults
  [[nodiscard]] output::OutputManager& outputs() { return *output_; }

  private:
  Modules& modules_;
  std::shared_ptr<seissol::initializer::parameters::DRParameters> parameters_;
  DynamicRupture::Storage storage_;
  output::FaultEnergies energies_;
  DynamicRupture::Backmap backmap_;
  std::unique_ptr<DynamicRupture> descriptor_;
  std::unique_ptr<dr::initializer::BaseDRInitializer> initializer_;
  friction_law::FrictionSolverFactory frictionLaw_;
  std::unique_ptr<output::OutputManager> output_;
  //! for the laws that iterate, the rate-and-state ones
  std::optional<output::ConvergenceReport> convergence_;
  std::optional<output::CohesiveZoneReport> cohesiveZone_;
  std::size_t copyCount_;
  //! SEISSOL_ICCOMBINE_DR: below how many faces the two layers of a time cluster get combined;
  //! unless it is set, the faces follow the cells
  std::optional<std::size_t> combineThreshold_;
  // (made once the friction law and the outputs exist, which it keeps references to)
  std::optional<DynamicRuptureClusterFactory> clusters_;
};

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_DYNAMICRUPTUREFEATURE_H_
