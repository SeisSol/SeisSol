// SPDX-FileCopyrightText: 2014 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Sebastian Rettenberger

#ifndef SEISSOL_SRC_SIMULATION_SEISSOL_H_
#define SEISSOL_SRC_SIMULATION_SEISSOL_H_

#include "Alignment.h"
#include "Core/IO/AsyncIO.h"
#include "Core/IO/Manager.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Modules/Modules.h"
#include "Core/Monitoring/Counters.h"
#include "Core/Monitoring/EnergyMeter.h"
#include "Core/Monitoring/EpochSynchronization.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/MiniSeisSolWriter.h"
#include "Core/Monitoring/RunSummary.h"
#include "Core/Parallel/Pin.h"
#include "Core/Parallel/SystemInfo.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Clustering/VertexWeights/MeasuredCellCosts.h"
#include "Core/TimeStepping/Feature.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/InitialConditions/Output/AnalysisWriter.h"
#include "Simulation/EnergyOutput.h"
#include "Simulation/MemoryManager.h"
#include "Simulation/Parameters/SeisSolParameters.h"
#include "Simulation/Simulator.h"
#include "WavePropagation/Output/DofSync.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Output/ReceiverWriter.h"

#include <cstdint>
#include <cstdlib>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <utils/env.h>
#include <utils/logger.h>
#include <vector>

/// The code of SeisSol, and what the code generator makes for it.
namespace seissol {

namespace geometry {
class MeshReader;
} // namespace geometry

/**
 * A run of SeisSol: the services of a RunContext, and the parts it is composed of, such as the
 * parameters, the mesh, the storages, the time manager, the features and the outputs, which find
 * each other through it.
 *
 * main() makes one per run, once MPI is initialized; init() sets it up,
 * initprocedure::seissolMain() initializes and simulates, and finalize() ends it.
 *
 * The services are those of a base class, so that every member finds them set up, while it is
 * constructed (some read their settings from the environment there) as well as while it is
 * destroyed, whatever order the members are declared in.
 */
class SeisSol : public RunContext {
  public:
  /**
   * Cleanup data structures
   */
  ~SeisSol() override;

  /**
   * Logs how the run uses its nodes, calls the hooks after the MPI initialization, and sets up the
   * asynchronous IO and the global data of the kernels. Collective; false if this rank is an MPI
   * executor that does not contribute to the computation (see io::AsyncIO::initDispatcher()).
   */
  bool init();

  /**
   * Finalize SeisSol; and MPI with it, unless another instance runs after this one (see
   * discretization.vertexweightcycles). Collective.
   */
  void finalize(bool finalizeMpi = true);

  /**
   * The costs of the cells measured in the run before (in this process), which partition the mesh
   * of this run; none by default. They have to outlive the initialization.
   */
  void setMeasuredCosts(const initializer::MeasuredCellCosts* costs) { measuredCosts_ = costs; }
  [[nodiscard]] const initializer::MeasuredCellCosts* measuredCosts() const {
    return measuredCosts_;
  }

  /**
   * Makes this run a short one that measures what the cells cost, for the partition of the next
   * one: it runs `steps` time steps of the largest time cluster, and keeps the costs (cellCosts()).
   */
  void setMeasuringSteps(unsigned steps) { measuringSteps_ = steps; }
  [[nodiscard]] std::optional<unsigned> measuringSteps() const { return measuringSteps_; }

  //! what the cells cost in this run, where it measured that
  std::optional<initializer::MeasuredCellCosts>& cellCosts() { return cellCosts_; }

  /// Makes the run start from the checkpoint `file`; to be called before
  /// initprocedure::seissolMain(), which reads the checkpoint.
  void loadCheckpoint(const std::string& file);

  initializer::MemoryManager& memoryManager() { return *memoryManager_; }

  solver::TimeManager& timeManager() { return timeManager_; }

  Simulator& simulator() { return simulator_; }

  solver::FreeSurfaceIntegrator& freeSurfaceIntegrator() { return freeSurfaceIntegrator_; }

  writer::AnalysisWriter& analysisWriter() { return analysisWriter_; }

  /// A new writer of an output of receivers, which the run keeps until its end.
  writer::ReceiverWriter& addReceiverWriter() { return receiverWriters_.emplace_back(*this); }

  /**
   * What brings the unknowns of the ghost cells up to date, for the outputs that read them
   */
  writer::DofSync& dofSync() { return dofSync_; }

  /**
   * Get the energy writer module
   */
  writer::EnergyOutput& energyOutput() { return energyOutput_; }

  /**
   * Get the counters of the run: the work it does and what it costs
   */
  monitoring::Counters& counters() { return counters_; }

  /**
   * Get the energy meter, which counts the energy of the nodes of the run
   */
  monitoring::EnergyMeter& energyMeter() { return energyMeter_; }

  /**
   * Get the summary of the run, which it writes for programs to read
   */
  monitoring::RunSummary& runSummary() { return runSummary_; }

  /**
   * Get the synchronization points that end the simulation epochs of their own
   */
  monitoring::EpochSynchronization& epochSynchronization() { return epochSynchronization_; }

  /**
   * Get the mini SeisSol writer; it holds the measurement until the output is set up
   */
  writer::MiniSeisSolWriter& miniSeisSolWriter() { return miniSeisSolWriter_; }

  const std::optional<std::string>& checkpointLoadFile() { return checkpointLoadFile_; }
  /// The features of the run (see solver::Feature), in the order their hooks run in.
  std::vector<std::unique_ptr<solver::Feature>>& features() { return features_; }

  /// The feature of the type `FeatureT` of the run, for what the composition sets up of it itself.
  template <typename FeatureT>
  FeatureT& feature() {
    for (const auto& feature : features_) {
      if (auto* found = dynamic_cast<FeatureT*>(feature.get()); found != nullptr) {
        return *found;
      }
    }
    logError() << "The run has no feature of the type it looks for.";
    std::abort();
  }

  /**
   * Set the mesh reader
   */
  void setMeshReader(std::unique_ptr<seissol::geometry::MeshReader> meshReader);

  /**
   * Get the mesh reader; only once the mesh has been read
   */
  const seissol::geometry::MeshReader& meshReader() const { return *meshReader_; }

  /**
   * Get the mesh reader; only once the mesh has been read
   */
  seissol::geometry::MeshReader& meshReader() { return *meshReader_; }

  const seissol::initializer::parameters::SeisSolParameters& parameters() const {
    return seissolParameters_;
  }

  /**
   * Frees the memory manager, and with it the storages and the global data; at the end of the run.
   */
  void deleteMemoryManager() { memoryManager_.reset(nullptr); }

  /**
   * Sets the time stamp that the backups of the files of earlier runs get in their names, to that
   * of rank 0. Collective.
   */
  void setBackupTimeStamp(const std::string& stamp);

  void setTimestepScale(double scale) { timestepScale_ = scale; }

  double timestepScale() const { return timestepScale_; }

  /**
   * The rate vector the clustering actually settled on, normalized to full length.
   *
   * This is not necessarily the vector from the parameter file: a search that chooses the ladder
   * rather than only the wiggle factor publishes its result here, and everything downstream of the
   * mesh reader has to use this one. Set alongside the timestep scale, which is the other half of
   * the same decision.
   */
  void setEffectiveClusterRates(const std::vector<std::uint64_t>& rates) {
    effectiveClusterRates_ = rates;
  }

  const std::vector<std::uint64_t>& getEffectiveClusterRates() const {
    return effectiveClusterRates_;
  }

  /**
   * The time stamp of the backups (see setBackupTimeStamp()).
   */
  const std::string& backupTimeStamp() const { return backupTimeStamp_; }

  /**
   * What the run knows about the nodes and devices it runs on.
   */
  const SystemInfo& systemInfo() const { return systemInfo_; }

  private:
  //! Collection of Parameters
  seissol::initializer::parameters::SeisSolParameters seissolParameters_;

  //! Mesh Reader
  std::unique_ptr<seissol::geometry::MeshReader> meshReader_;

  //! Memory Manager
  std::unique_ptr<initializer::MemoryManager> memoryManager_{nullptr};

  //! Time Manager
  solver::TimeManager timeManager_;

  //! Simulator
  Simulator simulator_;

  //! Free surface integrator module
  solver::FreeSurfaceIntegrator freeSurfaceIntegrator_;

  //! Analysis writer module
  writer::AnalysisWriter analysisWriter_;

  //! Receiver (off-fault) writer module
  std::list<writer::ReceiverWriter> receiverWriters_;

  //! Dof sync (for output) module
  writer::DofSync dofSync_;

  //! Energy writer module
  writer::EnergyOutput energyOutput_;

  //! Counters of the work and of the cost of the run
  monitoring::Counters counters_;

  //! Energy of the nodes of the run
  monitoring::EnergyMeter energyMeter_;

  //! Run summary
  monitoring::RunSummary runSummary_;

  //! Synchronization points that end the simulation epochs of their own
  monitoring::EpochSynchronization epochSynchronization_;

  //! Mini SeisSol measurement, written with the rest of the output
  writer::MiniSeisSolWriter miniSeisSolWriter_;

  //! the features of the run, made with its layout
  std::vector<std::unique_ptr<solver::Feature>> features_;

  //! time stamp which can be used for backuping files of previous runs
  std::string backupTimeStamp_;

  std::optional<std::string> checkpointLoadFile_;

  const initializer::MeasuredCellCosts* measuredCosts_{nullptr};
  std::optional<unsigned> measuringSteps_;
  std::optional<initializer::MeasuredCellCosts> cellCosts_;

  double timestepScale_{1.0};
  std::vector<std::uint64_t> effectiveClusterRates_;

  const SystemInfo& systemInfo_;

  public:
  SeisSol(initializer::parameters::SeisSolParameters parameters,
          const utils::Env& env,
          const SystemInfo& systemInfo)
      : RunContext(env), seissolParameters_(std::move(parameters)),
        memoryManager_(std::make_unique<initializer::MemoryManager>(*this)),
        timeManager_(
            *this,
            [this](initializer::AllocationPlace place) { memoryManager_->synchronizeTo(place); }),
        analysisWriter_(*this), energyOutput_(*this), systemInfo_(systemInfo) {
    flopCounter_.registerCounters(counters_);
  }

  SeisSol(const SeisSol&) = delete;
  SeisSol(SeisSol&&) = delete;
  auto operator=(const SeisSol&) = delete;
  auto operator=(SeisSol&&) = delete;
};

} // namespace seissol

#endif // SEISSOL_SRC_SIMULATION_SEISSOL_H_
