// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_SOLVER_TIMESTEPPING_COMPUTE_CELLCLUSTER_H_
#define SEISSOL_SRC_SOLVER_TIMESTEPPING_COMPUTE_CELLCLUSTER_H_

#include "Common/Executor.h"
#include "Common/Real.h"
#include "Initializer/Typedefs.h"
#include "Kernels/ConfigBoundary.h"
#include "Kernels/Plasticity.h"
#include "Kernels/PointSourceCluster.h"
#include "Kernels/Receiver.h"
#include "Kernels/Solver.h"
#include "Kernels/TimeCommon.h"
#include "Memory/Descriptor/LTS.h"
#include "Monitoring/ActorStateStatistics.h"
#include "Monitoring/DeviceTimer.h"
#include "Monitoring/LoopStatistics.h"
#include "Monitoring/Metric.h"
#include "Solver/FreeSurfaceIntegrator.h"
#include "Solver/Settings.h"
#include "Solver/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Solver/TimeStepping/Actor/StepParams.h"
#include "Solver/TimeStepping/Compute/ClusterClock.h"
#include "SourceTerm/Typedefs.h"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <list>
#include <memory>
#include <mpi.h>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::kernels {
class ReceiverCluster;
} // namespace seissol::kernels

namespace seissol::solver {

/**
 * What the time manager sees of a cell cluster, whatever the configuration of its cells.
 **/
class CellClusterInterface : public AbstractTimeCluster {
  public:
  using AbstractTimeCluster::AbstractTimeCluster;

  /**
   * Sets the the cluster's point sources
   *
   * @param sourceCluster Contains point sources for cluster
   */
  virtual void setPointSources(seissol::kernels::PointSourceClusterPair sourceCluster) = 0;

  virtual void setReceiverCluster(kernels::ReceiverCluster* receiverCluster) = 0;

  /// What runs after every correction of a cluster: called with the id of its layer, the time its
  /// cells have reached, the time its next step ends -- infinite where this one ends at a
  /// synchronization point, after which the next is not set yet --, and the stream of the cluster
  /// where it runs on a device (null on the host), on which what the hook computes there follows
  /// the correction. A hook that need not run after every step looks ahead with the third: the
  /// outputs and the checkpoints are written at the synchronization points.
  using CorrectionHook = std::function<void(std::size_t, double, double, void*)>;

  /// `betweenSyncs` says whether the hook also has work after the steps that end before the next
  /// synchronization point. What it enqueues keeps the times it was called with, so a recording of
  /// these steps cannot stand for later ones (see stepBoundWork()).
  virtual void addCorrectionHook(const CorrectionHook& hook, bool betweenSyncs) = 0;

  [[nodiscard]] virtual std::size_t layerId() const = 0;
};

/**
 * The cells of one layer, i.e. of one time cluster and halo type, all of the configuration `Cfg`.
 * They all advance with the time step of their time cluster.
 **/
template <typename Cfg>
class CellCluster : public CellClusterInterface {
  public:
  using real = Real<Cfg>;

  private:
  SimulationSettings settings_;

  seissol::SeisSol& seissolInstance_;
  /*
   * integrators
   */
  kernels::Spacetime<Cfg> spacetimeKernel_;
  //! time kernel
  kernels::Time<Cfg> timeKernel_;

  //! local kernel
  kernels::Local<Cfg> localKernel_;

  //! neighbor kernel
  kernels::Neighbor<Cfg> neighborKernel_;

  //! the neighbors of the cells that compute in other configurations
  kernels::ConfigBoundary<Cfg> configBoundary_;

  seissol::parallel::runtime::StreamRuntime streamRuntime_;

  //! the start of the current step, for the work on the stream
  ClusterClock clock_;

  /*
   * global data
   */
  //! global data structures
  CompoundGlobalData<Cfg> globalData_;
#ifdef ACL_DEVICE
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif

  /*
   * element data
   */
  LTS::Layer* clusterData_;

  seissol::kernels::PointSourceClusterPair sourceCluster_;

  enum class ComputePart : std::size_t {
    Local = 0,
    Neighbor,
    DRNeighbor,
    PlasticityCheck,
    PlasticityYield,
    NumComputeParts
  };

  std::array<PerformanceEstimate, static_cast<std::size_t>(ComputePart::NumComputeParts)>
      estimate_{};
  std::array<std::size_t, static_cast<std::size_t>(ComputePart::NumComputeParts)> perfHandle_{};

  //! Stopwatch of TimeManager
  LoopStatistics* loopStatistics_;
  //! times the loops enqueued on the device
  DeviceTimer deviceLoops_;
  ActorStateStatistics* actorStateStatistics_;
  unsigned regionComputeLocalIntegration_;
  //! the names of the loops in a trace (see monitoring::Trace)
  std::uint32_t traceLocalIntegration_{};
  std::uint32_t traceNeighboringIntegration_{};
  unsigned regionComputeNeighboringIntegration_;
  unsigned regionComputePointSources_;

  kernels::ReceiverCluster* receiverCluster_{nullptr};

  std::vector<CorrectionHook> correctionHooks_;
  //! whether one of them has work between two synchronization points
  bool hooksBetweenSyncs_{false};

  seissol::memory::MemkindArray<std::size_t> conditionalCounterHost_;
  seissol::memory::MemkindArray<std::size_t> conditionalCounterDevice_;

  // the time derivatives of a cell with a nonlinear Dirichlet face that does not keep them, which
  // the boundary reads: a slot of derivativesSlot_ values per thread; derivativesSlot_ is 0 in a
  // cluster without such a cell
  seissol::memory::MemkindArray<real> derivativesScratch_{seissol::memory::Memkind::Standard};
  std::size_t derivativesSlot_{0};

  std::size_t numPlasticCells_{0};

  //! whether the device kernels of the time-dependent boundaries are made (see reset())
  bool timeDependentBcPrepared_{false};

  //! whether the operations of the scripts of the boundaries are in the estimate (see reset())
  bool scriptFlopsCounted_{false};

  /**
   * Adds the floating-point operations of the scripts of the boundaries (the analytical and the
   * nonlinear Dirichlet one) to the estimate of the local integration: at every node of their
   * faces, for every simulation, per step. They exist from the setup of the side conditions on,
   * which follows that of the clusters, so once before the first step.
   */
  void countScriptFlops();

  /**
   * Writes the receiver output if applicable (receivers present, receivers have to be written),
   * with the sampling planned for the step.
   **/
  void writeReceivers(const StepParams& params, const kernels::ReceiverCluster::Sampling& sampling);

  /**
   * Computes the source terms if applicable.
   **/
  void computeSources(const StepParams& params);

  /**
   * Computes all cell local integration.
   *
   * This are:
   *  * time integration
   *  * volume integration
   *  * local boundary integration
   *
   * Remark: After this step the DOFs are only updated half with the boundary contribution
   *         of the neighborings cells missing.
   *
   * @param params parameters of the step.
   **/
  void computeLocalIntegration(const StepParams& params);

  /**
   * Computes the contribution of the neighboring cells to the boundary integral.
   *
   * Remark: After this step (in combination with the local integration) the DOFs are at the next
   *time step.
   * TODO: This excludes dynamic rupture contribution.
   *
   * @param params parameters of the step.
   **/
  void computeNeighboringIntegration(const StepParams& params);

  void computeLocalIntegrationDevice(const StepParams& params);
  void computeNeighboringIntegrationDevice(const StepParams& params);

  void computeLocalIntegrationFlops();

  template <bool UsePlasticity>
  void computeNeighboringIntegrationImplementation(const StepParams& params);

  PerformanceEstimate computeLocalIntegrationFlops(std::size_t numberOfCells,
                                                   const CellLocalInformation* cellInformation);

  void computeNeighborIntegrationFlops();

  void computeFlops();

  HaloType layerType_;
  //! time of the next receiver output
  double receiverTime_;

  //! the receiver samples of the current step, as planned by prepare()
  kernels::ReceiverCluster::Sampling receiverSampling_{};

  //! the outputs decide about their samples when the work of a step runs
  bool runTimeOutputs_{false};

  //! print status
  bool printProgress_;
  //! cluster id on this rank
  unsigned int clusterId_;

  //! global cluster cluster id
  unsigned int globalClusterId_;

  //! id used to identify this cluster (including layer type) when profiling
  unsigned int profilingId_;

  void incrementPerformanceMetrics(ComputePart part);

  protected:
  void handleNeighborPrediction(const NeighborCluster& neighborCluster) override;
  void handleNeighborCorrection(const NeighborCluster& neighborCluster) override;
  void start() override {}
  void predict() override;
  void correct() override;

  public:
  ActResult act() override;

  /**
   * Constructs a new LTS cluster.
   *
   * @param clusterId id of this cluster with respect to the current rank.
   * @param globalClusterId global id of this cluster.
   * @param settings simulation settings
   **/
  CellCluster(unsigned int clusterId,
              unsigned int globalClusterId,
              unsigned int profilingId,
              const SimulationSettings& settings,
              HaloType layerType,
              double maxTimeStepSize,
              long timeStepRate,
              bool printProgress,
              CompoundGlobalData<Cfg> globalData,
              LTS::Layer* clusterData,
              seissol::SeisSol& seissolInstance,
              LoopStatistics* loopStatistics,
              DeviceTimeline* deviceTimeline,
              ActorStateStatistics* actorStateStatistics);

  ~CellCluster() override = default;

  /**
   * Sets the the cluster's point sources
   *
   * @param sourceCluster Contains point sources for cluster
   */
  void setPointSources(seissol::kernels::PointSourceClusterPair sourceCluster) override;

  void setReceiverCluster(kernels::ReceiverCluster* receiverCluster) override {
    this->receiverCluster_ = receiverCluster;
    if (receiverCluster_ != nullptr) {
      receiverCluster_->setNextSampleTime(receiverTime_);
    }
  }

  void addCorrectionHook(const CorrectionHook& hook, bool betweenSyncs) override {
    correctionHooks_.push_back(hook);
    hooksBetweenSyncs_ = hooksBetweenSyncs_ || betweenSyncs;
  }

  void reset() override;

  void finalize() override;

  void setRunTimeOutputs(bool runTimeOutputs) override;

  protected:
  ActorEvent recordActionEvent() override;
  void waitForEvent(const ActorEvent& event) override;
  void timeSet(double time) override;
  StepWork prepare(ActorAction action) override;

  public:
  [[nodiscard]] bool outputsAhead(long steps) const override;
  [[nodiscard]] bool hostWork() const override;
  [[nodiscard]] bool stepBoundWork() const override { return hooksBetweenSyncs_; }
  [[nodiscard]] std::vector<parallel::runtime::StreamRuntime*> runtimes() override;

  protected:
  public:
  [[nodiscard]] std::size_t layerId() const override;
  [[nodiscard]] unsigned int getClusterId() const;
  [[nodiscard]] unsigned int getGlobalClusterId() const;
  [[nodiscard]] HaloType getLayerType() const;
  void setTime(double time) override;

  void synchronizeTo(seissol::initializer::AllocationPlace place, void* stream) override;

  /// the copy of the clock the device writes back after each correction (see ClusterClock)
  [[nodiscard]] const double* deviceTime() const override {
    return isDeviceOn() ? clock_.host() : nullptr;
  }

  void finishPhase() override;

  [[nodiscard]] std::string description() const override;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_SOLVER_TIMESTEPPING_COMPUTE_CELLCLUSTER_H_
