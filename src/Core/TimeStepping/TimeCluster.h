// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_TIMECLUSTER_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_TIMECLUSTER_H_

#include "AbstractTimeCluster.h"
#include "Core/Common/Executor.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/LoopStatistics.h"
#include "Core/Monitoring/Metric.h"
#include "Core/TimeStepping/Actor/ActorStateStatistics.h"
#include "Features/DynamicRupture/Output/OutputManager.h"
#include "Features/DynamicRupture/Solver/DynamicRupture.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "Features/SourceTerm/Solver/PointSourceCluster.h"
#include "Features/SourceTerm/Typedefs.h"
#include "WavePropagation/Output/FreeSurfaceIntegrator.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/TimeCommon.h"

#include <list>
#include <memory>
#include <mpi.h>
#include <utils/logger.h>

#ifdef ACL_DEVICE
#include <Device/device.h>
#endif

namespace seissol::kernels {
class ReceiverCluster;
} // namespace seissol::kernels

namespace seissol::time_stepping {

/**
 * Time cluster, which represents a collection of elements having the same time step width.
 **/
class TimeCluster : public AbstractTimeCluster {
  private:
  // Last correction time of the neighboring cluster with higher dt
  double lastSubTime_{0};

  // The timestep of the largest neighbor. Not well-defined (and not used) for the largest local
  // timecluster.
  double neighborTimestep_{0};

  SimulationSettings settings_;

  seissol::SeisSol& seissolInstance_;
  /*
   * integrators
   */
  kernels::Spacetime spacetimeKernel_;
  //! time kernel
  kernels::Time timeKernel_;

  //! local kernel
  kernels::Local localKernel_;

  //! neighbor kernel
  kernels::Neighbor neighborKernel_;

  kernels::DynamicRupture dynamicRuptureKernel_;

  seissol::parallel::runtime::StreamRuntime streamRuntime_;

  /*
   * global data
   */
  //! global data structures
  CompoundGlobalData globalData_;
#ifdef ACL_DEVICE
  device::DeviceInstance& device_ = device::DeviceInstance::instance();
#endif

  /*
   * element data
   */
  LTS::Layer* clusterData_;
  DynamicRupture::Layer* dynRupInteriorData_;
  DynamicRupture::Layer* dynRupCopyData_;
  std::unique_ptr<dr::friction_law::FrictionSolver> frictionSolver_;
  std::unique_ptr<dr::friction_law::FrictionSolver> frictionSolverDevice_;
  std::unique_ptr<dr::friction_law::FrictionSolver> frictionSolverCopy_;
  std::unique_ptr<dr::friction_law::FrictionSolver> frictionSolverCopyDevice_;
  dr::output::OutputManager* faultOutputManager_;

  seissol::kernels::PointSourceClusterPair sourceCluster_;

  enum class ComputePart : std::size_t {
    Local = 0,
    Neighbor,
    DRNeighbor,
    DRFrictionLawInterior,
    DRFrictionLawCopy,
    PlasticityCheck,
    PlasticityYield,
    NumComputeParts
  };

  std::array<PerformanceEstimate, static_cast<std::size_t>(ComputePart::NumComputeParts)>
      estimate_{};
  std::array<std::size_t, static_cast<std::size_t>(ComputePart::NumComputeParts)> perfHandle_{};

  //! Stopwatch of TimeManager
  LoopStatistics* loopStatistics_;
  ActorStateStatistics* actorStateStatistics_;
  unsigned regionComputeLocalIntegration_;
  unsigned regionComputeNeighboringIntegration_;
  unsigned regionComputeDynamicRupture_;
  unsigned regionComputePointSources_;

  kernels::ReceiverCluster* receiverCluster_{nullptr};

  seissol::memory::MemkindArray<std::size_t> conditionalCounterHost_;
  seissol::memory::MemkindArray<std::size_t> conditionalCounterDevice_;

  std::size_t numPlasticCells_{0};

  /**
   * Writes the receiver output if applicable (receivers present, receivers have to be written).
   **/
  void writeReceivers();

  /**
   * Computes the source terms if applicable.
   **/
  void computeSources();

  /**
   * Computes dynamic rupture.
   **/
  void computeDynamicRupture(DynamicRupture::Layer& layerData);

  void handleDynamicRupture(DynamicRupture::Layer& layerData);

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
   * @param numberOfCells number of cells.
   * @param cellInformation cell local information.
   * @param cellData cell data.
   * @param buffers time integration buffers.
   * @param derivatives time derivatives.
   * @param dofs degrees of freedom.
   **/
  void computeLocalIntegration(bool resetBuffers);

  /**
   * Computes the contribution of the neighboring cells to the boundary integral.
   *
   * Remark: After this step (in combination with the local integration) the DOFs are at the next
   *time step.
   * TODO: This excludes dynamic rupture contribution.
   *
   * @param numberOfCells number of cells.
   * @param cellInformation cell local information.
   * @param cellData cell data.
   * @param faceNeighbors pointers to neighboring time buffers or derivatives.
   * @param dofs degrees of freedom.
   **/
  void computeNeighboringIntegration(double subTimeStart);

  void computeLocalIntegrationDevice(bool resetBuffers);
  void computeDynamicRuptureDevice(DynamicRupture::Layer& layerData);
  void computeNeighboringIntegrationDevice(double subTimeStart);

  void computeLocalIntegrationFlops();

  template <bool UsePlasticity, bool IntegrateOutput>
  void computeNeighboringIntegrationImplementation(double subTimeStart);

  PerformanceEstimate computeLocalIntegrationFlops(std::size_t numberOfCells,
                                                   const CellLocalInformation* cellInformation);

  void computeNeighborIntegrationFlops();

  PerformanceEstimate computeDynamicRuptureFlops(DynamicRupture::Layer& layerData);

  void computeFlops();

  HaloType layerType_;
  //! time of the next receiver output
  double receiverTime_;

  //! print status
  bool printProgress_;
  //! cluster id on this rank
  unsigned int clusterId_;

  //! global cluster cluster id
  unsigned int globalClusterId_;

  //! id used to identify this cluster (including layer type) when profiling
  unsigned int profilingId_;

  DynamicRuptureScheduler* dynamicRuptureScheduler_;

  void incrementPerformanceMetrics(ComputePart part);

  protected:
  void handleAdvancedPredictionTimeMessage(const NeighborCluster& neighborCluster) override;
  void handleAdvancedCorrectionTimeMessage(const NeighborCluster& neighborCluster) override;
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
  TimeCluster(unsigned int clusterId,
              unsigned int globalClusterId,
              unsigned int profilingId,
              const SimulationSettings& settings,
              HaloType layerType,
              double maxTimeStepSize,
              long timeStepRate,
              bool printProgress,
              DynamicRuptureScheduler* dynamicRuptureScheduler,
              CompoundGlobalData globalData,
              LTS::Layer* clusterData,
              DynamicRupture::Layer* dynRupInteriorData,
              DynamicRupture::Layer* dynRupCopyData,
              seissol::dr::friction_law::FrictionSolver* frictionSolverTemplate,
              seissol::dr::friction_law::FrictionSolver* frictionSolverTemplateDevice,
              dr::output::OutputManager* faultOutputManager,
              seissol::SeisSol& seissolInstance,
              LoopStatistics* loopStatistics,
              ActorStateStatistics* actorStateStatistics);

  ~TimeCluster() override = default;

  /**
   * Sets the the cluster's point sources
   *
   * @param sourceCluster Contains point sources for cluster
   */
  void setPointSources(seissol::kernels::PointSourceClusterPair sourceCluster);

  void setReceiverCluster(kernels::ReceiverCluster* receiverCluster) {
    this->receiverCluster_ = receiverCluster;
  }

  void setFaultOutputManager(dr::output::OutputManager* outputManager) {
    faultOutputManager_ = outputManager;
  }

  void reset() override;

  void finalize() override;

  [[nodiscard]] std::size_t layerId() const;
  [[nodiscard]] unsigned int getClusterId() const;
  [[nodiscard]] unsigned int getGlobalClusterId() const;
  [[nodiscard]] HaloType getLayerType() const;
  void setTime(double time) override;

  void synchronizeTo(seissol::initializer::AllocationPlace place, void* stream) override;

  void finishPhase() override;

  [[nodiscard]] std::string description() const override;

  /**
   * A time step that equals the cluster's own step size recurs for the whole run, so a compute
   * graph recorded for it pays off. The truncated step taken right before a synchronization
   * point does not recur: caching it would add one graph per synchronization point.
   */
  [[nodiscard]] bool isRecurringTimestep(double timestep) const {
    return timestep == ct_.maxTimeStepSize;
  }
};

} // namespace seissol::time_stepping

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_TIMECLUSTER_H_
