// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_WAVECLUSTER_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_WAVECLUSTER_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellCluster.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Core/TimeStepping/Compute/ComputeCluster.h"
#include "WavePropagation/Output/Receiver.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/InitialField.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/JoinedStep.h"
#include "WavePropagation/Solver/Solver.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <optional>
#include <vector>

namespace seissol::solver {

/**
 * The cells of one layer, all of the configuration `Cfg`, whose waves the discontinuous Galerkin
 * scheme propagates: a prediction integrates them locally in time and space, a correction adds
 * the fluxes from their neighbors, and runs the cell stages of the features on each cell after
 * it. The cells also sample the receivers that lie in them.
 **/
template <typename Cfg>
class WaveCluster : public CellCluster {
  public:
  using real = Real<Cfg>;

  /// What a wave cluster takes from the run besides its cells.
  struct Setup {
    //! where the cluster counts its work
    monitoring::FlopCounter& flopCounter;
    //! the global data of all configurations, for the faces between configurations on the device
    GlobalDataStore& globalData;
    //! the configurations of the run
    std::vector<ConfigId> configs;
    //! the initial conditions of the cells of the configuration `Cfg`
    const std::vector<std::unique_ptr<physics::InitialField>>* initialConditions{nullptr};
    double gravitationalAcceleration{0};
    //! the data of the faces of the boundary conditions (see Boundary), where the cells have such
    //! faces
    Boundary::Storages* boundaryStorages{nullptr};
    //! the displacements of the faces of the surface (see SurfaceLTS), where the cells have such
    //! faces; laid out once the materials are known, after the clusters (see start())
    SurfaceLTS::Storage* surfaceStorage{nullptr};
    //! the least number of cells whose next step a correction on the device predicts along (see
    //! recording::joinedStep()); zero for never
    std::size_t cellsToJoin{0};
  };

  WaveCluster(unsigned int clusterId,
              unsigned int globalClusterId,
              unsigned int profilingId,
              double maxTimeStepSize,
              long timeStepRate,
              bool printProgress,
              LTS::Layer* clusterData,
              const Setup& setup,
              const ClusterContext& context);

  ~WaveCluster() override = default;

  void addCellStage(std::unique_ptr<CellStageBase> stage) override;

  void addReceiverCluster(kernels::ReceiverCluster* receiverCluster) override;

  void finalize() override;

  [[nodiscard]] bool outputsAhead(long steps) const override;
  [[nodiscard]] int workVariant(long steps) const override;
  [[nodiscard]] std::vector<parallel::runtime::StreamRuntime*> runtimes() override;
  void setTime(double time) override;
  void finishPhase() override;

  /// The work of one prediction of the cells (their local integration), and of one correction (the
  /// contributions of their neighbors, those through the faces of dynamic rupture included), as
  /// the FLOP counter counts it.
  [[nodiscard]] PerformanceEstimate predictionEstimate() const;
  [[nodiscard]] PerformanceEstimate correctionEstimate() const;

  protected:
  /// Before the steps from a synchronization point on: takes the displacements of the faces of the
  /// surface of the layer of the cluster from their storage, which is laid out after the clusters.
  /// The first time, it also counts the work of the corrections again: which faces take a second
  /// corrector (CellLocalInformation::ownTraceFluxes) is known with the flux matrices alone. And it
  /// finds the cells whose steps can be joined, as all cell stages and receivers are there by then.
  void start() override;

  std::function<void()> hostPrediction(const StepParams& params) override;
  void devicePrediction(const StepParams& params) override;
  void hostCorrection(const StepParams& params) override;
  void deviceCorrection(const StepParams& params) override;
  /// the correctors of the faces between the cells need not wait for the faces of dynamic rupture,
  /// unless these hand the cells a traction (FaultHandsTraction)
  [[nodiscard]] bool correctsAheadOfFaces() const override;
  bool planPrediction(const StepParams& params) override;
  void planCorrection(const StepParams& params) override;

  private:
  /**
   * The local integration of the cells: their time integration, their volume integral and their
   * local boundary integral. Their DOFs lack the contributions of their neighbors afterwards.
   **/
  void computeLocalIntegration(const StepParams& params);
  void computeLocalIntegrationDevice(const StepParams& params);

  /**
   * The contributions of the neighboring cells and of the dynamic rupture to the boundary
   * integrals, after which the DOFs are at the next time step; the cell stages run on each cell
   * right after its contributions.
   **/
  void computeNeighboringIntegration(const StepParams& params);
  void computeNeighboringIntegrationDevice(const StepParams& params);

  /**
   * The first part of computeNeighboringIntegrationDevice(), on the streams of `streamRuntime`: the
   * traces of the neighbors that did not write them as the cells read them, i.e. those with a
   * larger time step or of another configuration. The clock of the cluster advances before them.
   **/
  void computeNeighborTracesDevice(const StepParams& params,
                                   parallel::runtime::StreamRuntime& streamRuntime);

  /**
   * Samples the receivers of the cluster, with the samplings `samplings` planned for the step (one
   * per output, in the order of the outputs).
   **/
  void writeReceivers(const StepParams& params,
                      const std::vector<kernels::ReceiverCluster::Sampling>& samplings);

  /// the samplings of the receivers planned for the current step, in the order of the outputs
  [[nodiscard]] std::vector<kernels::ReceiverCluster::Sampling> plannedSamplings() const;

  /// Whether the correction of the `steps`th step from now on may predict the one after it along,
  /// for the cells whose steps can be joined: if it does not end at a synchronization point, and
  /// the next step has the width of the cluster.
  [[nodiscard]] bool mayPredictAhead(long steps) const;

  /// the batches of the layer for a step that begins (or ends) with a joined kernel, or without one
  [[nodiscard]] recording::ConditionalTable& batches(bool joined);

  void computeLocalIntegrationFlops();
  void computeNeighborIntegrationFlops();
  void computeFlops();

  /// The parts of the work of the cluster that the FLOP counter counts apart: the local
  /// integration, the neighbor integration at the regular faces, and that at the faces of dynamic
  /// rupture.
  enum class ComputePart : std::size_t { Local = 0, Neighbor, DRNeighbor, NumComputeParts };
  void incrementPerformanceMetrics(ComputePart part);

  monitoring::FlopCounter& flopCounter_;

  kernels::Spacetime<Cfg> spacetimeKernel_;
  kernels::Time<Cfg> timeKernel_;
  kernels::Local<Cfg> localKernel_;
  kernels::Neighbor<Cfg> neighborKernel_;

  //! the neighbors of the cells that compute in other configurations
  kernels::ConfigBoundary<Cfg> configBoundary_;

  CompoundGlobalData<Cfg> globalData_;
  double gravitationalAcceleration_;
  //! whether the cells have faces of dynamic rupture
  bool faultFaces_{false};
  //! whether cells have neighbors with a larger time step, whose traces they evaluate over theirs
  bool evaluatesTraces_{false};
  // the faces of the boundary conditions and of the surface of the layer of the cluster, on the
  // host
  BoundaryFacesOfLayer<Cfg> boundaryFaces_{};
  SurfaceLTS::Storage* surfaceStorage_{nullptr};

  //! the work features add to the corrections over the cells, in the order it runs in; at most
  //! MaxCellStages of them, whose counts the loop over the cells sums up without allocating
  static constexpr std::size_t MaxCellStages = 4;
  std::vector<std::unique_ptr<CellStage<Cfg>>> cellStages_;

  std::array<PerformanceEstimate, static_cast<std::size_t>(ComputePart::NumComputeParts)>
      estimate_{};
  std::array<std::size_t, static_cast<std::size_t>(ComputePart::NumComputeParts)> perfHandle_{};
  //! whether the cluster has started (see start())
  bool started_{false};
  //! whether a cell reads the integral over its step from a neighbor that writes one for each of
  //! several steps (BufferType::SubstepIntegrals)
  bool readsSubsteps_{false};

  std::size_t cellsToJoin_{0};
  //! the batches of the cells whose steps one kernel joins, if there are such cells
  std::optional<recording::JoinedStep> joinedStep_;
  //! whether the latest correction planned predicts their next step along, and whether the one
  //! before the latest prediction planned did
  bool predictsNext_{false};
  bool predictedAhead_{false};

  unsigned regionComputeLocalIntegration_{};
  unsigned regionComputeNeighboringIntegration_{};
  //! the names of the loops in a trace (see monitoring::Trace)
  std::uint32_t traceLocalIntegration_{};
  std::uint32_t traceNeighboringIntegration_{};

  //! the receivers of an output the cluster samples, the time of their next sample, and their
  //! samples in the current step, as prepare() plans them
  struct ReceiverSlot {
    kernels::ReceiverCluster* cluster{nullptr};
    double nextTime{0};
    kernels::ReceiverCluster::Sampling sampling{};
  };
  std::vector<ReceiverSlot> receivers_;
  //! the time the receivers start from (see setTime())
  double receiverStartTime_{0};
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_WAVECLUSTER_H_
