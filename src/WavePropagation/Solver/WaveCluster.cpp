// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)
// SPDX-FileContributor: Sebastian Rettenberger

#include "WaveCluster.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Common/Marker.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/LtsSetup.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/LoopStatistics.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/Parallel/Trace.h"
#include "Core/TimeStepping/Actor/StepParams.h"
#include "Core/TimeStepping/Compute/CellCluster.h"
#include "Core/TimeStepping/Compute/CellStage.h"
#include "Core/TimeStepping/Compute/ComputeCluster.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Output/Receiver.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/BoundaryStorage.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/JoinedStep.h"
#include "WavePropagation/Solver/LinearCK/GravitationalFreeSurfaceBC.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/TimeCommon.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <functional>
#include <memory>
#include <tuple>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Core/Common/ConfigRegistry.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/DeviceGraph.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/FaceTraces.h"

#include <Device/AbstractAPI.h>
#endif

namespace seissol::solver {

template <typename Cfg>
WaveCluster<Cfg>::WaveCluster(unsigned int clusterId,
                              unsigned int globalClusterId,
                              unsigned int profilingId,
                              double maxTimeStepSize,
                              long timeStepRate,
                              bool printProgress,
                              LTS::Layer* clusterData,
                              const Setup& setup,
                              const ClusterContext& context)
    : CellCluster(clusterId,
                  globalClusterId,
                  profilingId,
                  maxTimeStepSize,
                  timeStepRate,
                  printProgress,
                  clusterData,
                  context),
      flopCounter_(setup.flopCounter), configBoundary_(setup.configs),
      globalData_(setup.globalData.template get<Cfg>()),
      gravitationalAcceleration_(setup.gravitationalAcceleration),
      surfaceStorage_(setup.surfaceStorage), cellsToJoin_(setup.cellsToJoin) {
  assert(globalData_.onHost != nullptr);
  if constexpr (seissol::isDeviceOn()) {
    assert(globalData_.onDevice != nullptr);
  }

  spacetimeKernel_.setGlobalData(globalData_);
  timeKernel_.setGlobalData(globalData_);
  localKernel_.setGlobalData(globalData_);
  localKernel_.setInitConds(setup.initialConditions);
  localKernel_.setGravitationalAcceleration(gravitationalAcceleration_);
  if (setup.boundaryStorages != nullptr) {
    // the faces of the boundary conditions of the layer of the cluster, in the layers of the same
    // color of their storages; those of the surface follow in start()
    boundaryFaces_ = Boundary::facesOfLayer<Cfg>(
        *setup.boundaryStorages, clusterData->id(), initializer::AllocationPlace::Host);
    localKernel_.setBoundaryFaces(boundaryFaces_);
    spacetimeKernel_.setBoundaryFaces(boundaryFaces_);
  }
  neighborKernel_.setGlobalData(globalData_);
  if constexpr (seissol::isDeviceOn()) {
    // the device kernels of the faces between configurations read the constants of both
    for (const auto config : setup.configs) {
      dispatchConfig(config, [&](auto configCfg) {
        using ConfigCfg = decltype(configCfg);
        configBoundary_.template setDeviceGlobalData<ConfigCfg>(
            setup.globalData.template get<ConfigCfg>().onDevice);
      });
    }
  }

  computeFlops();

  const auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  faultFaces_ = std::any_of(
      cellInformation, cellInformation + clusterData_->size(), [](const auto& information) {
        return std::ranges::any_of(information.faceTypes, [](auto faceType) {
          return faceType == FaceType::DynamicRupture;
        });
      });
  evaluatesTraces_ = std::any_of(
      cellInformation, cellInformation + clusterData_->size(), [](const auto& information) {
        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          if (information.ltsSetup.neighborBuffer(face) == BufferType::Derivatives) {
            return true;
          }
        }
        return false;
      });

  regionComputeLocalIntegration_ = loopStatistics_->getRegion("computeLocalIntegration");
  regionComputeNeighboringIntegration_ =
      loopStatistics_->getRegion("computeNeighboringIntegration");
  traceLocalIntegration_ = monitoring::Trace::name("computeLocalIntegration");
  traceNeighboringIntegration_ = monitoring::Trace::name("computeNeighboringIntegration");

  perfHandle_[static_cast<std::size_t>(ComputePart::Local)] = flopCounter_.addMetric("local", "WP");
  perfHandle_[static_cast<std::size_t>(ComputePart::Neighbor)] =
      flopCounter_.addMetric("neighbor", "WP");
  perfHandle_[static_cast<std::size_t>(ComputePart::DRNeighbor)] =
      flopCounter_.addMetric("neighbor-dr", "DR");
}

template <typename Cfg>
void WaveCluster<Cfg>::addReceiverCluster(kernels::ReceiverCluster* receiverCluster) {
  receiverCluster->setNextSampleTime(receiverStartTime_);
  receivers_.push_back(ReceiverSlot{.cluster = receiverCluster, .nextTime = receiverStartTime_});
}

template <typename Cfg>
bool WaveCluster<Cfg>::planPrediction(const StepParams& params) {
  bool outputs = false;
  if (!runTimeOutputs_) {
    for (auto& slot : receivers_) {
      slot.sampling = slot.cluster->planSampling(slot.nextTime, params.time, params.timeStepSize);
      slot.nextTime = slot.sampling.nextTime;
      outputs = outputs || slot.sampling.due;
    }
  }
  incrementPerformanceMetrics(ComputePart::Local);
  predictedAhead_ = std::exchange(predictsNext_, false);
  return outputs;
}

template <typename Cfg>
void WaveCluster<Cfg>::planCorrection(const StepParams& /*params*/) {
  predictsNext_ = mayPredictAhead(1);
  incrementPerformanceMetrics(ComputePart::Neighbor);
  incrementPerformanceMetrics(ComputePart::DRNeighbor);
  // here instead of with the device work, which a replay of a recording skips
  for (auto& stage : cellStages_) {
    stage->countCorrection();
  }
}

template <typename Cfg>
std::function<void()> WaveCluster<Cfg>::hostPrediction(const StepParams& params) {
  // the samples of the receivers as planned for this step
  return [this, params, samplings = plannedSamplings()] {
    writeReceivers(params, samplings);
    computeLocalIntegration(params);
  };
}

template <typename Cfg>
void WaveCluster<Cfg>::devicePrediction(const StepParams& params) {
  writeReceivers(params, plannedSamplings());
  computeLocalIntegrationDevice(params);
}

template <typename Cfg>
void WaveCluster<Cfg>::hostCorrection(const StepParams& params) {
  computeNeighboringIntegration(params);
}

template <typename Cfg>
void WaveCluster<Cfg>::deviceCorrection(const StepParams& params) {
  computeNeighboringIntegrationDevice(params);
}

template <typename Cfg>
bool WaveCluster<Cfg>::correctsAheadOfFaces() const {
  if constexpr (FaultHandsTraction<Cfg>) {
    // the correctors take the traction of a fault as the trace of a neighbor
    return false;
  } else {
    // (an output on a face of dynamic rupture reads the unknowns of the cells, which their
    // correction changes)
    return isDeviceOn() && faultFaces_ && !facesSampleOutputs();
  }
}

template <typename Cfg>
void WaveCluster<Cfg>::start() {
  // the displacements of the faces of the surface of the layer; their storage is laid out once the
  // materials are known, after the clusters (a cluster without it, e.g. of the box of the engine,
  // has no such faces)
  if (surfaceStorage_ != nullptr) {
    boundaryFaces_.displacements = SurfaceLTS::displacementsOfLayer<Cfg>(
        *surfaceStorage_, clusterData_->id(), initializer::AllocationPlace::Host);
    localKernel_.setBoundaryFaces(boundaryFaces_);
    spacetimeKernel_.setBoundaryFaces(boundaryFaces_);
  }
  if (!started_) {
    computeNeighborIntegrationFlops();
    if (cellsToJoin_ > 0 && isDeviceOn()) {
      std::vector<bool> sampled(clusterData_->size());
      for (const auto& slot : receivers_) {
        for (const auto cell : slot.cluster->cells()) {
          sampled[cell] = true;
        }
      }
      joinedStep_ = recording::joinedStep<Cfg>(*clusterData_, cellsToJoin_, [&](std::size_t cell) {
        return !sampled[cell] && std::ranges::all_of(cellStages_, [&](const auto& stage) {
          return stage->accessTo(cell) == CellAccess::None;
        });
      });
    }
    started_ = true;
  }
}

template <typename Cfg>
void WaveCluster<Cfg>::setTime(double time) {
  CellCluster::setTime(time);
  receiverStartTime_ = time;
  for (auto& slot : receivers_) {
    slot.nextTime = time;
    slot.cluster->setNextSampleTime(time);
  }
}

template <typename Cfg>
void WaveCluster<Cfg>::finalize() {
  cellStages_.clear();
  CellCluster::finalize();
}

template <typename Cfg>
void WaveCluster<Cfg>::finishPhase() {
  CellCluster::finishPhase();
  for (auto& stage : cellStages_) {
    stage->finishPhase();
  }
}

template <typename Cfg>
void WaveCluster<Cfg>::writeReceivers(
    const StepParams& params, const std::vector<kernels::ReceiverCluster::Sampling>& samplings) {
  SCOREP_USER_REGION("writeReceivers", SCOREP_USER_REGION_TYPE_FUNCTION)

  constexpr auto Place = isDeviceOn() ? Executor::Device : Executor::Host;
  for (std::size_t i = 0; i < receivers_.size(); ++i) {
    auto* receivers = receivers_[i].cluster;
    if (runTimeOutputs_) {
      receivers->sampleAtRunTime(
          clock_.device(), params.time, params.timeStepSize, Place, streamRuntime_);
    } else {
      receivers->sample(samplings[i], params.time, params.timeStepSize, Place, streamRuntime_);
    }
  }
}

template <typename Cfg>
std::vector<kernels::ReceiverCluster::Sampling> WaveCluster<Cfg>::plannedSamplings() const {
  std::vector<kernels::ReceiverCluster::Sampling> samplings;
  samplings.reserve(receivers_.size());
  for (const auto& slot : receivers_) {
    samplings.push_back(slot.sampling);
  }
  return samplings;
}

template <typename Cfg>
void WaveCluster<Cfg>::computeLocalIntegration(const StepParams& params) {
  SCOREP_USER_REGION("computeLocalIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)

  const auto loopBegin = LoopStatistics::begin();

  const kernels::LocalTmp<Cfg> tmp(gravitationalAcceleration_);

  const auto timeStepWidth = params.timeStepSize;
  const auto startTime = params.time;
  const auto resetBuffers = params.resetBuffers;
  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  // what the predictor of the step takes (StepCoefficients)
  const auto integrationCoeffs = timeBasis.step(timeStepWidth);

  constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;

  const parallel::runtime::HostRuntime::LoopName loopName(traceLocalIntegration_);
  parallel::runtime::HostRuntime::forRange(
      clusterData_->size(), [&](std::size_t begin, std::size_t end) {
        // the time integral and the time derivatives of a cell, which it leaves on its faces
        alignas(Alignment) real integrationBuffer[kernels::SolverOf<Cfg>::IntegralsSize];
        alignas(PagesizeStack) real derivativesBuffer[kernels::SolverOf<Cfg>::DerivativesSize];

        auto rangeTmp = tmp;

        for (std::size_t cell = begin; cell < end; ++cell) {
          auto data = clusterData_->cellRef<Cfg>(cell);
          const auto& cellInformation = data.template get<LTS::CellInformation>();
          const auto& ltsSetup = cellInformation.ltsSetup;

          // the time derivatives are kept where a face takes their traces
          const bool writesDerivatives = ltsSetup.hasBuffer(BufferType::Derivatives);

          spacetimeKernel_.computeAder(integrationCoeffs,
                                       timeStepWidth,
                                       data,
                                       rangeTmp,
                                       integrationBuffer,
                                       writesDerivatives ? derivativesBuffer : nullptr,
                                       true);

          // Compute local integrals (including local boundary conditions), and the traces of the
          // time integral on the faces
          localKernel_.computeIntegral(integrationBuffer, data, rangeTmp, startTime, timeStepWidth);

          if (boundaryFaces_.displacements != nullptr) {
            const auto& surfaceSlots = data.template get<LTS::SurfaceSlots>();
            for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
              // Note: Displacement for freeSurfaceGravity is computed in Time.cpp
              if (surfaceSlots[face] != LTS::NoSurfaceSlot &&
                  cellInformation.faceTypes[face] != FaceType::FreeSurfaceGravity) {
                kernel::addVelocity<Cfg> addVelocityKrnl;

                addVelocityKrnl.bindGlobals(*globalData_.onHost);
                addVelocityKrnl.faceDisplacement = boundaryFaces_.displacements[surfaceSlots[face]];
                addVelocityKrnl.I = integrationBuffer;
                addVelocityKrnl.execute(face);
              }
            }
          }

          // what the cell leaves on a face for a neighbor that does not read the trace of this
          // step where the cell wrote it
          for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
            real* buffer = data.template get<LTS::FaceBuffers>()[face];
            const real* trace = data.template get<LTS::FaceTraces>()[face];
            const auto type = ltsSetup.faceBuffer(face);
            if (type == BufferType::Derivatives) {
              spacetimeKernel_.computeFaceDerivatives(derivativesBuffer, face, buffer);
            } else if (type == BufferType::StepIntegrals && buffer != trace) {
              // the trace of this step, for a neighbor on another rank: into the buffer of the face
              // that crosses there (see initializer::allocateTransferInfo)
              std::memcpy(buffer, trace, TraceSize * sizeof(real));
            } else if (type == BufferType::AccumulatedIntegrals) {
              // the trace of this step, accumulated over the steps the neighbor takes at once
              if (resetBuffers) {
                std::memcpy(buffer, trace, TraceSize * sizeof(real));
              } else {
#pragma omp simd
                for (std::size_t dof = 0; dof < TraceSize; ++dof) {
                  buffer[dof] += trace[dof];
                }
              }
            }
          }
        }
      });

  loopStatistics_->end(
      regionComputeLocalIntegration_, clusterData_->size(), profilingId_, loopBegin);
}

template <typename Cfg>
void WaveCluster<Cfg>::computeLocalIntegrationDevice(SEISSOL_GPU_PARAM const StepParams& params) {

#ifdef ACL_DEVICE
  using namespace seissol::recording;

  SCOREP_USER_REGION("computeLocalIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)
  device_.api().putProfilingMark("computeLocalIntegration", device::ProfilingColors::Yellow);

  const auto loop = deviceLoops_.begin(streamRuntime_.stream());

  // (without the predictor of the cells that the last correction has predicted along)
  ConditionalTable& dataTable = batches(predictedAhead_);

  const double timeStepWidth = params.timeStepSize;
  const bool resetBuffers = params.resetBuffers;

  const ComputeGraphType graphType =
      resetBuffers ? ComputeGraphType::AccumulatedVelocities : ComputeGraphType::StreamedVelocities;
  const auto computeGraphKey =
      initializer::GraphKey(graphType, timeStepWidth, true).withJoinedStep(predictedAhead_);
  streamRuntime_.runGraph(
      computeGraphKey,
      *clusterData_,
      [&](seissol::parallel::runtime::StreamRuntime& streamRuntime) {
        kernels::LocalTmp<Cfg> tmp(gravitationalAcceleration_);
        // what the predictor of the step takes (StepCoefficients)
        const auto integrationCoeffs = seissol::kernels::timeBasis<Cfg>().step(timeStepWidth);
        spacetimeKernel_.computeBatchedAder(
            integrationCoeffs, timeStepWidth, *clusterData_, tmp, dataTable, true, streamRuntime);

        // What the prediction alone goes into: the local integral, with the traces of this step;
        // per face, the velocities the displacements add up; and per face, the traces of the time
        // derivatives for a neighbor that evaluates them itself.
        const auto velocitiesKey = [](std::size_t face) {
          return ConditionalKey(*KernelNames::FaceDisplacements, *ComputationKind::None, face);
        };
        constexpr std::size_t LocalIntegral = 2 * Cell::NumFaces;
        streamRuntime.envShort(
            LocalIntegral + 1,
            [&](void* stream, std::size_t part) {
              if (part == LocalIntegral) {
                localKernel_.computeBatchedIntegral(dataTable, timeStepWidth, streamRuntime);
              } else if (part >= Cell::NumFaces) {
                spacetimeKernel_.computeBatchedFaceDerivatives(
                    dataTable, part - Cell::NumFaces, streamRuntime);
              } else {
                const ConditionalKey key = velocitiesKey(part);
                auto& entry = dataTable[key];
                // NOTE: the integrated velocities are not stored separately; the kernel reads them
                // as a slice of the integrated dofs, whose start the recorded pointers are.

                kernel::gpu_addVelocity<Cfg> displacementKrnl;
                displacementKrnl.faceDisplacement =
                    entry.get<real*>(inner_keys::Wp::Id::FaceDisplacement)->getDeviceDataPtr();
                displacementKrnl.I = const_cast<const real**>(
                    entry.get<real*>(inner_keys::Wp::Id::Ivelocities)->getDeviceDataPtr());
                displacementKrnl.bindGlobals(*globalData_.onDevice);

                // Note: this kernel doesn't require tmp. memory
                displacementKrnl.numElements =
                    entry.get<real*>(inner_keys::Wp::Id::FaceDisplacement)->getSize();
                displacementKrnl.streamPtr = stream;
                displacementKrnl.execute(part);
              }
            },
            [&](std::size_t part) {
              return part == LocalIntegral ||
                     dataTable.contains(part >= Cell::NumFaces
                                            ? kernels::faceDerivativesKey(part - Cell::NumFaces)
                                            : velocitiesKey(part));
            });

        // The traces of this step, for a neighbor that does not read them where the cell wrote
        // them: accumulated over the steps the neighbor takes at once, or, for a neighbor at the
        // same step on another rank, in the buffer of the face that crosses there.
        const std::array<ConditionalKey, 2> bufferKeys{
            ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::WithLtsBuffers),
            ConditionalKey(*KernelNames::FaceTrace, *ComputationKind::WithGtsBuffers)};
        streamRuntime.envShort(
            bufferKeys.size(),
            [&](void* stream, std::size_t part) {
              auto& entry = dataTable[bufferKeys[part]];
              const auto** traces = const_cast<const real**>(
                  entry.get<real*>(inner_keys::Wp::Id::FaceTrace)->getDeviceDataPtr());
              auto** buffers = entry.get<real*>(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr();
              const auto count = entry.get<real*>(inner_keys::Wp::Id::FaceBuffer)->getSize();
              const bool accumulates = part == 0 && !resetBuffers;

              if (accumulates) {
                device_.algorithms().accumulateBatchedData(
                    traces, buffers, kernels::SolverOf<Cfg>::FaceTraceSize, count, stream);
              } else {
                device_.algorithms().streamBatchedData(
                    traces, buffers, kernels::SolverOf<Cfg>::FaceTraceSize, count, stream);
              }
            },
            [&](std::size_t part) { return dataTable.contains(bufferKeys[part]); });
      },
      isRecurringTimestep(timeStepWidth));

  // depends on the current time, and therefore cannot be replayed from the graph above; it neither
  // reads nor writes what the graph computes after the local integral
  localKernel_.evaluateBatchedTimeDependentBc(
      dataTable, *clusterData_, clock_.host(), timeStepWidth, streamRuntime_);

  deviceLoops_.end(loop,
                   streamRuntime_.stream(),
                   regionComputeLocalIntegration_,
                   clusterData_->size(),
                   profilingId_);
  device_.api().popLastProfilingMark();
#else
  logError() << "The GPU kernels are disabled in this version of SeisSol.";
#endif // ACL_DEVICE
}

template <typename Cfg>
void WaveCluster<Cfg>::computeNeighborTracesDevice(
    SEISSOL_GPU_PARAM const StepParams& params,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& streamRuntime) {
#ifdef ACL_DEVICE
  auto& table = clusterData_->getConditionalTable();
  using TimeCommon = seissol::kernels::TimeCommon<Cfg>;

  // the interval of the step within that of a neighbor with a larger one
  const auto subtimeCoeffs = seissol::kernels::timeBasis<Cfg>().integrate(
      params.subTimeStart, params.timeStepSize + params.subTimeStart, params.neighborTimeStepSize);
  if (!configBoundary_.empty()) {
    configBoundary_.setIntervals(
        params.timeStepSize, params.subTimeStart, params.neighborTimeStepSize);
  }

  // Only work after the prediction reads the clock, so it may advance to the next step already; the
  // smallest kernel is the best one to begin a graph with (see StreamRuntime::addAnchor()).
  streamRuntime.env([&](void* stream) { clock_.advanceOnStream(params.timeStepSize, stream); });

  // the neighbors of each other configuration, and those of the same one
  const std::size_t otherConfigs = configBoundary_.empty() ? 0 : builtConfigCount();
  streamRuntime.envShort(
      otherConfigs + 1,
      [&](void* stream, std::size_t part) {
        if (part < otherConfigs) {
          configBoundary_.computeBatchedCanonical(table, part, stream);
        } else {
          TimeCommon::computeBatchedNeighborTraces(timeKernel_, subtimeCoeffs, table, stream);
        }
      },
      [&](std::size_t part) {
        return part < otherConfigs ? configBoundary_.hasBatchedCanonical(table, part)
                                   : TimeCommon::hasBatchedNeighborTraces(table);
      });
  if (otherConfigs > 0) {
    configBoundary_.computeBatchedFromCanonical(table, streamRuntime);
  }
#else
  logError() << "The GPU kernels are disabled in this version of SeisSol.";
#endif // ACL_DEVICE
}

template <typename Cfg>
void WaveCluster<Cfg>::computeNeighboringIntegrationDevice(
    SEISSOL_GPU_PARAM const StepParams& params) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;

  device_.api().putProfilingMark("computeNeighboring", device::ProfilingColors::Red);
  SCOREP_USER_REGION("computeNeighboringIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)
  const auto loop = deviceLoops_.begin(streamRuntime_.stream());

  const double timeStepWidth = params.timeStepSize;
  // (without the correctors of the cells that go on to the next step along)
  ConditionalTable& table = batches(predictsNext_);
  using seissol::parallel::runtime::StreamRuntime;

  // A step that comes again runs as one graph, from the traces of the neighbors to the stages of
  // the cells: each launch takes the host a while, and so do the gaps between them on the device.
  const bool recurring = isRecurringTimestep(timeStepWidth);
  // (the traces depend on where the step lies within that of a neighbor with a larger one)
  const auto runFromTraces = [&](ComputeGraphType type, const auto& handler) {
    const auto key =
        evaluatesTraces_
            ? initializer::GraphKey(
                  type, timeStepWidth, params.subTimeStart, params.neighborTimeStepSize)
            : initializer::GraphKey(type, timeStepWidth);
    streamRuntime_.runGraph(
        key.withJoinedStep(predictsNext_),
        *clusterData_,
        [&](StreamRuntime& streamRuntime) {
          computeNeighborTracesDevice(params, streamRuntime);
          handler(streamRuntime);
        },
        evaluatesTraces_ ? params.recurring : recurring);
  };
  // the correctors of the other cells, and the next step along: no fault, and no stage works on
  // these cells
  const auto joinSteps = [&]([[maybe_unused]] StreamRuntime& streamRuntime) {
    if constexpr (kernels::Spacetime<Cfg>::JoinsStepsOnDevice) {
      if (predictsNext_) {
        spacetimeKernel_.computeBatchedJoinedStep(
            seissol::kernels::timeBasis<Cfg>().step(ct_.maxTimeStepSize),
            clusterData_->getConditionalTable(),
            joinedStep_->joined,
            streamRuntime);
      }
    }
  };
  const auto correctStages = [&](StreamRuntime& streamRuntime) {
    for (auto& stage : cellStages_) {
      stage->correctDevice(params, recurring, streamRuntime);
    }
  };

  if (correctsAheadOfFaces()) {
    // The correctors of the other faces run while the friction law is still being solved: in a
    // small time cluster, both take the time a kernel needs at least, no matter how few cells and
    // faces they work on.
    runFromTraces(ComputeGraphType::FaceCorrectors, [&](StreamRuntime& streamRuntime) {
      neighborKernel_.computeBatchedFaceCorrectors(table, streamRuntime);
      joinSteps(streamRuntime);
    });
    waitForFaces();
    streamRuntime_.runGraph(
        initializer::GraphKey(ComputeGraphType::FaultFluxes, timeStepWidth),
        *clusterData_,
        [&](StreamRuntime& streamRuntime) {
          neighborKernel_.computeBatchedFaultFluxes(table, streamRuntime);
          correctStages(streamRuntime);
        },
        recurring);
  } else {
    runFromTraces(ComputeGraphType::NeighborIntegral, [&](StreamRuntime& streamRuntime) {
      neighborKernel_.computeBatchedNeighborsIntegral(table, streamRuntime);
      joinSteps(streamRuntime);
      correctStages(streamRuntime);
    });
  }

  device_.api().popLastProfilingMark();
  deviceLoops_.end(loop,
                   streamRuntime_.stream(),
                   regionComputeNeighboringIntegration_,
                   clusterData_->size(),
                   profilingId_);
#else
  logError() << "The GPU kernels are disabled in this version of SeisSol.";
#endif // ACL_DEVICE
}

template <typename Cfg>
void WaveCluster<Cfg>::computeLocalIntegrationFlops() {
  auto& estimate = estimate_[static_cast<int>(ComputePart::Local)];
  estimate = PerformanceEstimate{};

  auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  for (std::size_t cell = 0; cell < clusterData_->size(); ++cell) {
    estimate += spacetimeKernel_.metrics();
    estimate += localKernel_.metrics(cellInformation[cell].faceTypes);

    // the traces of the time derivatives on the faces that take them
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation[cell].ltsSetup.faceBuffer(face) == BufferType::Derivatives) {
        estimate += spacetimeKernel_.faceDerivativesMetrics();
      }
    }

    // Contribution from displacement/integrated displacement
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation[cell].faceTypes[face] == FaceType::FreeSurfaceGravity) {
        estimate += GravitationalFreeSurfaceBc<Cfg>::metrics(face);
      }
    }
  }
}

template <typename Cfg>
void WaveCluster<Cfg>::computeNeighborIntegrationFlops() {
  auto& estimateRegular = estimate_[static_cast<int>(ComputePart::Neighbor)];
  auto& estimateDR = estimate_[static_cast<int>(ComputePart::DRNeighbor)];

  estimateRegular = PerformanceEstimate{};
  estimateDR = PerformanceEstimate{};

  const auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  const auto* drMapping = clusterData_->var<LTS::DRMapping>(Cfg());
  for (std::size_t cell = 0; cell < clusterData_->size(); ++cell) {
    const auto [cellRegular, cellDR] =
        neighborKernel_.metrics(cellInformation[cell], drMapping[cell]);

    estimateRegular += cellRegular;
    estimateDR += cellDR;
    if (cellInformation[cell].weightAdjusted) {
      estimateRegular += neighborKernel_.weightAdjustMetrics();
    }
  }
}

template <typename Cfg>
PerformanceEstimate WaveCluster<Cfg>::predictionEstimate() const {
  return estimate_[static_cast<std::size_t>(ComputePart::Local)];
}

template <typename Cfg>
PerformanceEstimate WaveCluster<Cfg>::correctionEstimate() const {
  return estimate_[static_cast<std::size_t>(ComputePart::Neighbor)] +
         estimate_[static_cast<std::size_t>(ComputePart::DRNeighbor)];
}

template <typename Cfg>
void WaveCluster<Cfg>::computeFlops() {
  computeLocalIntegrationFlops();
  computeNeighborIntegrationFlops();
}

template <typename Cfg>
bool WaveCluster<Cfg>::outputsAhead(long steps) const {
  if (clusterData_->size() == 0 || receivers_.empty() || runTimeOutputs_) {
    return false;
  }
  // the times the host parts of the next steps start with, and the times of the next samples of
  // the outputs
  double time = ct_.correctionTime;
  std::vector<double> nextTimes;
  nextTimes.reserve(receivers_.size());
  for (const auto& slot : receivers_) {
    nextTimes.push_back(slot.nextTime);
  }
  for (long step = 0; step < steps; ++step) {
    const double timeStepSize =
        ct_.timeStepSize(time, ct_.stepsSinceLastSync + step * ct_.timeStepRate, syncTime_);
    for (std::size_t i = 0; i < receivers_.size(); ++i) {
      const auto sampling = receivers_[i].cluster->planSampling(nextTimes[i], time, timeStepSize);
      if (sampling.due) {
        return true;
      }
      nextTimes[i] = sampling.nextTime;
    }
    time += timeStepSize;
  }
  return false;
}

template <typename Cfg>
bool WaveCluster<Cfg>::mayPredictAhead(long steps) const {
  // without concurrent clusters, all layers share the memory where the kernel would leave the
  // integrals
  if (!joinedStep_.has_value() || !concurrent()) {
    return false;
  }
  double time = ct_.correctionTime;
  long ticks = ct_.stepsSinceLastSync;
  for (long step = 0; step < steps; ++step) {
    time += ct_.timeStepSize(time, ticks, syncTime_);
    ticks += ct_.timeStepRate;
  }
  // (the outputs read the field at a synchronization point)
  return ticks < ct_.stepsUntilSync &&
         isRecurringTimestep(ct_.timeStepSize(time, ticks, syncTime_));
}

template <typename Cfg>
int WaveCluster<Cfg>::workVariant(long steps) const {
  // the steps begin with a prediction, unless the correction before them has made it along; and
  // the last of them may make that of the step after them
  return joinedStep_.has_value() ? (predictsNext_ ? 1 : 0) + (mayPredictAhead(steps) ? 2 : 0) : 0;
}

template <typename Cfg>
recording::ConditionalTable& WaveCluster<Cfg>::batches(bool joined) {
  if (joined && joinedStep_.has_value()) {
    return joinedStep_->others;
  }
  return clusterData_->getConditionalTable();
}

template <typename Cfg>
void WaveCluster<Cfg>::incrementPerformanceMetrics(ComputePart part) {
  flopCounter_.incrementMetric(perfHandle_[static_cast<std::size_t>(part)],
                               estimate_[static_cast<std::size_t>(part)]);
}

template <typename Cfg>
std::vector<parallel::runtime::StreamRuntime*> WaveCluster<Cfg>::runtimes() {
  auto runtimes = CellCluster::runtimes();
  for (const auto& slot : receivers_) {
    if (slot.cluster->sampleRuntime() != nullptr) {
      runtimes.push_back(slot.cluster->sampleRuntime());
    }
  }
  return runtimes;
}

template <typename Cfg>
void WaveCluster<Cfg>::computeNeighboringIntegration(const StepParams& params) {
  const auto clusterSize = clusterData_->size();
  if (clusterSize == 0) {
    return;
  }
  SCOREP_USER_REGION("computeNeighboringIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)

  const auto loopBegin = LoopStatistics::begin();

  const auto* faceNeighbors = clusterData_->var<LTS::FaceNeighbors>();
  const real* zeroTrace = clusterData_->var<LTS::ZeroFaceTrace>(Cfg());

  // the stages that work on each cell after its correction, and the sums of their counts
  const std::size_t stageCount = cellStages_.size();
  for (auto& stage : cellStages_) {
    stage->beginCorrection(params);
  }
  std::array<std::array<std::atomic<std::size_t>, std::tuple_size_v<CellCounts>>, MaxCellStages>
      stageCounts{};

  const auto timestep = params.timeStepSize;

  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  const auto subtimeCoeffs = timeBasis.integrate(
      params.subTimeStart, timestep + params.subTimeStart, params.neighborTimeStepSize);

  const bool configBoundary = !configBoundary_.empty();
  if (configBoundary) {
    configBoundary_.setIntervals(timestep, params.subTimeStart, params.neighborTimeStepSize);
  }

  const parallel::runtime::HostRuntime::LoopName loopName(traceNeighboringIntegration_);
  parallel::runtime::HostRuntime::forRange(clusterSize, [&](std::size_t begin, std::size_t end) {
    std::array<const real*, Cell::NumFaces> neighborTraces{};
    std::array<CellCounts, MaxCellStages> rangeCounts{};

    // Scratch for the neighbours whose trace has to be evaluated or converted here. Written before
    // it is read, so it needs no initialisation; the frame holds it for the whole loop, one copy
    // per range. Each trace starts on a vector, also where the columns of a trace are not padded.
    constexpr auto TraceStride =
        kernels::getNumberOfAlignedReals<real>(kernels::neighborTraceSize<Cfg>());
    alignas(Alignment) real traceBuffer[Cell::NumFaces][TraceStride];
    std::array<real*, Cell::NumFaces> traceBuffers{};
    for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
      traceBuffers[i] = traceBuffer[i];
    }

    for (std::size_t cell = begin; cell < end; ++cell) {
      auto data = clusterData_->cellRef<Cfg>(cell);
      // the traces of the neighbors of other families, see ConfigBoundary
      std::array<const real*, Cell::NumFaces> coupledTraces{};

      seissol::kernels::TimeCommon<Cfg>::computeNeighborTraces(
          timeKernel_,
          data.template get<LTS::CellInformation>(),
          subtimeCoeffs,
          faceNeighbors[cell],
          data.template get<LTS::DRMapping>(),
          zeroTrace,
          traceBuffers,
          neighborTraces);
      if (configBoundary) {
        configBoundary_.computeNeighborTraces(data.template get<LTS::CellInformation>(),
                                              data.template get<LTS::Coupling>(),
                                              faceNeighbors[cell],
                                              zeroTrace,
                                              traceBuffers,
                                              neighborTraces,
                                              coupledTraces);
        neighborKernel_.computeNeighborsIntegral(data, neighborTraces, &coupledTraces);
      } else {
        neighborKernel_.computeNeighborsIntegral(data, neighborTraces, nullptr);
      }

      // the stages work on the cell while its data are still in the cache
      for (std::size_t stage = 0; stage < stageCount; ++stage) {
        const auto counts = cellStages_[stage]->correctCell(cell, data);
        for (std::size_t i = 0; i < counts.size(); ++i) {
          rangeCounts[stage][i] += counts[i];
        }
      }
    }

    for (std::size_t stage = 0; stage < stageCount; ++stage) {
      for (std::size_t i = 0; i < rangeCounts[stage].size(); ++i) {
        stageCounts[stage][i].fetch_add(rangeCounts[stage][i], std::memory_order_relaxed);
      }
    }
  });

  for (std::size_t stage = 0; stage < stageCount; ++stage) {
    CellCounts counts{};
    for (std::size_t i = 0; i < counts.size(); ++i) {
      counts[i] = stageCounts[stage][i].load(std::memory_order_relaxed);
    }
    cellStages_[stage]->endCorrection(counts);
  }

  loopStatistics_->end(regionComputeNeighboringIntegration_, clusterSize, profilingId_, loopBegin);
}

template <typename Cfg>
void WaveCluster<Cfg>::addCellStage(std::unique_ptr<CellStageBase> stage) {
  if (stage->config() != configIdOf<Cfg>()) {
    logError() << "A cell stage of the configuration" << stage->config()
               << "cannot work on the cells of the configuration" << configIdOf<Cfg>() << ".";
  }
  if (cellStages_.size() == MaxCellStages) {
    logError() << "A cell cluster takes at most" << MaxCellStages << "cell stages.";
  }
  // the configuration is that of the cluster, checked above
  cellStages_.emplace_back(static_cast<CellStage<Cfg>*>(stage.release()));
}

#define SEISSOL_INSTANTIATE(Cfg) template class WaveCluster<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::solver
