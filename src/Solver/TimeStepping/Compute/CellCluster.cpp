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

#include "CellCluster.h"

#include "Alignment.h"
#include "Common/ConfigDispatch.h"
#include "Common/ConfigRegistry.h"
#include "Common/Constants.h"
#include "Common/Executor.h"
#include "Common/Marker.h"
#include "Config.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "Initializer/BasicTypedefs.h"
#include "Initializer/CellLocalInformation.h"
#include "Initializer/LtsSetup.h"
#include "Initializer/MemoryManager.h"
#include "Initializer/Typedefs.h"
#include "Kernels/Common.h"
#include "Kernels/Interface.h"
#include "Kernels/LinearCK/GravitationalFreeSurfaceBC.h"
#include "Kernels/Plasticity.h"
#include "Kernels/PointSourceCluster.h"
#include "Kernels/Receiver.h"
#include "Kernels/Solver.h"
#include "Kernels/SolverSelector.h"
#include "Kernels/TimeCommon.h"
#include "Memory/Descriptor/LTS.h"
#include "Memory/MemoryAllocator.h"
#include "Memory/Tree/Layer.h"
#include "Monitoring/ActorStateStatistics.h"
#include "Monitoring/DeviceTimeline.h"
#include "Monitoring/FlopCounter.h"
#include "Monitoring/Instrumentation.h"
#include "Monitoring/LoopStatistics.h"
#include "Monitoring/Metric.h"
#include "Monitoring/Trace.h"
#include "Parallel/Runtime/HostRuntime.h"
#include "Physics/GhostState.h"
#include "Physics/NonlinearDirichlet.h"
#include "SeisSol.h"
#include "Solver/Settings.h"
#include "Solver/TimeStepping/Actor/AbstractTimeCluster.h"
#include "Solver/TimeStepping/Actor/ActorState.h"
#include "Solver/TimeStepping/Actor/StepParams.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cstddef>
#include <cstring>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>
#include <utils/logger.h>
#include <vector>

#ifdef ACL_DEVICE
#include "Initializer/BatchRecorders/DataTypes/ConditionalKey.h"
#include "Initializer/BatchRecorders/DataTypes/EncodedConstants.h"
#include "Initializer/DeviceGraph.h"
#include "Kernels/DeviceAux/IntegralAux.h"

#include <Device/AbstractAPI.h>
#endif

namespace seissol::solver {

namespace {

/// Whether a face of the cell is a nonlinear Dirichlet boundary, which evaluates the state of the
/// cell at the times of its quadrature, from the time derivatives.
bool hasNonlinearDirichletFace(const CellLocalInformation& cellInformation) {
  return std::ranges::any_of(cellInformation.faceTypes, [](FaceType faceType) {
    return faceType == FaceType::NonlinearDirichlet;
  });
}

} // namespace

template <typename Cfg>
CellCluster<Cfg>::CellCluster(unsigned int clusterId,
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
                              ActorStateStatistics* actorStateStatistics)
    : CellClusterInterface(
          maxTimeStepSize, timeStepRate, seissolInstance.executionPlace(clusterData->size())),
      // cluster ids
      settings_(settings), seissolInstance_(seissolInstance),
      configBoundary_(seissolInstance.parameters().model.configs()), streamRuntime_(4),
      globalData_(globalData), clusterData_(clusterData),
      sourceCluster_(seissol::kernels::PointSourceClusterPair{.host = nullptr, .device = nullptr}),
      // cells
      loopStatistics_(loopStatistics),
      deviceLoops_(loopStatistics, deviceTimeline, DeviceTimeline::Kind::Loops),
      actorStateStatistics_(actorStateStatistics),
      conditionalCounterHost_(1, seissol::memory::Memkind::Standard),
      conditionalCounterDevice_(1,
                                isDeviceOn() ? seissol::memory::Memkind::DeviceGlobalMemory
                                             : seissol::memory::Memkind::Standard),
      layerType_(layerType), printProgress_(printProgress), clusterId_(clusterId),
      globalClusterId_(globalClusterId), profilingId_(profilingId) {
  // assert all pointers are valid
  assert(clusterData_ != nullptr);
  assert(globalData_.onHost != nullptr);
  if constexpr (seissol::isDeviceOn()) {
    assert(globalData_.onDevice != nullptr);
  }

  // set timings to zero
  receiverTime_ = 0;

  spacetimeKernel_.setGlobalData(globalData);
  timeKernel_.setGlobalData(globalData);
  localKernel_.setGlobalData(globalData);
  localKernel_.setInitConds(&seissolInstance_.memoryManager().initialConditions(configIdOf<Cfg>()));
  localKernel_.setNonlinearDirichlet(
      &seissolInstance_.memoryManager().nonlinearDirichlet(configIdOf<Cfg>()));
  localKernel_.setAnalyticalGhostState(
      &seissolInstance_.memoryManager().analyticalGhostState(configIdOf<Cfg>()));
  localKernel_.setGravitationalAcceleration(seissolInstance_.gravitationSetup().acceleration);
  neighborKernel_.setGlobalData(globalData);
  if constexpr (seissol::isDeviceOn()) {
    // the device kernels of the faces between configurations read the constants of both
    for (const auto config : seissolInstance_.parameters().model.configs()) {
      dispatchConfig(config, [&](auto configCfg) {
        using ConfigCfg = decltype(configCfg);
        configBoundary_.template setDeviceGlobalData<ConfigCfg>(
            seissolInstance_.memoryManager().template globalData<ConfigCfg>().onDevice);
      });
    }
  }

  computeFlops();

  regionComputeLocalIntegration_ = loopStatistics_->getRegion("computeLocalIntegration");
  regionComputeNeighboringIntegration_ =
      loopStatistics_->getRegion("computeNeighboringIntegration");
  regionComputePointSources_ = loopStatistics_->getRegion("computePointSources");
  traceLocalIntegration_ = monitoring::Trace::name("computeLocalIntegration");
  traceNeighboringIntegration_ = monitoring::Trace::name("computeNeighboringIntegration");
  // (named once the trace records, after the cluster is complete)
  deviceLoops_.setTrace([this] { return description(); });

  conditionalCounterHost_[0] = 0;
  conditionalCounterDevice_.copyFrom(conditionalCounterHost_);

  perfHandle_[static_cast<std::size_t>(ComputePart::Local)] =
      seissolInstance.flopCounter().addMetric("local", "WP");
  perfHandle_[static_cast<std::size_t>(ComputePart::Neighbor)] =
      seissolInstance.flopCounter().addMetric("neighbor", "WP");
  perfHandle_[static_cast<std::size_t>(ComputePart::DRNeighbor)] =
      seissolInstance.flopCounter().addMetric("neighbor-dr", "DR");
  perfHandle_[static_cast<std::size_t>(ComputePart::PlasticityCheck)] =
      seissolInstance.flopCounter().addMetric("plasticity-check", "PL");
  perfHandle_[static_cast<std::size_t>(ComputePart::PlasticityYield)] =
      seissolInstance.flopCounter().addMetric("plasticity-yield", "PL");

  const auto* cellInfo = clusterData_->var<LTS::CellInformation>();
  real* const* derivatives = clusterData_->var<LTS::Derivatives>(Cfg());
  bool derivativesScratchNeeded = false;
  for (std::size_t i = 0; i < clusterData_->size(); ++i) {
    if (cellInfo[i].plasticityEnabled) {
      ++numPlasticCells_;
    }
    if (hasNonlinearDirichletFace(cellInfo[i]) && derivatives[i] == nullptr) {
      derivativesScratchNeeded = true;
    }
  }
  if (derivativesScratchNeeded) {
    constexpr std::size_t PerAlignment = Alignment / sizeof(real);
    derivativesSlot_ =
        (kernels::SolverOf<Cfg>::DerivativesSize + PerAlignment - 1) / PerAlignment * PerAlignment;
  }
}

template <typename Cfg>
void CellCluster<Cfg>::setPointSources(seissol::kernels::PointSourceClusterPair sourceCluster) {
  this->sourceCluster_ = std::move(sourceCluster);
  if (sourceCluster_.device != nullptr) {
    sourceCluster_.device->setClock(clock_.device());
  }
}

template <typename Cfg>
void CellCluster<Cfg>::writeReceivers(const StepParams& params,
                                      const kernels::ReceiverCluster::Sampling& sampling) {
  SCOREP_USER_REGION("writeReceivers", SCOREP_USER_REGION_TYPE_FUNCTION)

  if (receiverCluster_ != nullptr) {
    if (runTimeOutputs_) {
      receiverCluster_->sampleAtRunTime(
          clock_.device(), params.time, params.timeStepSize, executor_, streamRuntime_);
    } else {
      receiverCluster_->sample(
          sampling, params.time, params.timeStepSize, executor_, streamRuntime_);
    }
  }
}

template <typename Cfg>
void CellCluster<Cfg>::computeSources(const StepParams& params) {
#ifdef ACL_DEVICE
  device_.api().putProfilingMark("computeSources", device::ProfilingColors::Blue);
#endif
  SCOREP_USER_REGION("computeSources", SCOREP_USER_REGION_TYPE_FUNCTION)

  // Return when point sources not initialized. This might happen if there
  // are no point sources on this rank.
  auto* pointSourceCluster = [&]() -> kernels::PointSourceCluster* {
    if (executor_ == Executor::Device) {
      return sourceCluster_.device.get();
    } else {
      return sourceCluster_.host.get();
    }
  }();

  if (pointSourceCluster != nullptr) {
    if (executor_ == Executor::Device) {
      const auto loop = deviceLoops_.begin(streamRuntime_.stream());
      pointSourceCluster->addTimeIntegratedPointSources(
          params.time, params.timeStepSize, streamRuntime_);
      deviceLoops_.end(loop,
                       streamRuntime_.stream(),
                       regionComputePointSources_,
                       pointSourceCluster->size(),
                       profilingId_);
    } else {
      const auto loopBegin = LoopStatistics::begin();
      pointSourceCluster->addTimeIntegratedPointSources(
          params.time, params.timeStepSize, streamRuntime_);
      loopStatistics_->end(
          regionComputePointSources_, pointSourceCluster->size(), profilingId_, loopBegin);
    }
  }
#ifdef ACL_DEVICE
  device_.api().popLastProfilingMark();
#endif
}

template <typename Cfg>
void CellCluster<Cfg>::computeLocalIntegration(const StepParams& params) {
  SCOREP_USER_REGION("computeLocalIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)

  const auto loopBegin = LoopStatistics::begin();

  real* const* stepIntegrals = clusterData_->var<LTS::StepIntegrals>(Cfg());
  real* const* accumulatedIntegrals = clusterData_->var<LTS::AccumulatedIntegrals>(Cfg());
  real* const* derivatives = clusterData_->var<LTS::Derivatives>(Cfg());

  const kernels::LocalTmp<Cfg> tmp(seissolInstance_.gravitationSetup().acceleration);

  const auto timeStepWidth = params.timeStepSize;
  const auto startTime = params.time;
  const auto resetBuffers = params.resetBuffers;
  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  const auto integrationCoeffs = timeBasis.integrate(0, timeStepWidth, timeStepWidth);
  const bool integrate = settings_.integrate;
  static_assert(kernels::SolverOf<Cfg>::IntegralsSize == tensor::Q<Cfg>::size(),
                "the time integral of a step is laid out as the unknowns");
  static_assert(
      tensor::QIntegral<Cfg>::size() == tensor::Q<Cfg>::size(),
      "the time integral since the start is laid out as the unknowns (see LTS::Integrals)");

  const parallel::runtime::HostRuntime::LoopName loopName(traceLocalIntegration_);
  parallel::runtime::HostRuntime::forRange(
      clusterData_->size(), [&](std::size_t begin, std::size_t end) {
        // local integration buffer
        alignas(Alignment) real integrationBuffer[kernels::SolverOf<Cfg>::IntegralsSize];

        // the time derivatives of a cell with a nonlinear Dirichlet face that keeps none, which
        // the boundary reads; nothing in a cluster without such a cell
        seissol::memory::MemkindArray<real> derivativesScratch(seissol::memory::Memkind::Standard);
        if (derivativesSlot_ > 0) {
          derivativesScratch.resize(derivativesSlot_);
        }

        auto rangeTmp = tmp;

        for (std::size_t cell = begin; cell < end; ++cell) {
          auto data = clusterData_->cellRef<Cfg>(cell);

          // pointer for the call of the ADER-function
          real* bufferPointer = nullptr;
          if (data.template get<LTS::CellInformation>().ltsSetup.hasBuffer(
                  BufferType::StepIntegrals)) {
            // assert presence of the buffer
            assert(stepIntegrals[cell] != nullptr);

            bufferPointer = stepIntegrals[cell];
          } else {
            // work on local buffer
            bufferPointer = integrationBuffer;
          }

          // the nonlinear Dirichlet boundary evaluates the state of the cell at the times of its
          // quadrature, from the time derivatives
          const bool readsDerivatives =
              hasNonlinearDirichletFace(data.template get<LTS::CellInformation>());
          real* cellDerivatives = derivatives[cell];
          if (readsDerivatives && cellDerivatives == nullptr) {
            assert(derivativesScratch.size() >= derivativesSlot_ && derivativesSlot_ > 0);
            cellDerivatives = derivativesScratch.data();
          }
          rangeTmp.timeDerivatives = readsDerivatives ? cellDerivatives : nullptr;

          spacetimeKernel_.computeAder(integrationCoeffs.data(),
                                       timeStepWidth,
                                       data,
                                       rangeTmp,
                                       bufferPointer,
                                       cellDerivatives,
                                       true);

          // the outputs read the time integral since the start: that of the predictor over each
          // step, added up in binary64 (see LTS::Integrals)
          if (integrate) {
            kernel::integrateOutput<Cfg> integrateKrnl;
            integrateKrnl.I = bufferPointer;
            integrateKrnl.QIntegral = data.template get<LTS::Integrals>();
            integrateKrnl.execute();
          }

          // Compute local integrals (including local boundary conditions)
          localKernel_.computeIntegral(bufferPointer, data, rangeTmp, startTime, timeStepWidth);

          for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
            auto& curFaceDisplacements = data.template get<LTS::FaceDisplacements>()[face];
            // Note: Displacement for freeSurfaceGravity is computed in Time.cpp
            if (curFaceDisplacements != nullptr &&
                data.template get<LTS::CellInformation>().faceTypes[face] !=
                    FaceType::FreeSurfaceGravity) {
              kernel::addVelocity<Cfg> addVelocityKrnl;

              addVelocityKrnl.bindGlobals(*globalData_.onHost);
              addVelocityKrnl.faceDisplacement = data.template get<LTS::FaceDisplacements>()[face];
              addVelocityKrnl.I = bufferPointer;
              addVelocityKrnl.execute(face);
            }
          }

          // We've used a step integral so far -> accumulate update if needed.
          if (data.template get<LTS::CellInformation>().ltsSetup.hasBuffer(
                  BufferType::AccumulatedIntegrals)) {
            assert(accumulatedIntegrals[cell] != nullptr);

            if (resetBuffers) {
              std::memcpy(accumulatedIntegrals[cell],
                          bufferPointer,
                          kernels::SolverOf<Cfg>::IntegralsSize * sizeof(real));
            } else {
#pragma omp simd
              for (std::size_t dof = 0; dof < kernels::SolverOf<Cfg>::IntegralsSize; ++dof) {
                accumulatedIntegrals[cell][dof] += bufferPointer[dof];
              }
            }
          }
        }
      });

  loopStatistics_->end(
      regionComputeLocalIntegration_, clusterData_->size(), profilingId_, loopBegin);
}

template <typename Cfg>
void CellCluster<Cfg>::computeLocalIntegrationDevice(SEISSOL_GPU_PARAM const StepParams& params) {

#ifdef ACL_DEVICE
  using namespace seissol::recording;

  SCOREP_USER_REGION("computeLocalIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)
  device_.api().putProfilingMark("computeLocalIntegration", device::ProfilingColors::Yellow);

  const auto loop = deviceLoops_.begin(streamRuntime_.stream());

  auto& dataTable = clusterData_->getConditionalTable<inner_keys::Wp>();
  auto& indicesTable = clusterData_->getConditionalTable<inner_keys::Indices>();

  kernels::LocalTmp<Cfg> tmp(seissolInstance_.gravitationSetup().acceleration);

  const double timeStepWidth = params.timeStepSize;
  const bool resetBuffers = params.resetBuffers;
  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  const auto integrationCoeffs = timeBasis.integrate(0, timeStepWidth, timeStepWidth);

  const ComputeGraphType graphType =
      resetBuffers ? ComputeGraphType::AccumulatedVelocities : ComputeGraphType::StreamedVelocities;
  const auto computeGraphKey = initializer::GraphKey(graphType, timeStepWidth, true);
  streamRuntime_.runGraph(
      computeGraphKey,
      *clusterData_,
      [&](seissol::parallel::runtime::StreamRuntime& streamRuntime) {
        spacetimeKernel_.computeBatchedAder(integrationCoeffs.data(),
                                            timeStepWidth,
                                            *clusterData_,
                                            tmp,
                                            dataTable,
                                            true,
                                            streamRuntime);

        localKernel_.computeBatchedIntegral(dataTable, indicesTable, timeStepWidth, streamRuntime);

        for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
          const ConditionalKey key(*KernelNames::FaceDisplacements, *ComputationKind::None, face);
          if (dataTable.contains(key)) {
            auto& entry = dataTable[key];
            // NOTE: the integrated velocities are not stored separately; the recorded pointers
            // point into the integrated dofs, at the first velocity column
            // (model::MaterialT::VelocityOffset).

            kernel::gpu_addVelocity<Cfg> displacementKrnl;
            displacementKrnl.faceDisplacement =
                entry.get<real*>(inner_keys::Wp::Id::FaceDisplacement)->getDeviceDataPtr();
            displacementKrnl.integratedVelocities = const_cast<const real**>(
                entry.get<real*>(inner_keys::Wp::Id::Ivelocities)->getDeviceDataPtr());
            displacementKrnl.bindGlobals(*globalData_.onDevice);

            // Note: this kernel doesn't require tmp. memory
            displacementKrnl.numElements =
                entry.get<real*>(inner_keys::Wp::Id::FaceDisplacement)->getSize();
            displacementKrnl.streamPtr = streamRuntime_.stream();
            displacementKrnl.execute(face);
          }
        }

        // as on the host: the time integral of the predictor over the step, added up
        if (settings_.integrate) {
          const ConditionalKey integralKey(KernelNames::Time || KernelNames::Volume);
          if (dataTable.contains(integralKey)) {
            auto& entry = dataTable[integralKey];
            auto* steps = entry.get<real*>(inner_keys::Wp::Id::Idofs);
            auto* integrals = entry.get<double*>(inner_keys::Wp::Id::Integrals);
            if constexpr (!std::is_void_v<kernel::gpu_integrateOutput<Cfg>>) {
              static_assert(kernel::gpu_integrateOutput<Cfg>::TmpMaxMemRequiredInBytes == 0);
              kernel::gpu_integrateOutput<Cfg> integrateKrnl;
              integrateKrnl.numElements = steps->getSize();
              integrateKrnl.I = const_cast<const real**>(steps->getDeviceDataPtr());
              integrateKrnl.QIntegral = integrals->getDeviceDataPtr();
              integrateKrnl.streamPtr = streamRuntime.stream();
              integrateKrnl.execute();
            } else {
              // the older device code generators do not convert between precisions (see
              // codegen/kernels/outputintegral.py)
              kernels::device::aux::integral::accumulate(steps->getDeviceDataPtr(),
                                                         integrals->getDeviceDataPtr(),
                                                         tensor::Q<Cfg>::size(),
                                                         steps->getSize(),
                                                         streamRuntime.stream());
            }
          }
        }

        const ConditionalKey key =
            ConditionalKey(*KernelNames::Time, *ComputationKind::WithLtsBuffers);
        if (dataTable.contains(key)) {
          auto& entry = dataTable[key];

          if (resetBuffers) {
            device_.algorithms().streamBatchedData(
                const_cast<const real**>(
                    entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr()),
                entry.get<real*>(inner_keys::Wp::Id::Buffers)->getDeviceDataPtr(),
                tensor::I<Cfg>::Size,
                entry.get<real*>(inner_keys::Wp::Id::Idofs)->getSize(),
                streamRuntime_.stream());
          } else {
            device_.algorithms().accumulateBatchedData(
                const_cast<const real**>(
                    entry.get<real*>(inner_keys::Wp::Id::Idofs)->getDeviceDataPtr()),
                entry.get<real*>(inner_keys::Wp::Id::Buffers)->getDeviceDataPtr(),
                tensor::I<Cfg>::Size,
                entry.get<real*>(inner_keys::Wp::Id::Idofs)->getSize(),
                streamRuntime_.stream());
          }
        }
      },
      isRecurringTimestep(timeStepWidth));

  // reads the time of the step from the clock on the device, and so may be replayed in a graph of
  // its own steps; it neither reads nor writes what the graph above computes after the local
  // integral
  localKernel_.evaluateBatchedTimeDependentBc(
      dataTable, indicesTable, *clusterData_, clock_.device(), timeStepWidth, streamRuntime_);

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
void CellCluster<Cfg>::computeNeighboringIntegration(const StepParams& params) {
  if (settings_.plasticity) {
    computeNeighboringIntegrationImplementation<true>(params);
  } else {
    computeNeighboringIntegrationImplementation<false>(params);
  }
}

template <typename Cfg>
void CellCluster<Cfg>::computeNeighboringIntegrationDevice(
    SEISSOL_GPU_PARAM const StepParams& params) {
#ifdef ACL_DEVICE

  using namespace seissol::recording;

  device_.api().putProfilingMark("computeNeighboring", device::ProfilingColors::Red);
  SCOREP_USER_REGION("computeNeighboringIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)
  const auto loop = deviceLoops_.begin(streamRuntime_.stream());

  const double timeStepWidth = params.timeStepSize;
  auto& table = clusterData_->getConditionalTable<inner_keys::Wp>();

  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  const auto timeCoeffs = timeBasis.integrate(0, timeStepWidth, timeStepWidth);
  const auto subtimeCoeffs = timeBasis.integrate(
      params.subTimeStart, timeStepWidth + params.subTimeStart, params.neighborTimeStepSize);

  seissol::kernels::TimeCommon<Cfg>::computeBatchedIntegrals(
      timeKernel_, timeCoeffs.data(), subtimeCoeffs.data(), table, streamRuntime_);
  if (!configBoundary_.empty()) {
    configBoundary_.setIntervals(timeStepWidth, params.subTimeStart, params.neighborTimeStepSize);
    configBoundary_.computeBatchedIntegrals(table, streamRuntime_);
  }

  const ComputeGraphType graphType = ComputeGraphType::NeighborIntegral;
  const auto computeGraphKey = initializer::GraphKey(graphType);

  streamRuntime_.runGraph(
      computeGraphKey,
      *clusterData_,
      [&](seissol::parallel::runtime::StreamRuntime& streamRuntime) {
        neighborKernel_.computeBatchedNeighborsIntegral(table, streamRuntime);
      },
      true);

  if (settings_.plasticity) {
    const auto plasticityGraphKey =
        initializer::GraphKey(ComputeGraphType::Plasticity, timeStepWidth);
    auto* plasticity =
        clusterData_->var<LTS::Plasticity>(Cfg(), seissol::initializer::AllocationPlace::Device);
    auto* isAdjustableVector =
        clusterData_->var<LTS::FlagScratch>(seissol::initializer::AllocationPlace::Device);
    auto& indicesTable = clusterData_->getConditionalTable<inner_keys::Indices>();
    streamRuntime_.runGraph(
        plasticityGraphKey,
        *clusterData_,
        [&](seissol::parallel::runtime::StreamRuntime& streamRuntime) {
          seissol::kernels::Plasticity<Cfg>::computePlasticityBatched(
              timeStepWidth,
              seissolInstance_.parameters().model.tv,
              globalData_.onDevice,
              table,
              indicesTable,
              plasticity,
              conditionalCounterDevice_.data(),
              isAdjustableVector,
              streamRuntime);
        },
        isRecurringTimestep(timeStepWidth));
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
void CellCluster<Cfg>::computeLocalIntegrationFlops() {
  auto& estimate = estimate_[static_cast<int>(ComputePart::Local)];
  estimate = PerformanceEstimate{};

  auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  for (std::size_t cell = 0; cell < clusterData_->size(); ++cell) {
    estimate += spacetimeKernel_.metrics();
    estimate += localKernel_.metrics(cellInformation[cell].faceTypes);

    // Contribution from displacement/integrated displacement
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation->faceTypes[face] == FaceType::FreeSurfaceGravity) {
        estimate += GravitationalFreeSurfaceBc<Cfg>::metrics(face);
      }
    }
  }
}

template <typename Cfg>
void CellCluster<Cfg>::computeNeighborIntegrationFlops() {
  auto& estimateRegular = estimate_[static_cast<int>(ComputePart::Neighbor)];
  auto& estimateDR = estimate_[static_cast<int>(ComputePart::DRNeighbor)];

  estimateRegular = PerformanceEstimate{};
  estimateDR = PerformanceEstimate{};

  const auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  const auto* drMapping = clusterData_->var<LTS::DRMapping>(Cfg());
  for (std::size_t cell = 0; cell < clusterData_->size(); ++cell) {
    const auto [cellRegular, cellDR] = neighborKernel_.metrics(
        cellInformation[cell].faceTypes, cellInformation[cell].faceRelations, drMapping[cell]);

    estimateRegular += cellRegular;
    estimateDR += cellDR;
  }
}

template <typename Cfg>
void CellCluster<Cfg>::computeFlops() {
  computeLocalIntegrationFlops();
  computeNeighborIntegrationFlops();

  const auto [check, yield] = seissol::kernels::Plasticity<Cfg>::metrics();
  estimate_[static_cast<int>(ComputePart::PlasticityCheck)] = check;
  estimate_[static_cast<int>(ComputePart::PlasticityYield)] = yield;
}

template <typename Cfg>
ActResult CellCluster<Cfg>::act() {
  actorStateStatistics_->enter(state_);
  const auto result = AbstractTimeCluster::act();
  actorStateStatistics_->enter(state_);
  return result;
}

template <typename Cfg>
void CellCluster<Cfg>::handleNeighborPrediction(const NeighborCluster& /*...*/) {
  // Doesn't do anything
}
template <typename Cfg>
void CellCluster<Cfg>::handleNeighborCorrection(const NeighborCluster& /*...*/) {
  // Doesn't do anything
}
template <typename Cfg>
bool CellCluster<Cfg>::hostWork() const {
  return executor_ == Executor::Host || hasDifferentExecutorNeighbor();
}

template <typename Cfg>
bool CellCluster<Cfg>::outputsAhead(long steps) const {
  if (clusterData_->size() == 0 || receiverCluster_ == nullptr || runTimeOutputs_) {
    return false;
  }
  // the times and receiver times the host parts of the next steps start with
  double time = ct_.correctionTime;
  double receiverTime = receiverTime_;
  for (long step = 0; step < steps; ++step) {
    const double timeStepSize =
        ct_.timeStepSize(time, ct_.stepsSinceLastSync + step * ct_.timeStepRate, syncTime_);
    const auto sampling = receiverCluster_->planSampling(receiverTime, time, timeStepSize);
    if (sampling.due) {
      return true;
    }
    receiverTime = sampling.nextTime;
    time += timeStepSize;
  }
  return false;
}

template <typename Cfg>
StepWork CellCluster<Cfg>::prepare(ActorAction action) {
  const auto params = stepParams();
  StepWork work;
  work.hostWork = hostWork();

  if (action == ActorAction::Predict) {
    if (clusterData_->size() > 0) {
      // without a device, the clock is up to date on the host; it has to agree with the time (that
      // of an empty layer stays where it was set, see correct())
      assert(isDeviceOn() || *clock_.host() == params.time);

      if (receiverCluster_ != nullptr && !runTimeOutputs_) {
        receiverSampling_ =
            receiverCluster_->planSampling(receiverTime_, params.time, params.timeStepSize);
        receiverTime_ = receiverSampling_.nextTime;
        work.outputs = receiverSampling_.due;
      }
      incrementPerformanceMetrics(ComputePart::Local);
    }
  }

  if (action == ActorAction::Correct) {
    incrementPerformanceMetrics(ComputePart::Neighbor);
    incrementPerformanceMetrics(ComputePart::DRNeighbor);
    if (settings_.plasticity) {
      // here instead of with the device work, which a replay of a recording skips; the yielding
      // cells get counted on the device, and added at the synchronization points
      seissolInstance_.flopCounter().incrementMetric(
          perfHandle_[static_cast<std::size_t>(ComputePart::PlasticityCheck)],
          estimate_[static_cast<std::size_t>(ComputePart::PlasticityCheck)] * numPlasticCells_);
    }

    if (printProgress_) {
      const auto nextCorrectionSteps = ct_.nextCorrectionSteps();
      if (((nextCorrectionSteps / timeStepRate_) % 100) == 0) {
        logInfo() << "Max cluster / LTS cycle updates since sync: " << nextCorrectionSteps
                  << " at time " << ct_.nextCorrectionTime(syncTime_);
      }
    }
  }
  return work;
}

template <typename Cfg>
void CellCluster<Cfg>::predict() {
  assert(state_ == ActorState::Corrected);
  const auto params = stepParams();
  deviceLoops_.collect();

  if (clusterData_->size() == 0) {
    return;
  }

  if (executor_ == Executor::Device) {
    writeReceivers(params, receiverSampling_);
    computeLocalIntegrationDevice(params);
    computeSources(params);
  } else {
    // the prediction changes what the neighbors read; the work takes the sampling of its step
    // along, as the decisions about the next steps may come before it runs
    hostRuntime_.action({/*readsNeighbors=*/false, /*writesShared=*/true},
                        [this, params, sampling = receiverSampling_] {
                          writeReceivers(params, sampling);
                          computeLocalIntegration(params);
                          computeSources(params);
                        });
  }

  if (hasDifferentExecutorNeighbor()) {
    const auto other = executor_ == Executor::Device
                           ? seissol::initializer::AllocationPlace::Host
                           : seissol::initializer::AllocationPlace::Device;
    clusterData_->varSynchronizeTo<LTS::Buffers>(other, streamRuntime_.stream());
  }

  if (!concurrent()) {
    streamRuntime_.wait();
  }
}

template <typename Cfg>
void CellCluster<Cfg>::correct() {
  assert(state_ == ActorState::Predicted);
  const auto params = stepParams();
  deviceLoops_.collect();

  // as for the prediction; also the clock, which only the work of the layer reads
  if (clusterData_->size() == 0) {
    return;
  }

  // the end of the step, and of the next one: none after the synchronization point, which is not
  // set yet (CorrectionHook); the step count is that of the start of this step still
  const double end = params.time + params.timeStepSize;
  const double next =
      ct_.isLastStep(ct_.stepsSinceLastSync)
          ? std::numeric_limits<double>::infinity()
          : end + ct_.timeStepSize(end, ct_.stepsSinceLastSync + ct_.timeStepRate, syncTime_);

  if (executor_ == Executor::Device) {
    computeNeighboringIntegrationDevice(params);
    // what follows the correction (the derived outputs with state), on the stream of the cluster
    for (const auto& hook : correctionHooks_) {
      hook(layerId(), end, next, streamRuntime_.stream());
    }
  } else {
    // the correction reads what the neighbors share, and changes the DOFs only; what follows it
    // (the derived outputs with state) reads the DOFs of the cells at the end of the step
    hostRuntime_.action({/*readsNeighbors=*/true, /*writesShared=*/false},
                        [this, params, end, next] {
                          computeNeighboringIntegration(params);
                          for (const auto& hook : correctionHooks_) {
                            hook(layerId(), end, next, nullptr);
                          }
                        });
  }

  // the time of the cluster advances by the same step after the correction
  clock_.advance(params.timeStepSize, streamRuntime_);

  if (!concurrent()) {
    streamRuntime_.wait();
  }
}

template <typename Cfg>
void CellCluster<Cfg>::timeSet(double time) {
  clock_.set(time, streamRuntime_);
}

template <typename Cfg>
void CellCluster<Cfg>::countScriptFlops() {
  constexpr std::uint64_t Nodes = tensor::INodal<Cfg>::Shape[multisim::BasisDim<Cfg>];
  // per node and step, for all simulations
  std::uint64_t analytical = 0;
  if (const auto* state = localKernel_.analyticalGhostState(); state != nullptr) {
    for (std::size_t s = 0; s < Cfg::NumSimulations; ++s) {
      analytical += state->integral(s).flopsPerPoint();
    }
  }
  std::uint64_t nonlinear = 0;
  if (const auto* condition = localKernel_.nonlinearDirichlet(); condition != nullptr) {
    // the program of the device gives what the script gives alone; the rest is projected
    const auto* integral = executor_ == Executor::Device && condition->deviceIntegral() != nullptr
                               ? condition->deviceIntegral()
                               : &condition->integral();
    nonlinear = integral->flopsPerPoint() * Cfg::NumSimulations;
  }
  if (analytical == 0 && nonlinear == 0) {
    return;
  }
  std::uint64_t flops = 0;
  const auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  for (std::size_t cell = 0; cell < clusterData_->size(); ++cell) {
    for (const auto faceType : cellInformation[cell].faceTypes) {
      if (faceType == FaceType::Analytical) {
        flops += analytical * Nodes;
      } else if (faceType == FaceType::NonlinearDirichlet) {
        flops += nonlinear * Nodes;
      }
    }
  }
  // no padding: every operation counted is needed
  auto& estimate = estimate_[static_cast<int>(ComputePart::Local)];
  estimate.hardwareFlop += flops;
  estimate.nonzeroFlop += flops;
}

template <typename Cfg>
void CellCluster<Cfg>::reset() {
  AbstractTimeCluster::reset();
  if (!scriptFlopsCounted_) {
    countScriptFlops();
    scriptFlopsCounted_ = true;
  }
#ifdef ACL_DEVICE
  // before the first step of the run, which a graph may record
  if (!timeDependentBcPrepared_ && executor_ == Executor::Device && clusterData_->size() > 0) {
    using namespace seissol::recording;
    localKernel_.prepareBatchedTimeDependentBc(
        clusterData_->getConditionalTable<inner_keys::Wp>(),
        clusterData_->getConditionalTable<inner_keys::Indices>(),
        *clusterData_,
        streamRuntime_);
  }
  timeDependentBcPrepared_ = true;
#endif
}

template <typename Cfg>
ActorEvent CellCluster<Cfg>::recordActionEvent() {
  return streamRuntime_.eventRecord();
}

template <typename Cfg>
void CellCluster<Cfg>::waitForEvent(SEISSOL_GPU_PARAM const ActorEvent& event) {
#ifdef ACL_DEVICE
  if (executor_ == Executor::Host) {
    // the host kernels run right away, so the host has to wait (they never get recorded)
    device_.api().syncEventWithHost(event.get());
  } else {
    streamRuntime_.eventSync(event);
  }
#endif
}

template <typename Cfg>
void CellCluster<Cfg>::incrementPerformanceMetrics(ComputePart part) {
  seissolInstance_.flopCounter().incrementMetric(perfHandle_[static_cast<std::size_t>(part)],
                                                 estimate_[static_cast<std::size_t>(part)]);
}

template <typename Cfg>
unsigned int CellCluster<Cfg>::getClusterId() const {
  return clusterId_;
}

template <typename Cfg>
std::size_t CellCluster<Cfg>::layerId() const {
  return clusterData_->id();
}

template <typename Cfg>
unsigned int CellCluster<Cfg>::getGlobalClusterId() const {
  return globalClusterId_;
}

template <typename Cfg>
HaloType CellCluster<Cfg>::getLayerType() const {
  return layerType_;
}
template <typename Cfg>
void CellCluster<Cfg>::setTime(double time) {
  AbstractTimeCluster::setTime(time);
  this->receiverTime_ = time;
  if (receiverCluster_ != nullptr) {
    receiverCluster_->setNextSampleTime(time);
  }
}

template <typename Cfg>
void CellCluster<Cfg>::setRunTimeOutputs(bool runTimeOutputs) {
  runTimeOutputs_ = runTimeOutputs;
}

template <typename Cfg>
std::vector<parallel::runtime::StreamRuntime*> CellCluster<Cfg>::runtimes() {
  std::vector<parallel::runtime::StreamRuntime*> runtimes{&streamRuntime_};
  if (receiverCluster_ != nullptr && receiverCluster_->sampleRuntime() != nullptr) {
    runtimes.push_back(receiverCluster_->sampleRuntime());
  }
  return runtimes;
}

template <typename Cfg>
void CellCluster<Cfg>::finalize() {
  sourceCluster_.host.reset(nullptr);
  sourceCluster_.device.reset(nullptr);
  AbstractTimeCluster::finalize();
  deviceLoops_.release();
  clock_.dispose();
  streamRuntime_.dispose();

  logDebug() << "#(time steps):" << numberOfTimeSteps_;
}

template <typename Cfg>
template <bool UsePlasticity>
void CellCluster<Cfg>::computeNeighboringIntegrationImplementation(const StepParams& params) {
  const auto clusterSize = clusterData_->size();
  if (clusterSize == 0) {
    return;
  }
  SCOREP_USER_REGION("computeNeighboringIntegration", SCOREP_USER_REGION_TYPE_FUNCTION)

  const auto loopBegin = LoopStatistics::begin();

  const auto* faceNeighbors = clusterData_->var<LTS::FaceNeighbors>();
  const auto* drMapping = clusterData_->var<LTS::DRMapping>(Cfg());
  const auto* cellInformation = clusterData_->var<LTS::CellInformation>();
  const auto* plasticity = clusterData_->var<LTS::Plasticity>(Cfg());
  // written only where the configuration uses plasticity
  // NOLINTNEXTLINE(misc-const-correctness)
  auto* pstrain = clusterData_->var<LTS::PStrain>(Cfg());

  // the cells whose plasticity yields, counted per range of cells and summed up (without
  // plasticity, neither counter changes)
  // NOLINTNEXTLINE(misc-const-correctness)
  std::atomic<std::size_t> numberOfTetsWithPlasticYielding{0};

  const auto tV = seissolInstance_.parameters().model.tv;

  const auto timestep = params.timeStepSize;
  const auto oneMinusIntegratingFactor =
      seissol::kernels::Plasticity<Cfg>::computeRelaxTime(tV, timestep);

  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  const auto timeCoeffs = timeBasis.integrate(0, timestep, timestep);
  const auto subtimeCoeffs = timeBasis.integrate(
      params.subTimeStart, timestep + params.subTimeStart, params.neighborTimeStepSize);

  const bool configBoundary = !configBoundary_.empty();
  if (configBoundary) {
    configBoundary_.setIntervals(timestep, params.subTimeStart, params.neighborTimeStepSize);
  }

  const parallel::runtime::HostRuntime::LoopName loopName(traceNeighboringIntegration_);
  parallel::runtime::HostRuntime::forRange(clusterSize, [&](std::size_t begin, std::size_t end) {
    std::array<real*, Cell::NumFaces> timeIntegrated{};
    std::array<real*, Cell::NumFaces> faceNeighborsPrefetch{};
    // NOLINTNEXTLINE(misc-const-correctness)
    std::size_t yielding = 0;

    for (std::size_t cell = begin; cell < end; ++cell) {
      auto data = clusterData_->cellRef<Cfg>(cell);

      // Scratch for the neighbours whose time integral has to be computed here.
      // Written before it is read, so it needs no initialisation; the frame
      // holds it for the whole loop, one copy per range.
      alignas(Alignment)
          real integrationBuffer[Cell::NumFaces][kernels::SolverOf<Cfg>::IntegralsSize];
      std::array<real*, Cell::NumFaces> integrationBuffers{};
      for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
        integrationBuffers[i] = integrationBuffer[i];
      }

      seissol::kernels::TimeCommon<Cfg>::computeIntegrals(timeKernel_,
                                                          data.template get<LTS::CellInformation>(),
                                                          timeCoeffs.data(),
                                                          subtimeCoeffs.data(),
                                                          faceNeighbors[cell],
                                                          integrationBuffers,
                                                          timeIntegrated);
      if (configBoundary) {
        configBoundary_.computeIntegrals(data.template get<LTS::CellInformation>(),
                                         data.template get<LTS::Coupling>(),
                                         faceNeighbors[cell],
                                         integrationBuffers,
                                         timeIntegrated);
      }

      faceNeighborsPrefetch[0] = (cellInformation[cell].faceTypes[1] != FaceType::DynamicRupture)
                                     ? static_cast<real*>(faceNeighbors[cell][1])
                                     : drMapping[cell][1].godunov;
      faceNeighborsPrefetch[1] = (cellInformation[cell].faceTypes[2] != FaceType::DynamicRupture)
                                     ? static_cast<real*>(faceNeighbors[cell][2])
                                     : drMapping[cell][2].godunov;
      faceNeighborsPrefetch[2] = (cellInformation[cell].faceTypes[3] != FaceType::DynamicRupture)
                                     ? static_cast<real*>(faceNeighbors[cell][3])
                                     : drMapping[cell][3].godunov;

      // fourth face's prefetches: the next cell of the range, which comes next on this thread
      if (cell + 1 < end) {
        faceNeighborsPrefetch[3] =
            (cellInformation[cell + 1].faceTypes[0] != FaceType::DynamicRupture)
                ? static_cast<real*>(faceNeighbors[cell + 1][0])
                : drMapping[cell + 1][0].godunov;
      } else {
        faceNeighborsPrefetch[3] = static_cast<real*>(faceNeighbors[cell][3]);
      }

      neighborKernel_.computeNeighborsIntegral(data, timeIntegrated, faceNeighborsPrefetch);

      if constexpr (UsePlasticity) {
        if (data.template get<LTS::CellInformation>().plasticityEnabled) {
          yielding +=
              seissol::kernels::Plasticity<Cfg>::computePlasticity(oneMinusIntegratingFactor,
                                                                   timestep,
                                                                   tV,
                                                                   globalData_.onHost,
                                                                   &plasticity[cell],
                                                                   data.template get<LTS::Dofs>(),
                                                                   pstrain[cell]);
        }
      }
    }

    if constexpr (UsePlasticity) {
      numberOfTetsWithPlasticYielding.fetch_add(yielding, std::memory_order_relaxed);
    }
  });

  if constexpr (UsePlasticity) {
    conditionalCounterHost_[0] += numberOfTetsWithPlasticYielding.load(std::memory_order_relaxed);
  }

  loopStatistics_->end(regionComputeNeighboringIntegration_, clusterSize, profilingId_, loopBegin);
}

template <typename Cfg>
void CellCluster<Cfg>::synchronizeTo(seissol::initializer::AllocationPlace place, void* stream) {
  if constexpr (isDeviceOn()) {
    if ((place == initializer::AllocationPlace::Host && executor_ == Executor::Device) ||
        (place == initializer::AllocationPlace::Device && executor_ == Executor::Host)) {
      clusterData_->synchronizeTo(place, stream);
    }
  }
}

template <typename Cfg>
void CellCluster<Cfg>::finishPhase() {
  // the device is past all loops of the epoch
  deviceLoops_.collectAll();

  const auto cells = conditionalCounterHost_[0];
  seissolInstance_.flopCounter().incrementMetric(
      perfHandle_[static_cast<std::size_t>(ComputePart::PlasticityYield)],
      estimate_[static_cast<std::size_t>(ComputePart::PlasticityYield)] * cells);

  conditionalCounterHost_.copyFrom(conditionalCounterDevice_);
  const auto cells2 = conditionalCounterHost_[0];
  seissolInstance_.flopCounter().incrementMetric(
      perfHandle_[static_cast<std::size_t>(ComputePart::PlasticityYield)],
      estimate_[static_cast<std::size_t>(ComputePart::PlasticityYield)] * cells2);

  conditionalCounterHost_[0] = 0;
  conditionalCounterDevice_.copyFrom(conditionalCounterHost_);
}

template <typename Cfg>
std::string CellCluster<Cfg>::description() const {
  const auto identifier = clusterData_->getIdentifier();
  const std::string haloStr = identifier.halo == HaloType::Interior ? "interior" : "copy";
  // the time cluster, and the configuration where there can be several
  return "compute-" + haloStr + "-" + std::to_string(identifier.lts) +
         (builtConfigCount() > 1 ? "-config" + std::to_string(identifier.config) : std::string());
}

#define SEISSOL_INSTANTIATE(Cfg) template class CellCluster<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::solver
