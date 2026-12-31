// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "Receiver.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/DataCollector.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/SimulationSettings.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/FlopCounter.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/BasisFunction.h"
#include "Core/Parallel/Helper.h"
#include "Core/Parallel/Runtime/HostActor.h"
#include "Core/Parallel/Runtime/HostRuntime.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/Parallel/Trace.h"
#include "Core/Run/Context.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/runtime.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <numeric>
#include <string>
#include <unordered_map>
#include <utility>
#include <utils/logger.h>
#include <vector>
#include <yateto.h>

#ifdef ACL_DEVICE
#include "Core/Parallel/DeviceAux/HostCopyAux.h"

#include <Device/device.h>
#endif

namespace seissol::kernels {

Receiver::Receiver(std::size_t pointId, Eigen::Vector3d position, size_t reserved)
    : pointId(pointId), position(std::move(position)) {
  output.reserve(reserved);
}

template <typename Cfg>
ReceiverBasis<Cfg>::ReceiverBasis(const Eigen::Vector3d& position,
                                  const seissol::geometry::CellTransform& transform) {
  const auto xiEtaZeta = transform.spaceToRef(position);
  basisFunctions = basis_function::SampledBasisFunctions<double>(
      Cfg::ConvergenceOrder, xiEtaZeta[0], xiEtaZeta[1], xiEtaZeta[2]);
  basisFunctionDerivatives = basis_function::SampledBasisFunctionDerivatives<double>(
      Cfg::ConvergenceOrder, xiEtaZeta[0], xiEtaZeta[1], xiEtaZeta[2]);
  basisFunctionDerivatives.transformToGlobalCoordinates(
      transform, xiEtaZeta[0], xiEtaZeta[1], xiEtaZeta[2]);
}

template <typename Cfg>
ReceiverCell<Cfg>::ReceiverCell(std::size_t meshId,
                                std::vector<LTS::Ref<Cfg>> dataHost,
                                std::vector<LTS::Ref<Cfg>> dataDevice)
    : meshId(meshId), dataHost(std::move(dataHost)), dataDevice(std::move(dataDevice)) {}

template <typename Cfg>
ReceiverClusterImpl<Cfg>::ReceiverClusterImpl(
    const CompoundGlobalData<Cfg>& global,
    const std::vector<std::size_t>& quantities,
    double samplingInterval,
    double syncPointInterval,
    const std::vector<std::shared_ptr<DerivedReceiverQuantity>>& derivedQuantities,
    RunContext& run,
    const ReceiverCells& cells)
    : quantities_(quantities), estimatePerCell_(spacetimeKernel_.metrics()),
      estimatePerCellStep_(timeKernel_.metrics()),
      estimatePerPoint_(
          PerformanceEstimate::fromKernel<kernel::evaluateDOFSAtPoint<Cfg>>() +
          PerformanceEstimate::fromKernel<kernel::evaluateDerivativeDOFSAtPoint<Cfg>>()),
      samplingInterval_(samplingInterval), syncPointInterval_(syncPointInterval),
      simulationCount_(cells.settings.simulationCount), copyCount_(cells.settings.copyCount()),
      derivedQuantities_(derivedQuantities), run_(run), storage_(cells.storage),
      gravitationalAcceleration_(cells.gravitationalAcceleration),
      predictionShift_(cells.predictionShift) {
  timeKernel_.setGlobalData(global);
  spacetimeKernel_.setGlobalData(global);

  perfHandle_ = run_.flopCounter().addMetric("receiver", "WP");
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::addReceiver(std::size_t meshId,
                                           std::size_t pointId,
                                           const Eigen::Vector3d& point,
                                           const seissol::geometry::MeshReader& mesh,
                                           const LTS::Backmap& backmap) {
  const auto transform = seissol::geometry::AffineTransform::fromMeshCell(meshId, mesh);

  if (!extraRuntime_.has_value()) {
    // use an extra stream if we have receivers
    extraRuntime_.emplace(0);
  }

  // (time + number of quantities) * number of samples until sync point
  const size_t reserved = ncols() * (syncPointInterval_ / samplingInterval_ + 1);

  if (!meshToReceiverCell_.contains(meshId)) {
    auto& ltsStorage = storage_;

    meshToReceiverCell_[meshId] = receiverCells_.size();

    constexpr auto DevicePlace =
        isDeviceOn() ? initializer::AllocationPlace::Device : initializer::AllocationPlace::Host;
    std::vector<LTS::Ref<Cfg>> dataHost;
    std::vector<LTS::Ref<Cfg>> dataDevice;
    std::vector<typename ReceiverCell<Cfg>::ShiftSource> shiftSources;
    for (std::size_t copy = 0; copy < copyCount_; ++copy) {
      const auto position = backmap.get(meshId, copy);
      dataHost.emplace_back(ltsStorage.template lookupRef<Cfg>(position));
      dataDevice.emplace_back(ltsStorage.template lookupRef<Cfg>(position, DevicePlace));
      if (predictionShift_ == nullptr) {
        continue;
      }
      const auto unknownsAt = [&](initializer::AllocationPlace place) {
        return static_cast<real*>(predictionShift_->unknownsOf(ltsStorage, position, place));
      };
      if (auto* unknowns = unknownsAt(initializer::AllocationPlace::Host); unknowns != nullptr) {
        shiftSources.push_back({.position = position,
                                .unknownsHost = unknowns,
                                .unknownsDevice = unknownsAt(DevicePlace)});
      }
    }

    auto& cell = receiverCells_.emplace_back(meshId, std::move(dataHost), std::move(dataDevice));
    cell.ltsPosition = backmap.get(meshId, 0).global;
    cell.shiftSources = std::move(shiftSources);
  }

  receiverCells_[meshToReceiverCell_.at(meshId)].receiverIds.emplace_back(receivers_.size());

  receivers_.emplace_back(pointId, point, reserved);
  receiverBases_.emplace_back(point, transform);
}

template <typename Cfg>
ReceiverCluster::Sampling ReceiverClusterImpl<Cfg>::planSampling(double time,
                                                                 double expansionPoint,
                                                                 double timeStepWidth) const {
  Sampling sampling;
  sampling.time = time;
  sampling.nextTime = time;
  while (sampling.nextTime < expansionPoint + timeStepWidth) {
    sampling.nextTime += samplingInterval_;
    ++sampling.steps;
  }
  sampling.due =
      !receivers_.empty() && time >= expansionPoint && time < expansionPoint + timeStepWidth;
  return sampling;
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::sampleReceiver(std::size_t cell,
                                              double time,
                                              double expansionPoint,
                                              double timeStepWidth,
                                              Executor executor,
                                              const void* gathered) {
  using Multisim = seissol::multisim::MultisimHelperWrapper<Cfg>;

  const auto timeBasis = seissol::kernels::timeBasis<Cfg>();
  alignas(Alignment) real timeEvaluated[tensor::Q<Cfg>::size()]{};
  alignas(Alignment) double timeEvaluatedAtPoint[tensor::QAtPoint<Cfg>::size()]{};
  alignas(
      Alignment) double timeEvaluatedDerivativesAtPoint[tensor::QDerivativeAtPoint<Cfg>::size()]{};
  alignas(PagesizeStack) real timeDerivatives[SolverOf<Cfg>::DerivativesSize]{};
  // for a cell whose prediction is shifted
  alignas(Alignment) real shift[tensor::Q<Cfg>::size()]{};
  alignas(Alignment) real shiftedDofs[tensor::Q<Cfg>::size()]{};

  kernels::LocalTmp<Cfg> tmp(gravitationalAcceleration_);

  constexpr auto Variant = configIdOf<Cfg>();
  runtime::kernel::evaluateDOFSAtPoint krnl;
  krnl.QAtPoint = runtime::init::QAtPoint::view(Variant, timeEvaluatedAtPoint);
  krnl.Q = runtime::init::Q::view(Variant, timeEvaluated);
  runtime::kernel::evaluateDerivativeDOFSAtPoint derivativeKrnl;
  derivativeKrnl.QDerivativeAtPoint =
      runtime::init::QDerivativeAtPoint::view(Variant, timeEvaluatedDerivativesAtPoint);
  derivativeKrnl.Q = runtime::init::Q::view(Variant, timeEvaluated);

  auto qAtPoint = init::QAtPoint<Cfg>::view::create(timeEvaluatedAtPoint);
  const auto qDerivativeAtPoint =
      init::QDerivativeAtPoint<Cfg>::view::create(timeEvaluatedDerivativesAtPoint);

  const auto& receiverCell = receiverCells_[cell];
  const auto copies = receiverCell.dataHost.size();

  // A sample takes the time, then the quantities of one simulation after the other. The copies of
  // the cell fill in the simulations they hold, so the samples of this time step are laid out
  // first, as many as planSampling() plans for it. (only the handler of the cell touches its
  // receivers)
  const auto samplingSteps = planSampling(time, expansionPoint, timeStepWidth).steps;
  const auto columns = ncols();
  const auto columnsPerSimulation = (columns - 1) / simulationCount_;
  std::vector<std::size_t> firstSample(receiverCell.receiverIds.size());
  for (std::size_t j = 0; j < receiverCell.receiverIds.size(); ++j) {
    auto& output = receivers_[receiverCell.receiverIds[j]].output;
    firstSample[j] = output.size();
    output.resize(firstSample[j] + samplingSteps * columns);
  }

  std::vector<double> derivedValues;

  // the variables of the cell, with the unknowns gathered from the device (when it computes them)
  initializer::LayerView gatheredView;
  // and with shifted DOFs, if its prediction starts from such
  initializer::LayerView shiftedView;
  const auto* bytes = static_cast<const std::byte*>(gathered);

  for (std::size_t copy = 0; copy < copies; ++copy) {
    auto tmpReceiverData{receiverCell.dataHost[copy]};

    if (executor == Executor::Device) {
      // the collectors hold the copies of a cell one after the other
      const auto gatherIndex = cell * copies + copy;
      const real* dofs = gathered == nullptr
                             ? deviceCollector_->get(gatherIndex)
                             : deviceCollector_->get(gatherIndex, bytes + dofsOffset_);
      gatheredView = tmpReceiverData.view();
      // (only read)
      // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
      gatheredView.relocate<LTS::Dofs>(const_cast<real*>(dofs));
      if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
        const real* dofsAne = gathered == nullptr
                                  ? deviceCollectorAne_->get(gatherIndex)
                                  : deviceCollectorAne_->get(gatherIndex, bytes + dofsAneOffset_);
        // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
        gatheredView.relocate<LTS::DofsAne>(const_cast<real*>(dofsAne));
      }
      tmpReceiverData = LTS::Ref<Cfg>(gatheredView, tmpReceiverData.cell());
    }

    const bool isShifted = !receiverCell.shiftSources.empty();
    if (isShifted) {
      const auto& source = receiverCell.shiftSources[copy];
      const real* unknowns = source.unknownsHost;
      if (executor == Executor::Device) {
        unknowns = gathered == nullptr
                       ? deviceCollectorShift_->get(source.gatherIndex)
                       : deviceCollectorShift_->get(source.gatherIndex, bytes + shiftOffset_);
      }
      predictionShift_->shiftOf(storage_, source.position, unknowns, shift);
      const real* dofs = tmpReceiverData.template get<LTS::Dofs>();
      for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
        shiftedDofs[i] = dofs[i] + shift[i];
      }
      shiftedView = tmpReceiverData.view();
      shiftedView.relocate<LTS::Dofs>(shiftedDofs);
      tmpReceiverData = LTS::Ref<Cfg>(shiftedView, tmpReceiverData.cell());
    }

    const auto integrationCoeffs = timeBasis.integrate(0, timeStepWidth, timeStepWidth);
    spacetimeKernel_.computeAder(integrationCoeffs.data(),
                                 timeStepWidth,
                                 tmpReceiverData,
                                 tmp,
                                 timeEvaluated, // useless but the interface requires it
                                 timeDerivatives,
                                 /*updateDisplacement=*/false);

    double receiverTime = time;
    for (std::size_t step = 0; step < samplingSteps; ++step) {
      const auto coeffs = timeBasis.point(receiverTime - expansionPoint, timeStepWidth);

      timeKernel_.evaluate(coeffs.data(), timeDerivatives, timeEvaluated);
      if (isShifted) {
        for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
          timeEvaluated[i] -= shift[i];
        }
      }

      for (std::size_t j = 0; j < receiverCell.receiverIds.size(); ++j) {
        const auto receiverId = receiverCell.receiverIds[j];
        auto& receiver = receivers_[receiverId];
        const auto& basis = receiverBases_[receiverId];

        krnl.basisFunctionsAtPoint =
            runtime::init::basisFunctionsAtPoint::view(Variant, basis.basisFunctions.data().data());
        derivativeKrnl.basisFunctionDerivativesAtPoint =
            runtime::init::basisFunctionDerivativesAtPoint::view(
                Variant, basis.basisFunctionDerivatives.data().data());

        krnl.execute(Variant);
        derivativeKrnl.execute(Variant);

        auto* sample = receiver.output.data() + firstSample[j] + step * columns;
        sample[0] = receiverTime;
        for (auto fused = Multisim::MultisimStart; fused < Multisim::MultisimEnd; ++fused) {
          const auto sim = copy * Cfg::NumSimulations + (fused - Multisim::MultisimStart);
          if (sim >= simulationCount_) {
            // the fused simulations past the last one only fill up the last copy
            break;
          }
          auto* target = sample + 1 + sim * columnsPerSimulation;
          for (const auto quantity : quantities_) {
            const auto value = seissol::multisim::multisimWrap<Cfg>(qAtPoint, fused, quantity);
            if (!std::isfinite(value)) {
              logError() << "Detected Inf/NaN in receiver output at time" << receiverTime << "s at"
                         << receiver.position[0] << "," << receiver.position[1] << ","
                         << receiver.position[2] << "in simulation" << sim << ". Aborting.";
            }
            *target++ = value;
          }
          if (!derivedQuantities_.empty()) {
            const auto gradient = velocityGradient<Cfg>(qDerivativeAtPoint, fused);
            derivedValues.clear();
            for (const auto& derived : derivedQuantities_) {
              derived->compute(derivedValues, gradient);
            }
            std::ranges::copy(derivedValues, target);
          }
        }
      }

      receiverTime += samplingInterval_;
    }
  }
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::countSamples(std::size_t samplingSteps) {
  // every copy of a cell is evaluated
  const auto cellCount = receiverCells_.size() * copyCount_;
  const auto recvCount = receivers_.size() * copyCount_;
  run_.flopCounter().incrementMetric(perfHandle_,
                                     estimatePerCell_ * cellCount +
                                         estimatePerCellStep_ * cellCount * samplingSteps +
                                         estimatePerPoint_ * recvCount * samplingSteps);
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::sampleAll(const Sampling& sampling,
                                         double expansionPoint,
                                         double timeStepWidth,
                                         Executor executor,
                                         const void* gathered) {
  static const auto TraceName = monitoring::Trace::name("receivers");
  const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
  parallel::runtime::HostRuntime::forEach(receiverCells_.size(), [&](std::size_t cell) {
    sampleReceiver(cell, sampling.time, expansionPoint, timeStepWidth, executor, gathered);
  });
  countSamples(sampling.steps);
}

template <typename Cfg>
parallel::runtime::HostActor::Staging
    ReceiverClusterImpl<Cfg>::gatherForHost(parallel::runtime::StreamRuntime& runtime,
                                            [[maybe_unused]] const double* deviceClock) {
  const auto staging = hostQueue_->take(runtime);
  auto* bytes = static_cast<std::byte*>(staging.device);
#ifdef ACL_DEVICE
  if (deviceClock != nullptr) {
    // by a kernel, as the copy engines may be busy with a large copy of another stream
    kernels::device::aux::hostcopy::copyToHost(
        bytes, deviceClock, sizeof(double), runtime.stream());
  }
#endif
  deviceCollector_->gatherTo(bytes + dofsOffset_, runtime.stream());
  if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
    deviceCollectorAne_->gatherTo(bytes + dofsAneOffset_, runtime.stream());
  }
  if (deviceCollectorShift_ != nullptr) {
    deviceCollectorShift_->gatherTo(bytes + shiftOffset_, runtime.stream());
  }
  return staging;
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::sample(const Sampling& sampling,
                                      double expansionPoint,
                                      double timeStepWidth,
                                      Executor executor,
                                      parallel::runtime::StreamRuntime& runtime) {
  if (!sampling.due) {
    return;
  }
  const double time = sampling.time;

  if (executor == Executor::Device && hostQueue_ != nullptr) {
    // the host actor takes the samples from a buffer of their own, once the device is done
    const auto staging = gatherForHost(runtime, nullptr);
    hostQueue_->post(
        runtime, staging, [this, sampling, expansionPoint, timeStepWidth](const void* data) {
          sampleAll(sampling, expansionPoint, timeStepWidth, Executor::Device, data);
        });
    return;
  }

  // copy dofs from the device to the host.
  if (executor == Executor::Device) {
    // we need to sync with the new data copy (the rest can continue to run asynchronously)
    if (extraRuntime_.has_value()) {
      runtime.eventSync(extraRuntime_->eventRecord());
    }
    gatherDofs(runtime);
  }

  const std::size_t cellCount = receiverCells_.size();
  const auto receiverHandler =
      [this, timeStepWidth, time, expansionPoint, executor](std::size_t cell) {
        sampleReceiver(cell, time, expansionPoint, timeStepWidth, executor);
      };

  if (executor == Executor::Host) {
    // A cluster that runs on the host goes on to integrate right after this and overwrites the
    // DOFs the sampling reads, so it samples right here. (On CUDA and SYCL, enqueueLoop would
    // leave the sampling to a host function on a stream.)
    static const auto TraceName = monitoring::Trace::name("receivers");
    const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
    parallel::runtime::HostRuntime::forEach(cellCount, receiverHandler);
  } else {
    auto& callRuntime = extraRuntime_.has_value() ? extraRuntime_.value() : runtime;
    static const auto TraceName = monitoring::Trace::name("receivers");
    const parallel::runtime::HostRuntime::LoopName loopName(TraceName);
    callRuntime.enqueueLoop(cellCount, receiverHandler);
  }

  countSamples(sampling.steps);
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::sampleAtRunTime([[maybe_unused]] const double* deviceClock,
                                               double hostTime,
                                               double timeStepWidth,
                                               Executor executor,
                                               parallel::runtime::StreamRuntime& runtime) {
  if (receivers_.empty()) {
    return;
  }

  // the samples of the step that starts at `expansionPoint`, decided only now
  const auto sampleStep = [this, timeStepWidth, executor](double expansionPoint,
                                                          const void* gathered) {
    const auto sampling = planSampling(nextSampleTime_, expansionPoint, timeStepWidth);
    nextSampleTime_ = sampling.nextTime;
    if (sampling.due) {
      sampleAll(sampling, expansionPoint, timeStepWidth, executor, gathered);
    }
  };

  if (executor == Executor::Host) {
    // A cluster that runs on the host goes on to integrate right after this and overwrites the
    // DOFs the sampling reads, so it samples right here, like sample() does.
    *stepStart_ = hostTime;
    sampleStep(hostTime, nullptr);
    return;
  }

  if (hostQueue_ != nullptr) {
    // the host actor takes the samples from a buffer of their own, which starts with the time;
    // in a recording, after each replay
    const auto staging = gatherForHost(runtime, deviceClock);
    hostQueue_->post(runtime, staging, [sampleStep](const void* data) {
      sampleStep(*static_cast<const double*>(data), data);
    });
    return;
  }

#ifdef ACL_DEVICE
  // wait until the samples of the last step have been taken
  if (extraRuntime_.has_value()) {
    runtime.eventSync(extraRuntime_->eventRecord());
  }
  // by a kernel, as the copy engines may be busy with a large copy of another stream
  kernels::device::aux::hostcopy::copyToHost(
      stepStartOnDevice_, deviceClock, sizeof(double), runtime.stream());
  gatherDofs(runtime);
#endif

  auto& callRuntime = extraRuntime_.has_value() ? extraRuntime_.value() : runtime;
  callRuntime.enqueueHost([this, sampleStep] { sampleStep(*stepStart_, nullptr); });
}

parallel::runtime::StreamRuntime* ReceiverCluster::sampleRuntime() {
  return extraRuntime_.has_value() ? &extraRuntime_.value() : nullptr;
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::gatherDofs(parallel::runtime::StreamRuntime& runtime) {
  // in the order of the stream of the cluster, which goes on with the DOFs; the samples get taken
  // from the copies, on a stream of their own
  deviceCollector_->gatherToHost(runtime.stream());
  if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
    deviceCollectorAne_->gatherToHost(runtime.stream());
  }
  if (deviceCollectorShift_ != nullptr) {
    deviceCollectorShift_->gatherToHost(runtime.stream());
  }
  if (extraRuntime_.has_value()) {
    extraRuntime_->eventSync(runtime.eventRecord());
  }
}

template <typename Cfg>
void ReceiverClusterImpl<Cfg>::allocateData() {
#ifdef ACL_DEVICE
  if (stepStart_ == &stepStartHost_) {
    stepStart_ = static_cast<double*>(
        ::device::DeviceInstance::instance().api().allocPinnedMem(sizeof(double)));
    stepStartOnDevice_ =
        static_cast<double*>(::device::DeviceInstance::instance().api().devicePointer(stepStart_));
  }
#endif

  // Visit the cells in storage order, so that both the host loop and the device gather read the
  // DOFs sequentially instead of in the order the receivers happened to appear in the parameter
  // file. This is only safe because a receiver does not refer back to its cell.
  std::vector<std::size_t> order(receiverCells_.size());
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [this](std::size_t a, std::size_t b) {
    return receiverCells_[a].ltsPosition < receiverCells_[b].ltsPosition;
  });

  std::vector<ReceiverCell<Cfg>> sorted;
  sorted.reserve(receiverCells_.size());
  for (const auto cellId : order) {
    sorted.push_back(receiverCells_[cellId]);
  }
  receiverCells_ = std::move(sorted);

  if constexpr (isDeviceOn()) {
    // one entry per cell and copy; the gather index is the cell index times the copy count plus
    // the copy (for the shifts of the predictions, see ShiftSource)
    std::vector<real*> dofs;
    dofs.reserve(receiverCells_.size() * copyCount_);
    for (auto& receiverCell : receiverCells_) {
      for (auto& data : receiverCell.dataDevice) {
        dofs.push_back(data.template get<LTS::Dofs>());
      }
    }

    const bool hostAccessible = useUSM() && !extraRuntime_.has_value();
    deviceCollector_ = std::make_unique<seissol::parallel::DataCollector<real>>(
        dofs, tensor::Q<Cfg>::size(), hostAccessible);

    if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
      std::vector<real*> dofsAne;
      dofsAne.reserve(receiverCells_.size() * copyCount_);
      for (auto& receiverCell : receiverCells_) {
        for (auto& data : receiverCell.dataDevice) {
          dofsAne.push_back(data.template get<LTS::DofsAne>());
        }
      }
      deviceCollectorAne_ = std::make_unique<seissol::parallel::DataCollector<real>>(
          dofsAne, kernels::size<tensor::Qane<Cfg>>(), hostAccessible);
    }

    std::vector<real*> shiftUnknowns;
    for (auto& receiverCell : receiverCells_) {
      for (auto& source : receiverCell.shiftSources) {
        source.gatherIndex = shiftUnknowns.size();
        shiftUnknowns.push_back(source.unknownsDevice);
      }
    }
    if (!shiftUnknowns.empty()) {
      deviceCollectorShift_ = std::make_unique<seissol::parallel::DataCollector<real>>(
          shiftUnknowns, predictionShift_->unknownCount(configIdOf<Cfg>()), hostAccessible);
    }

    if (useHostActor(run_.env()) && !receiverCells_.empty()) {
      // the start of the step, then the DOFs, aligned for the kernels that read them
      const auto aligned = [](std::size_t bytes) {
        return (bytes + Alignment - 1) / Alignment * Alignment;
      };
      dofsOffset_ = aligned(sizeof(double));
      dofsAneOffset_ = aligned(dofsOffset_ + deviceCollector_->gatheredBytes());
      shiftOffset_ = dofsAneOffset_;
      if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
        shiftOffset_ = aligned(dofsAneOffset_ + deviceCollectorAne_->gatheredBytes());
      }
      const auto shiftBytes =
          deviceCollectorShift_ == nullptr ? 0 : deviceCollectorShift_->gatheredBytes();
      const auto bytes = shiftOffset_ + shiftBytes;
      hostQueue_ = std::make_unique<parallel::runtime::HostActor::Queue>(run_.hostActor(), bytes);
      // nothing runs on it then
      extraRuntime_.reset();
    }
  }

  meshToReceiverCell_ = {};
}
template <typename Cfg>
void ReceiverClusterImpl<Cfg>::freeData() {
  // a handler still running would read the collector, the step start, and write the outputs
  waitForSamples();
  hostQueue_.reset();
  deviceCollector_.reset(nullptr);
  deviceCollectorAne_.reset(nullptr);
  deviceCollectorShift_.reset(nullptr);
  extraRuntime_.reset();
#ifdef ACL_DEVICE
  if (stepStart_ != &stepStartHost_) {
    ::device::DeviceInstance::instance().api().freePinnedMem(stepStart_);
    stepStart_ = &stepStartHost_;
    stepStartOnDevice_ = nullptr;
  }
#endif
}

void ReceiverCluster::waitForSamples() {
  // On CUDA and SYCL, sample() and sampleAtRunTime() leave the sampling of a device cluster to a
  // host function on a stream, which appends to the output of the receivers once the gathered DOFs
  // are there. Nothing in the time stepping waits for the one enqueued last before a
  // synchronization point, so whoever reads the output has to. Likewise for the host actor.
  if (hostQueue_ != nullptr) {
    hostQueue_->drain();
  }
  if (extraRuntime_.has_value()) {
    extraRuntime_->wait();
  }
}

template <typename Cfg>
size_t ReceiverClusterImpl<Cfg>::ncols() const {
  size_t ncols = quantities_.size();
  for (const auto& derived : derivedQuantities_) {
    ncols += derived->quantities().size();
  }
  ncols *= simulationCount_;
  return 1 + ncols;
}

template <typename Cfg>
std::size_t ReceiverClusterImpl<Cfg>::simulationCount() const {
  return simulationCount_;
}

template <typename Cfg>
std::vector<std::string> ReceiverClusterImpl<Cfg>::quantityNames() const {
  std::vector<std::string> names;
  names.reserve(quantities_.size());
  for (const auto quantity : quantities_) {
    names.emplace_back(seissol::model::MaterialOf<Cfg>::Quantities[quantity]);
  }
  for (const auto& derived : derivedQuantities_) {
    auto derivedNames = derived->quantities();
    names.insert(names.end(), derivedNames.begin(), derivedNames.end());
  }
  return names;
}

// The derived quantities differentiate the particle velocity. Where it sits among the quantities
// depends on the material: behind the six stresses for the solids (the solid velocity, for
// poroelastic ones), right behind the pressure for the (visco)acoustic ones.
template <typename Cfg>
VelocityGradient velocityGradient(
    const typename seissol::init::QDerivativeAtPoint<Cfg>::view::type& qDerivativeAtPoint,
    std::size_t sim) {
  static_assert(seissol::model::MaterialOf<Cfg>::VelocityOffset + Cell::Dim <=
                    tensor::QDerivativeAtPoint<Cfg>::Shape[seissol::multisim::BasisDim<Cfg>],
                "The velocity has to lie within the point derivatives.");
  VelocityGradient gradient{};
  for (std::size_t i = 0; i < Cell::Dim; ++i) {
    for (std::size_t j = 0; j < Cell::Dim; ++j) {
      gradient[i][j] = seissol::multisim::multisimWrap<Cfg>(
          qDerivativeAtPoint, sim, seissol::model::MaterialOf<Cfg>::VelocityOffset + i, j);
    }
  }
  return gradient;
}

std::vector<std::string> ReceiverRotation::quantities() const { return {"rot1", "rot2", "rot3"}; }
void ReceiverRotation::compute(std::vector<double>& output,
                               const VelocityGradient& gradient) const {
  output.push_back(gradient[2][1] - gradient[1][2]);
  output.push_back(gradient[0][2] - gradient[2][0]);
  output.push_back(gradient[1][0] - gradient[0][1]);
}

std::vector<std::string> ReceiverStrain::quantities() const {
  return {"epsxx", "epsxy", "epsxz", "epsyy", "epsyz", "epszz"};
}
void ReceiverStrain::compute(std::vector<double>& output, const VelocityGradient& gradient) const {
  // actually 9 quantities; 3 removed due to symmetry
  output.push_back(gradient[0][0]);
  output.push_back((gradient[0][1] + gradient[1][0]) / 2);
  output.push_back((gradient[0][2] + gradient[2][0]) / 2);
  output.push_back(gradient[1][1]);
  output.push_back((gradient[1][2] + gradient[2][1]) / 2);
  output.push_back(gradient[2][2]);
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template struct ReceiverBasis<Cfg>;                                                              \
  template struct ReceiverCell<Cfg>;                                                               \
  template class ReceiverClusterImpl<Cfg>;                                                         \
  template VelocityGradient velocityGradient<Cfg>(                                                 \
      const typename seissol::init::QDerivativeAtPoint<Cfg>::view::type& qDerivativeAtPoint,       \
      std::size_t sim);
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
