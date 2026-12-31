// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Alignment.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Instrumentation.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/MemoryAllocator.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Numerical/Quadrature.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Compute/ClusterClock.h"
#include "Features/DynamicRupture/Solver/DynamicRupture.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/TractionTraces.h"
#include "Features/Plasticity/Solver/Plasticity.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "GeneratedCode/tensor.h"
#include "Simulation/Bench/LoopBench.h"
#include "Simulation/Bench/Proxy.h"
#include "Simulation/Bench/SyntheticData.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/TimeCommon.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <stdexcept>

#ifdef ACL_DEVICE
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Batch/DeviceGraph.h"
#endif

namespace seissol::proxy {

namespace {

/**
 * The kernels of a time step in the configuration `Cfg`, each over all cells or faces of
 * SyntheticData on its own, as the proxy ran them before it ran the clusters: without what the
 * clusters do around them (the displacements, the receivers, the buffers of LTS, the friction law
 * after the space-time interpolation, ...).
 */
template <typename Cfg>
class KernelBench : public LoopBench {
  public:
  using real = Real<Cfg>;

  explicit KernelBench(const BenchSetup& setup);
  // (the device may still work on the data)
  ~KernelBench() override {
    runtime_.wait();
    clock_.dispose();
  }

  KernelBench(const KernelBench&) = delete;
  KernelBench(KernelBench&&) = delete;
  auto operator=(const KernelBench&) = delete;
  auto operator=(KernelBench&&) = delete;

  void run(Kernel kernel) override;
  void wait() override { runtime_.wait(); }
  [[nodiscard]] auto estimate(Kernel kernel) const -> PerformanceEstimate override;

  private:
  void runAder();
  void runLocalWOAder();
  void runLocal();
  void runNeighbor();
  void runGodunovDR();
  void runPlasticity();
  void runFrictionLaw();

  void runAderDevice();
  void runLocalWOAderDevice();
  void runLocalDevice();
  void runNeighborDevice();
  void runGodunovDRDevice();
  void runPlasticityDevice();

  void computeEstimates();

  bool onDevice_;
  SyntheticData<Cfg> data_;

  kernels::Spacetime<Cfg> spacetimeKernel_;
  kernels::Time<Cfg> timeKernel_;
  kernels::Local<Cfg> localKernel_;
  kernels::Neighbor<Cfg> neighborKernel_;
  kernels::DynamicRupture<Cfg> dynRupKernel_;

  parallel::runtime::StreamRuntime runtime_;
  //! for each cell, the steps in which the device checked its nodes for yielding, and behind them,
  //! those in which it yielded
  memory::MemkindArray<std::int32_t> plasticSteps_;
  //! the friction law on the host and on the device, which reads the time from the clock there
  std::unique_ptr<dr::friction_law::FrictionSolverImpl<Cfg>> frictionSolver_;
  std::unique_ptr<dr::friction_law::FrictionSolverImpl<Cfg>> frictionSolverDevice_;
  solver::ClusterClock clock_;

  PerformanceEstimate aderEstimate_{};
  PerformanceEstimate localWOAderEstimate_{};
  PerformanceEstimate neighborEstimate_{};
  PerformanceEstimate godunovEstimate_{};
  PerformanceEstimate plasticityEstimate_{};
};

template <typename Cfg>
KernelBench<Cfg>::KernelBench(const BenchSetup& setup)
    : onDevice_(setup.executor == Executor::Device), data_(setup),
      plasticSteps_(2 * setup.cells,
                    isDeviceOn() ? memory::Memkind::DeviceGlobalMemory
                                 : memory::Memkind::Standard) {
  const auto globalData = data_.globalData().template get<Cfg>();
  spacetimeKernel_.setGlobalData(globalData);
  timeKernel_.setGlobalData(globalData);
  localKernel_.setGlobalData(globalData);
  neighborKernel_.setGlobalData(globalData);
  dynRupKernel_.setGlobalData(globalData);
  computeEstimates();

  if (data_.hasFaces()) {
    frictionSolver_ = dr::friction_law::makeFrictionSolver<Cfg>(data_.frictionLaw());
    frictionSolver_->allocateAuxiliaryMemory(globalData.onHost);
    frictionSolver_->setupLayer(data_.faces(), runtime_);
    if constexpr (isDeviceOn()) {
      clock_.set(0, runtime_);
      frictionSolverDevice_ = dr::friction_law::makeFrictionSolver<Cfg>(data_.frictionLawDevice());
      frictionSolverDevice_->allocateAuxiliaryMemory(globalData.onDevice);
      frictionSolverDevice_->setClock(clock_.device());
      frictionSolverDevice_->setupLayer(data_.faces(), runtime_);
    }
    runtime_.wait();
  }
}

template <typename Cfg>
void KernelBench<Cfg>::computeEstimates() {
  const LTS::Layer& layer = data_.cells();
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const auto* drMapping = layer.var<LTS::DRMapping>(Cfg());
  for (std::size_t cell = 0; cell < layer.size(); ++cell) {
    aderEstimate_ += spacetimeKernel_.metrics();
    localWOAderEstimate_ += localKernel_.metrics(cellInformation[cell].faceTypes);
    const auto [cellRegular, cellDR] =
        neighborKernel_.metrics(cellInformation[cell], drMapping[cell]);
    neighborEstimate_ += cellRegular + cellDR;
    if (cellInformation[cell].weightAdjusted) {
      neighborEstimate_ += neighborKernel_.weightAdjustMetrics();
    }
  }

  if (data_.hasFaces()) {
    const DynamicRupture::Layer& faces = data_.faces();
    godunovEstimate_ += (dynRupKernel_.metrics() + kernels::tractionTraceMetrics<Cfg>()) *
                        static_cast<std::uint64_t>(faces.size());
  }

  if (data_.plasticity() != CellPlasticity::None) {
    const auto estimate =
        kernels::Plasticity<Cfg>::metrics(onDevice_ ? Executor::Device : Executor::Host);
    plasticityEstimate_ = estimate.cell * layer.size();
    if (data_.plasticity() == CellPlasticity::Yield) {
      plasticityEstimate_ += (estimate.check + estimate.yield) * layer.size();
    }
  }
}

template <typename Cfg>
void KernelBench<Cfg>::run(Kernel kernel) {
  switch (kernel) {
  case Kernel::Ader:
    onDevice_ ? runAderDevice() : runAder();
    break;
  case Kernel::LocalWOAder:
    onDevice_ ? runLocalWOAderDevice() : runLocalWOAder();
    break;
  case Kernel::Local:
    onDevice_ ? runLocalDevice() : runLocal();
    break;
  case Kernel::Neighbor:
  case Kernel::NeighborDR:
    onDevice_ ? runNeighborDevice() : runNeighbor();
    break;
  case Kernel::GodunovDR:
    if (!data_.hasFaces()) {
      throw std::invalid_argument("The loops of the faces of dynamic rupture need the faces.");
    }
    onDevice_ ? runGodunovDRDevice() : runGodunovDR();
    break;
  case Kernel::Plasticity:
  case Kernel::PlasticityYield:
    onDevice_ ? runPlasticityDevice() : runPlasticity();
    break;
  case Kernel::FrictionLaw:
    if (!data_.hasFaces()) {
      throw std::invalid_argument("The loops of the faces of dynamic rupture need the faces.");
    }
    runFrictionLaw();
    break;
  case Kernel::All:
    run(Kernel::Local);
    run(Kernel::Neighbor);
    break;
  case Kernel::AllDR:
    run(Kernel::Local);
    run(Kernel::GodunovDR);
    run(Kernel::NeighborDR);
    break;
  }
}

template <typename Cfg>
auto KernelBench<Cfg>::estimate(Kernel kernel) const -> PerformanceEstimate {
  switch (kernel) {
  case Kernel::Ader:
    return aderEstimate_;
  case Kernel::LocalWOAder:
    return localWOAderEstimate_;
  case Kernel::Local:
    return aderEstimate_ + localWOAderEstimate_;
  case Kernel::Neighbor:
  case Kernel::NeighborDR:
    return neighborEstimate_;
  case Kernel::GodunovDR:
    return godunovEstimate_;
  case Kernel::Plasticity:
  case Kernel::PlasticityYield:
    return plasticityEstimate_;
  case Kernel::FrictionLaw:
    // (the friction laws count no FLOPs)
    return {};
  case Kernel::All:
    return estimate(Kernel::Local) + estimate(Kernel::Neighbor);
  case Kernel::AllDR:
    return estimate(Kernel::Local) + estimate(Kernel::GodunovDR) + estimate(Kernel::NeighborDR);
  }
  return {};
}

template <typename Cfg>
void KernelBench<Cfg>::runAder() {
  LTS::Layer& layer = data_.cells();

  const auto integrationCoeffs = kernels::timeBasis<Cfg>().step(Timestep);

#pragma omp parallel
  {
    LIKWID_MARKER_START("ader");
    kernels::LocalTmp<Cfg> tmp(GravitationalAcceleration);
    // the time integral of a cell, which the solver keeps for the cell at hand only
    alignas(Alignment) real integrationBuffer[kernels::SolverOf<Cfg>::IntegralsSize];

#pragma omp for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); cell++) {
      auto local = layer.cellRef<Cfg>(cell);
      spacetimeKernel_.computeAder(integrationCoeffs,
                                   Timestep,
                                   local,
                                   tmp,
                                   integrationBuffer,
                                   nullptr,
                                   /*updateDisplacement=*/false);
    }
    LIKWID_MARKER_STOP("ader");
  }
}

template <typename Cfg>
void KernelBench<Cfg>::runLocalWOAder() {
  LTS::Layer& layer = data_.cells();

#pragma omp parallel
  {
    LIKWID_MARKER_START("localwoader");
    kernels::LocalTmp<Cfg> tmp(GravitationalAcceleration);
    // a time integral of a cell, as the predictor leaves it for the cell at hand
    alignas(Alignment) real integrationBuffer[kernels::SolverOf<Cfg>::IntegralsSize]{};

#pragma omp for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); cell++) {
      auto local = layer.cellRef<Cfg>(cell);
      localKernel_.computeIntegral(integrationBuffer, local, tmp, 0, 0);
    }
    LIKWID_MARKER_STOP("localwoader");
  }
}

template <typename Cfg>
void KernelBench<Cfg>::runLocal() {
  LTS::Layer& layer = data_.cells();

  const auto integrationCoeffs = kernels::timeBasis<Cfg>().step(Timestep);

#pragma omp parallel
  {
    LIKWID_MARKER_START("local");
    kernels::LocalTmp<Cfg> tmp(GravitationalAcceleration);
    // the time integral of a cell, which the solver keeps for the cell at hand only
    alignas(Alignment) real integrationBuffer[kernels::SolverOf<Cfg>::IntegralsSize];

#pragma omp for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); cell++) {
      auto local = layer.cellRef<Cfg>(cell);
      spacetimeKernel_.computeAder(integrationCoeffs,
                                   Timestep,
                                   local,
                                   tmp,
                                   integrationBuffer,
                                   nullptr,
                                   /*updateDisplacement=*/false);
      localKernel_.computeIntegral(integrationBuffer, local, tmp, 0, 0);
    }
    LIKWID_MARKER_STOP("local");
  }
}

template <typename Cfg>
void KernelBench<Cfg>::runNeighbor() {
  LTS::Layer& layer = data_.cells();
  const auto* faceNeighbors = layer.var<LTS::FaceNeighbors>();
  const auto* cellInformation = layer.var<LTS::CellInformation>();
  const real* zeroTrace = layer.var<LTS::ZeroFaceTrace>(Cfg());

  const auto timeCoeffs = kernels::timeBasis<Cfg>().integrate(0, Timestep, Timestep);

  // the faces are regular, GTS, or all on the fault
#pragma omp parallel
  {
    LIKWID_MARKER_START("neighboring");
    std::array<const real*, Cell::NumFaces> neighborTraces{};

    // scratch for the neighbors whose traces are evaluated here, written before it is read; each
    // trace starts on a vector
    constexpr auto TraceStride =
        kernels::getNumberOfAlignedReals<real>(kernels::SolverOf<Cfg>::FaceTraceSize);
    alignas(Alignment) real traceBuffer[Cell::NumFaces][TraceStride];
    std::array<real*, Cell::NumFaces> traceBuffers{};
    for (std::size_t i = 0; i < Cell::NumFaces; ++i) {
      traceBuffers[i] = traceBuffer[i];
    }

#pragma omp for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); cell++) {
      auto local = layer.cellRef<Cfg>(cell);

      kernels::TimeCommon<Cfg>::computeNeighborTraces(timeKernel_,
                                                      cellInformation[cell],
                                                      timeCoeffs,
                                                      0,
                                                      faceNeighbors[cell],
                                                      local.template get<LTS::DRMapping>(),
                                                      zeroTrace,
                                                      traceBuffers,
                                                      neighborTraces);

      neighborKernel_.computeNeighborsIntegral(local, neighborTraces, nullptr);
    }
    LIKWID_MARKER_STOP("neighboring");
  }
}

template <typename Cfg>
void KernelBench<Cfg>::runGodunovDR() {
  DynamicRupture::Layer& faces = data_.faces();
  const auto* godunovData = faces.var<DynamicRupture::GodunovData>(Cfg());
  [[maybe_unused]] const auto* imposedTraction = faces.var<DynamicRupture::ImposedTraction>(Cfg());
  // (written only where the fault hands its cells the traction)
  // NOLINTNEXTLINE(misc-const-correctness)
  [[maybe_unused]] auto* tractionTraces = faces.var<DynamicRupture::TractionTraces>(Cfg());
  void* const* timeDerivativePlus = faces.var<DynamicRupture::TimeDerivativePlus>();
  void* const* timeDerivativeMinus = faces.var<DynamicRupture::TimeDerivativeMinus>();
  const auto [timePoints, timeWeights] =
      quadrature::shiftedGaussLegendre(Cfg::ConvergenceOrder, 0, Timestep);
  const auto coeffsCollocate = kernels::timeBasis<Cfg>().collocate(timePoints, Timestep);

#pragma omp parallel
  {
    // the interpolation of a face, which nothing reads here: one copy per thread
    alignas(Alignment) DynamicRupture::FaultLoadArray<Cfg> faultLoad;
    alignas(Alignment) DynamicRupture::QInterpolatedTimeArray<Cfg> qInterpolatedPlus;
    alignas(Alignment) DynamicRupture::QInterpolatedTimeArray<Cfg> qInterpolatedMinus;

#pragma omp for schedule(static)
    for (std::size_t face = 0; face < faces.size(); ++face) {
      dynRupKernel_.spaceTimeInterpolation(&godunovData[face],
                                           static_cast<const real*>(timeDerivativePlus[face]),
                                           static_cast<const real*>(timeDerivativeMinus[face]),
                                           faultLoad,
                                           qInterpolatedPlus,
                                           qInterpolatedMinus,
                                           coeffsCollocate);
      // and what the cells take of the traction that the friction law would impose
      if constexpr (FaultHandsTraction<Cfg>) {
        kernels::writeTractionTraces<Cfg>(
            godunovData[face], imposedTraction[face], tractionTraces[face]);
      }
    }
  }
}

template <typename Cfg>
void KernelBench<Cfg>::runPlasticity() {
  LTS::Layer& layer = data_.cells();
  const auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg());
  auto* pstrain = layer.var<LTSPlasticity::PStrain>(Cfg());
  real(*dofs)[tensor::Q<Cfg>::size()] = layer.var<LTS::Dofs>(Cfg());
  auto* memory = layer.var<LTS::DofsAne>(Cfg());
  const auto* global = &data_.globalData().template onHost<Cfg>();
  const auto oneMinusIntegratingFactor =
      static_cast<real>(kernels::Plasticity<Cfg>::computeRelaxTime(RelaxationTime, Timestep));

#pragma omp parallel
  {
    LIKWID_MARKER_START("plasticity");
#pragma omp for schedule(static)
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      kernels::Plasticity<Cfg>::computePlasticity(oneMinusIntegratingFactor,
                                                  global,
                                                  &plasticity[cell],
                                                  dofs[cell],
                                                  memory == nullptr ? nullptr : memory[cell],
                                                  pstrain[cell]);
    }
    LIKWID_MARKER_STOP("plasticity");
  }
}

template <typename Cfg>
void KernelBench<Cfg>::runFrictionLaw() {
  const auto [timePoints, timeWeights] =
      quadrature::shiftedGaussLegendre(Cfg::ConvergenceOrder, 0, Timestep);
  const auto frictionTime = dr::friction_law::FrictionSolver::computeDeltaT<Cfg>(timePoints);
  auto& solver = onDevice_ ? *frictionSolverDevice_ : *frictionSolver_;
  solver.evaluate(0, frictionTime, timeWeights.data(), runtime_);
}

// On the device, every kernel records a graph of its own: the graphs of a layer are kept by their
// keys, which therefore differ from kernel to kernel here.

template <typename Cfg>
void KernelBench<Cfg>::runAderDevice() {
#ifdef ACL_DEVICE
  LTS::Layer& layer = data_.cells();
  auto& dataTable = layer.getConditionalTable();
  kernels::LocalTmp<Cfg> tmp(GravitationalAcceleration);
  const auto integrationCoeffs = kernels::timeBasis<Cfg>().step(Timestep);

  const auto key = initializer::GraphKey(ComputeGraphType::AccumulatedVelocities, Timestep, false);
  runtime_.runGraph(key, layer, [&](auto& runtime) {
    spacetimeKernel_.computeBatchedAder(
        integrationCoeffs, Timestep, layer, tmp, dataTable, {}, false, runtime);
  });
#endif
}

template <typename Cfg>
void KernelBench<Cfg>::runLocalWOAderDevice() {
#ifdef ACL_DEVICE
  LTS::Layer& layer = data_.cells();
  auto& dataTable = layer.getConditionalTable();

  const auto key = initializer::GraphKey(ComputeGraphType::StreamedVelocities, Timestep, false);
  runtime_.runGraph(key, layer, [&](auto& runtime) {
    localKernel_.computeBatchedIntegral(dataTable, Timestep, true, {}, runtime);
  });
#endif
}

template <typename Cfg>
void KernelBench<Cfg>::runLocalDevice() {
#ifdef ACL_DEVICE
  LTS::Layer& layer = data_.cells();
  auto& dataTable = layer.getConditionalTable();
  kernels::LocalTmp<Cfg> tmp(GravitationalAcceleration);
  const auto integrationCoeffs = kernels::timeBasis<Cfg>().step(Timestep);

  const auto key = initializer::GraphKey(ComputeGraphType::AccumulatedVelocities, Timestep, true);
  runtime_.runGraph(key, layer, [&](auto& runtime) {
    spacetimeKernel_.computeBatchedAder(
        integrationCoeffs, Timestep, layer, tmp, dataTable, {}, false, runtime);
    localKernel_.computeBatchedIntegral(dataTable, Timestep, true, {}, runtime);
  });
#endif
}

template <typename Cfg>
void KernelBench<Cfg>::runNeighborDevice() {
#ifdef ACL_DEVICE
  LTS::Layer& layer = data_.cells();
  auto& dataTable = layer.getConditionalTable();
  const auto timeCoeffs = kernels::timeBasis<Cfg>().integrate(0, Timestep, Timestep);

  kernels::TimeCommon<Cfg>::computeBatchedNeighborTraces(
      timeKernel_, timeCoeffs, dataTable, runtime_.stream());

  const auto key = initializer::GraphKey(ComputeGraphType::NeighborIntegral);
  runtime_.runGraph(key, layer, [&](auto& runtime) {
    neighborKernel_.computeBatchedNeighborsIntegral(dataTable, 0, runtime);
  });
#endif
}

template <typename Cfg>
void KernelBench<Cfg>::runGodunovDRDevice() {
#ifdef ACL_DEVICE
  DynamicRupture::Layer& faces = data_.faces();
  auto& dataTable = faces.getConditionalTable();
  const auto [timePoints, timeWeights] =
      quadrature::shiftedGaussLegendre(Cfg::ConvergenceOrder, 0, Timestep);
  const auto coeffsCollocate = kernels::timeBasis<Cfg>().collocate(timePoints, Timestep);

  const auto key = initializer::GraphKey(ComputeGraphType::DynamicRuptureInterface, 0.0);
  runtime_.runGraph(key, faces, [&](auto& runtime) {
    dynRupKernel_.batchedSpaceTimeInterpolation(dataTable, coeffsCollocate, runtime);
    kernels::writeTractionTraces<Cfg>(
        data_.globalData().template onDevice<Cfg>(), dataTable, runtime);
  });
#endif
}

template <typename Cfg>
void KernelBench<Cfg>::runPlasticityDevice() {
#ifdef ACL_DEVICE
  LTS::Layer& layer = data_.cells();
  const auto* global = &data_.globalData().template onDevice<Cfg>();

  const auto key = initializer::GraphKey(ComputeGraphType::Plasticity, Timestep);
  runtime_.runGraph(key, layer, [&](auto& runtime) {
    kernels::Plasticity<Cfg>::computePlasticityBatched(
        Timestep, RelaxationTime, global, layer, plasticSteps_.data(), runtime);
  });
#endif
}

} // namespace

auto makeKernelBench(const BenchSetup& setup) -> std::unique_ptr<LoopBench> {
  return dispatchConfig(setup.config, [&](auto cfg) -> std::unique_ptr<LoopBench> {
    using Cfg = decltype(cfg);
    return std::make_unique<KernelBench<Cfg>>(setup);
  });
}

} // namespace seissol::proxy
