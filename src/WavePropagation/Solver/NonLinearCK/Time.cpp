// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Solver/NonLinearCK/Time.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/Operands.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Interface.h"
#include "WavePropagation/Solver/NonLinearCK/Data.h"
#include "WavePropagation/Solver/NonLinearCK/Solver.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"
#include "WavePropagation/Solver/Storage.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utils/logger.h>
#include <yateto.h>
#include <yateto/InitTools.h>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/FaceTraces.h"
#endif

namespace seissol::kernels::solver::nonlinearck {

namespace {
/// Below this, the second strain invariant is taken for zero. It guards a square root and a
/// division, so it is tied to the working precision and not to the material: the square of the
/// machine epsilon is far below any strain a simulation resolves and far above where a reciprocal
/// stops being finite.
template <typename RealT>
constexpr RealT invariantFloor() {
  return std::numeric_limits<RealT>::epsilon() * std::numeric_limits<RealT>::epsilon();
}

/// How many time nodes the step kernel was generated for. Its table of evaluation coefficients is
/// indexed (node, coefficient), so the stride from one coefficient to the next is the number of
/// nodes.
template <typename Cfg>
constexpr std::size_t stepNodes() {
  return tensor::evaluate<Cfg>::index(0, 1);
}

/// What the kernels of a step take that is the same for all cells. Where they sample is a question
/// about the step rather than about a cell, so the rule comes with the step (CompoundStep): the
/// nodes, their weights, and the coefficients that evaluate the expansions at each of them. How far
/// the internal variables have traveled by each node follows from where the nodes are, which the
/// kernel knows; how wide the step those nodes span is, it does not.
template <typename Cfg>
struct StepScalars {
  const StepCoefficients<Cfg>& coeffs;
  double timeStepWidth;

  template <template <typename> class TensorT>
  using Is = kernels::OperandOf<Cfg, TensorT>;

  [[nodiscard]] auto at(Is<tensor::invariantFloor> /*operand*/) const {
    return invariantFloor<Real<Cfg>>();
  }
  [[nodiscard]] auto at(Is<tensor::power> /*operand*/, std::size_t order) const {
    return coeffs.integral.state[order];
  }
  [[nodiscard]] auto
      at(Is<tensor::evaluate> /*operand*/, std::size_t node, std::size_t order) const {
    return coeffs.quadrature.coefficients[node].state[order];
  }
  [[nodiscard]] auto at(Is<tensor::weight> /*operand*/, std::size_t node) const {
    return coeffs.quadrature.weights[node];
  }
  [[nodiscard]] auto at(Is<tensor::stepWidth> /*operand*/) const { return timeStepWidth; }
};

/// Where the two expansions of a cell are in what it keeps of a step (its derivatives): the one of
/// the state, and behind it the one of what the cell carries beyond its state. Both are what a
/// neighbour on a coarser cluster reads, through the traces of computeFaceDerivatives.
template <typename Cfg>
struct ExpansionLayout {
  static constexpr std::size_t offsetOf(kernels::OperandOf<Cfg, tensor::dQ> /*operand*/,
                                        std::size_t order) {
    return yateto::computeFamilySize<tensor::dQ<Cfg>>(1, order);
  }
  static constexpr std::size_t offsetOf(kernels::OperandOf<Cfg, tensor::transportDer> /*operand*/,
                                        std::size_t coefficient) {
    return yateto::computeFamilySize<tensor::dQ<Cfg>>() +
           yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, coefficient);
  }
};

} // namespace

template <typename Cfg>
void Spacetime<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  static_assert(stepNodes<Cfg>() == Cfg::ConvergenceOrder + 1,
                "The step samples with a rule that has the ends of the step among its nodes, which "
                "is one node more than the order. The generated kernel was built for a different "
                "number, and writing the rule into it would write past its tables.");
  transportPrototype_.bindGlobals(*global.onHost);
  derivativePrototype_.bindGlobals(*global.onHost);
  stepPrototype_.bindGlobals(*global.onHost);
  pointStepPrototype_.bindGlobals(*global.onHost);
  faceDerivativesPrototype_.bindGlobals(*global.onHost);

#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);
  deviceTransportPrototype_.bindGlobals(*global.onDevice);
  deviceDerivativePrototype_.bindGlobals(*global.onDevice);
  deviceStepPrototype_.bindGlobals(*global.onDevice);
  devicePointStepPrototype_.bindGlobals(*global.onDevice);
  deviceFaceDerivativesPrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Spacetime<Cfg>::computeAder(const StepCoefficients<Cfg>& coeffs,
                                 double timeStepWidth,
                                 LTS::Ref<Cfg>& data,
                                 LocalTmp<Cfg>& tmp,
                                 real* timeIntegrated,
                                 real* timeDerivatives,
                                 bool /*updateDisplacement*/) {
  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);
  assert(reinterpret_cast<uintptr_t>(timeIntegrated) % Vectorsize == 0);
  assert(timeDerivatives == nullptr ||
         reinterpret_cast<uintptr_t>(timeDerivatives) % Vectorsize == 0);
  assert(coeffs.quadrature.nodes.size() == stepNodes<Cfg>());

  alignas(PagesizeStack) real temporaryBuffer[Solver<Cfg>::DerivativesSize];
  auto* derivativesBuffer = (timeDerivatives != nullptr) ? timeDerivatives : temporaryBuffer;

  // The recursion reads the state where the cell keeps it, so the slot the expansion reserves for
  // its zeroth coefficient stays empty here. Whoever reads the expansion back reaches that slot
  // like any other -- so the state goes there, as the linear solver puts it there.
  real* dofs = data.template get<LTS::Dofs>();
  if (timeDerivatives != nullptr) {
    std::copy_n(dofs, tensor::dQ<Cfg>::size(0), derivativesBuffer);
  }

  const StepScalars<Cfg> scalars{coeffs, timeStepWidth};
  // Runs a kernel of the predictor, which takes of all this what it asks for.
  const auto run = [&](auto krnl, const auto&... further) {
    kernels::bindOperands<Cfg>(
        krnl,
        kernels::heldBy(data.template get<LTS::LocalIntegration>()),
        kernels::heldBy(scalars),
        kernels::operand<tensor::Q>(dofs),
        kernels::operand<tensor::I>(timeIntegrated),
        kernels::operand<tensor::transport>(tmp.transport),
        kernels::operand<tensor::sourceI>(tmp.sourceIntegral),
        // the state is the coefficient of the order zero
        kernels::operand<tensor::dQ>([&](std::size_t order) {
          return order == 0
                     ? dofs
                     : derivativesBuffer + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, order);
        }),
        kernels::laidOutAs<ExpansionLayout<Cfg>>(derivativesBuffer),
        further...);
    krnl.execute();
  };

  // What the recursion transports by, at the cell mean of this step, from the geometry the cell
  // keeps. (Where the material varies inside the cell, the recursion applies the tangent at the
  // points itself, and the operator is the one of the geometry and the density alone.)
  run(transportPrototype_);
  // The expansion of the state, and with it the columns of the transported tensor that the state
  // couples through. Where the cell may be curved, the operator is applied at the points, with the
  // metric there and the density of the cell (CurvedParameters); where the material varies inside
  // the cell, with the tangent at each point (NodalParameters).
  run(derivativePrototype_);
  // Everything nonlinear, in one kernel, with the rule the step samples with. It writes the
  // expansion of what the cell carries beyond its state, too. (There is a kernel for either rule
  // for what stops growing at the bound of the damage, see DamageStop. Where every node stops on
  // its own, the step also needs what the nodes hold beyond the polynomials.)
  if (data.template get<LTS::LocalIntegration>().specific.stopsAtPoints) {
    run(pointStepPrototype_,
        kernels::operand<tensor::internalDeviation>(data.template get<LTS::InternalDeviation>()),
        kernels::operand<tensor::deviationI>(tmp.deviationIntegral));
  } else {
    run(stepPrototype_);
  }
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedAder(
    SEISSOL_GPU_PARAM const StepCoefficients<Cfg>& coeffs,
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    SEISSOL_GPU_PARAM LocalTmp<Cfg>& tmp,
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM bool updateDisplacement,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
  if (!dataTable.contains(key)) {
    return;
  }
  assert(coeffs.quadrature.nodes.size() == stepNodes<Cfg>());
  auto& entry = dataTable[key];
  const StepScalars<Cfg> scalars{coeffs, timeStepWidth};
  // The kernels and their operands are those of the host; but the zeroth coefficient of the
  // expansion of the state is where the others are, and the recursion puts the state there, as the
  // one of the linear solver does on the device.
  const auto run = [&](auto krnl, const auto&... further) {
    kernels::bindOperandsBatched<Cfg>(
        krnl,
        entry,
        kernels::heldBy<LocalIntegrationData<Cfg>>(inner_keys::Wp::Id::LocalIntegrationData),
        kernels::heldBy(scalars),
        kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs),
        kernels::operand<tensor::I>(inner_keys::Wp::Id::Idofs),
        kernels::operand<tensor::transport>(inner_keys::Wp::Id::Transport),
        kernels::operand<tensor::sourceI>(inner_keys::Wp::Id::SourceIntegral),
        kernels::laidOutAs<ExpansionLayout<Cfg>>(inner_keys::Wp::Id::Derivatives),
        further...);
    kernels::runBatched<Cfg>(krnl, runtime);
  };
  run(deviceTransportPrototype_);
  run(deviceDerivativePrototype_);
  if (entry.get<real*>(inner_keys::Wp::Id::InternalDeviation) != nullptr) {
    run(devicePointStepPrototype_,
        kernels::operand<tensor::internalDeviation>(inner_keys::Wp::Id::InternalDeviation),
        kernels::operand<tensor::deviationI>(inner_keys::Wp::Id::DeviationIntegral));
  } else {
    run(deviceStepPrototype_);
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void Spacetime<Cfg>::computeFaceDerivatives(const real* timeDerivativesOrSTP,
                                            std::size_t face,
                                            real* faceDerivatives) {
  kernel::faceDerivatives<Cfg> krnl = faceDerivativesPrototype_;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::laidOutAs<ExpansionLayout<Cfg>>(timeDerivativesOrSTP),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives));
  krnl.execute(face);
}

template <typename Cfg>
void Spacetime<Cfg>::computeBatchedFaceDerivatives(
    SEISSOL_GPU_PARAM recording::ConditionalTable& dataTable,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  // a batch per face (kernels::FusesFaces)
  kernels::internal::runFaceBatches<Cfg>(
      deviceFaceDerivativesPrototype_,
      *KernelNames::FaceTrace,
      *ComputationKind::WithDerivatives,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        kernels::bindOperandsBatched<Cfg>(
            krnl,
            entry,
            kernels::laidOutAs<ExpansionLayout<Cfg>>(inner_keys::Wp::Id::Derivatives),
            kernels::operand<tensor::faceDerivatives>(inner_keys::Wp::Id::FaceBuffer));
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate Spacetime<Cfg>::faceDerivativesMetrics() const {
  // every face costs the same
  return PerformanceEstimate::fromKernel<kernel::faceDerivatives<Cfg>>(0);
}

template <typename Cfg>
PerformanceEstimate Spacetime<Cfg>::metrics() const {
  auto estimate = PerformanceEstimate::fromKernel<kernel::derivative<Cfg>>();
  // (of the cells that stop as a whole, the default)
  estimate += PerformanceEstimate::fromKernel<kernel::damageStep<Cfg>>();
  estimate += PerformanceEstimate::fromKernel<kernel::damageTransport<Cfg>>();

  std::uint64_t reals = 0;
  // the state in, the transported tensor and the source integral out
  reals += tensor::Q<Cfg>::size() + tensor::I<Cfg>::size() + tensor::sourceI<Cfg>::size();
  // the geometry of the cell, and the two expansions -- the state's from its first derivative on,
  // because its zeroth is the state and is counted above, and the one the cell carries beyond it,
  // which the step writes in full
  reals += yateto::computeFamilySize<tensor::star<Cfg>>();
  reals += yateto::computeFamilySize<tensor::dQ<Cfg>>(1);
  reals += yateto::computeFamilySize<tensor::transportDer<Cfg>>();

  estimate.bytes = reals * sizeof(real);
  return estimate;
}

template <typename Cfg>
void Time<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& /*global*/) {}

template <typename Cfg>
void Time<Cfg>::evaluate(const TimeCoefficients<Cfg>& coeffs,
                         const real* timeDerivatives,
                         real timeEvaluated[tensor::I<Cfg>::size()]) {
  assert((reinterpret_cast<uintptr_t>(timeDerivatives)) % Vectorsize == 0);
  assert((reinterpret_cast<uintptr_t>(timeEvaluated)) % Vectorsize == 0);

  // The columns the transported tensor shares with the state: the Taylor sum the linear solver
  // evaluates, over its own expansion and its own basis.
  const auto expansion = kernels::laidOutAs<ExpansionLayout<Cfg>>(timeDerivatives);
  kernel::derivativeTaylorExpansion<Cfg> krnl;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::I>(timeEvaluated),
                             expansion,
                             kernels::operand<tensor::power>(coeffs.state));
  krnl.execute();

  // And the columns that are not: out of the expansion projected for them, with the coefficients
  // of the basis it was projected into. Reconstructing them rather than rebuilding the stress is
  // the point -- the stress of a cell is a question about that cell's material.
  kernel::carriedTaylorExpansion<Cfg> carried;
  kernels::bindOperands<Cfg>(carried,
                             kernels::operand<tensor::I>(timeEvaluated),
                             expansion,
                             kernels::operand<tensor::extraPower>(coeffs.extra));
  carried.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                              const real* faceDerivatives,
                              real* faceTrace) {
  kernel::faceDerivativesAtTime<Cfg> krnl;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceNeighbor>(faceTrace),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives),
                             kernels::operand<tensor::power>(coeffs.state),
                             kernels::operand<tensor::extraPower>(coeffs.extra));
  krnl.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTraceBatched(
    SEISSOL_GPU_PARAM const TimeCoefficients<Cfg>& coeffs,
    SEISSOL_GPU_PARAM const real** faceDerivatives,
    SEISSOL_GPU_PARAM real** faceTraces,
    SEISSOL_GPU_PARAM std::size_t numElements,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_faceDerivativesAtTime<Cfg>::TmpMaxMemRequiredInBytes == 0);

  kernel::gpu_faceDerivativesAtTime<Cfg> krnl;
  krnl.numElements = numElements;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceNeighbor>(faceTraces),
                             kernels::operand<tensor::faceDerivatives>(faceDerivatives),
                             kernels::operand<tensor::power>(coeffs.state),
                             kernels::operand<tensor::extraPower>(coeffs.extra));
  krnl.streamPtr = runtime.stream();
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
PerformanceEstimate Time<Cfg>::metrics() const {
  return PerformanceEstimate::fromKernel<kernel::derivativeTaylorExpansion<Cfg>>();
}

template <typename Cfg>
void Time<Cfg>::stateToTransport(const real* dofs,
                                 const NonLinearLocalData<Cfg>& local,
                                 real* transported) {
  assert(reinterpret_cast<uintptr_t>(dofs) % Vectorsize == 0);
  assert(reinterpret_cast<uintptr_t>(transported) % Vectorsize == 0);

  kernel::stateToTransport<Cfg> krnl;
  krnl.bindGlobals(seissol::Pool<Cfg>::host());
  kernels::bindOperands<Cfg>(krnl,
                             kernels::heldBy(local),
                             kernels::operand<tensor::Q>(dofs),
                             kernels::operand<tensor::I>(transported),
                             kernels::operand<tensor::invariantFloor>(invariantFloor<real>()));
  krnl.execute();
}

template <typename Cfg>
void Solver<Cfg>::accumulateFaceTrace(Real<Cfg>* buffer, const Real<Cfg>* trace) {
  kernel::accumulateFaceTrace<Cfg> krnl;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceAccumulated>(buffer),
                             kernels::operand<tensor::faceTrace>(trace));
  krnl.execute();
}

template <typename Cfg>
void Solver<Cfg>::accumulateFaceTracesBatched(SEISSOL_GPU_PARAM Real<Cfg>** buffers,
                                              SEISSOL_GPU_PARAM const Real<Cfg>** traces,
                                              SEISSOL_GPU_PARAM std::size_t count,
                                              SEISSOL_GPU_PARAM void* stream) {
#ifdef ACL_DEVICE
  static_assert(kernel::gpu_accumulateFaceTrace<Cfg>::TmpMaxMemRequiredInBytes == 0);
  kernel::gpu_accumulateFaceTrace<Cfg> krnl;
  krnl.numElements = count;
  kernels::bindOperands<Cfg>(krnl,
                             kernels::operand<tensor::faceTraceAccumulated>(buffers),
                             kernels::operand<tensor::faceTrace>(traces));
  krnl.streamPtr = stream;
  krnl.execute();
#else
  logError() << "No GPU implementation provided";
#endif
}

#define SEISSOL_INSTANTIATE(Cfg)                                                                   \
  template class Spacetime<Cfg>;                                                                   \
  template class Time<Cfg>;                                                                        \
  template void Solver<Cfg>::accumulateFaceTrace(Real<Cfg>*, const Real<Cfg>*);                    \
  template void Solver<Cfg>::accumulateFaceTracesBatched(                                          \
      Real<Cfg>**, const Real<Cfg>**, std::size_t, void*);
SEISSOL_FOR_EACH_CONFIG_NONLINEARCK(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::nonlinearck
