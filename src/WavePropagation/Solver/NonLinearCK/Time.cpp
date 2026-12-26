// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WavePropagation/Solver/NonLinearCK/Time.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/pool.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/FaceTraces.h"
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
#include "Core/Common/Offset.h"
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
  const auto& quadrature = coeffs.quadrature;
  assert(quadrature.nodes.size() == stepNodes<Cfg>());

  alignas(PagesizeStack) real temporaryBuffer[Solver<Cfg>::DerivativesSize];
  auto* derivativesBuffer = (timeDerivatives != nullptr) ? timeDerivatives : temporaryBuffer;

  // The recursion reads the state where the cell keeps it, so the slot the expansion reserves for
  // its zeroth coefficient stays empty here. Whoever reads the expansion back reaches that slot
  // like any other -- so the state goes there, as the linear solver puts it there.
  if (timeDerivatives != nullptr) {
    std::copy_n(data.template get<LTS::Dofs>(), tensor::dQ<Cfg>::size(0), derivativesBuffer);
  }

  const auto& localIntegration = data.template get<LTS::LocalIntegration>();
  const auto& local = localIntegration.specific;

  // What the recursion transports by, at the cell mean of this step. The geometry it is built from
  // is what the cell keeps.
  // (Where the material varies inside the cell, the recursion applies the tangent at the points
  // itself, and the operator is the one of the geometry and the density alone.)
  kernel::damageTransport<Cfg> assemble = transportPrototype_;
  if constexpr (requires { assemble.Q; }) {
    assemble.Q = data.template get<LTS::Dofs>();
    assemble.epsInit = local.epsInit;
    assemble.invariantFloor = invariantFloor<real>();
  }
  assemble.materialParameters = local.parameters;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
    assemble.star(i) = localIntegration.starMatrices[i];
    assemble.transport(i) = tmp.transport[i];
  }
  assemble.execute();

  // The expansion of the state, and with it the columns of the transported tensor that the state
  // couples through.
  kernel::derivative<Cfg> derivative = derivativePrototype_;
  if constexpr (requires { derivative.transport; }) {
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transport<Cfg>>(); ++i) {
      derivative.transport(i) = tmp.transport[i];
    }
  }
  // where the cell may be curved, the operator is applied at the points, with the metric there
  // and the density of the cell (CurvedParameters)
  if constexpr (requires { derivative.curvedGradients; }) {
    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      derivative.curvedGradients(i) = local.curvedGradients[i];
    }
    derivative.materialParameters = local.parameters;
  }
  // where the material varies inside the cell, the tangent at each point (NodalParameters)
  if constexpr (requires { derivative.materialParametersNodal; }) {
    derivative.materialParametersNodal = local.parametersNodal;
    derivative.epsInitNodal = local.epsInitNodal;
    derivative.invariantFloor = invariantFloor<real>();
  }
  derivative.dQ(0) = const_cast<real*>(data.template get<LTS::Dofs>());
  for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    derivative.dQ(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
  }
  derivative.I = timeIntegrated;
  for (std::size_t der = 0; der < Cfg::ConvergenceOrder; ++der) {
    derivative.power(der) = coeffs.integral.state[der];
  }
  derivative.execute();

  // Everything nonlinear, in one kernel. Where it samples is a question about the step rather
  // than about this cell, so the rule comes with the step (CompoundStep): the nodes, their
  // weights, and the coefficients that evaluate the expansions at each of them.
  const auto runStep = [&](auto step) {
    step.dQ(0) = data.template get<LTS::Dofs>();
    for (std::size_t i = 1; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      step.dQ(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
    for (std::size_t q = 0; q < quadrature.nodes.size(); ++q) {
      for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
        step.evaluate(q, i) = quadrature.coefficients[q].state[i];
      }
      step.weight(q) = quadrature.weights[q];
    }
    // How far the internal variables have traveled by each node follows from where the nodes are,
    // which the kernel knows; how wide the step those nodes span is, it does not.
    step.stepWidth = timeStepWidth;

    step.I = timeIntegrated;
    step.sourceI = tmp.sourceIntegral;
    // where every node stops on its own, what it holds beyond the polynomials
    if constexpr (requires { step.internalDeviation; }) {
      step.internalDeviation = data.template get<LTS::InternalDeviation>();
      step.deviationI = tmp.deviationIntegral;
    }
    if constexpr (requires { step.epsInit; }) {
      step.epsInit = local.epsInit;
    }
    // where the material varies inside the cell, the response reads it per point (NodalParameters)
    if constexpr (requires { step.materialParametersNodal; }) {
      step.materialParametersNodal = local.parametersNodal;
      step.epsInitNodal = local.epsInitNodal;
    }

    // The expansion of what the cell carries beyond its state sits behind the expansion of the
    // state, in the same buffer: both are what a neighbour on a coarser cluster reads (through the
    // traces of computeFaceDerivatives), and both are written here.
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transportDer<Cfg>>(); ++i) {
      step.transportDer(i) = derivativesBuffer + yateto::computeFamilySize<tensor::dQ<Cfg>>() +
                             yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, i);
    }

    step.materialParameters = local.parameters;
    step.invariantFloor = invariantFloor<real>();
    step.execute();
  };
  // (there is a kernel for either rule for what stops growing at the bound of the damage, see
  // DamageStop)
  if (local.stopsAtPoints) {
    runStep(pointStepPrototype_);
  } else {
    runStep(stepPrototype_);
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
  auto& entry = dataTable[key];
  const auto pointers = [&](auto id) { return entry.get<real*>(id)->getDeviceDataPtr(); };
  const auto constPointers = [&](auto id) { return const_cast<const real**>(pointers(id)); };

  const auto numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
  const auto** localIntegrationPtrs = constPointers(inner_keys::Wp::Id::LocalIntegrationData);
  auto** transportPtrs = pointers(inner_keys::Wp::Id::Transport);
  auto** derivativesPtrs = pointers(inner_keys::Wp::Id::Derivatives);

  // The per-cell inputs of the step sit in the part of the local integration data of a cell the
  // solver keeps for itself: the same pointer, an offset further in.
  constexpr auto SpecificOffset = offsetof(LocalIntegrationData<Cfg>, specific);
  constexpr auto EpsInitOffset = SpecificOffset + offsetof(NonLinearLocalData<Cfg>, epsInit);
  constexpr auto ParametersOffset = SpecificOffset + offsetof(NonLinearLocalData<Cfg>, parameters);
  static_assert(EpsInitOffset % sizeof(real) == 0 && ParametersOffset % sizeof(real) == 0,
                "The per-cell inputs of the step are not aligned to the real size.");
  SEISSOL_ARRAY_OFFSET_ASSERT(LocalIntegrationData<Cfg>, starMatrices);

  kernel::gpu_damageTransport<Cfg> assemble = deviceTransportPrototype_;
  kernel::gpu_derivative<Cfg> derivative = deviceDerivativePrototype_;
  assemble.numElements = numElements;
  derivative.numElements = numElements;

  // which rule the cells follow for what stops growing at the bound of the damage (DamageStop)
  auto* deviation = entry.get<real*>(inner_keys::Wp::Id::InternalDeviation);
  const bool stopsAtPoints = deviation != nullptr;

  const auto maxTmpMem =
      std::max(yateto::getMaxTmpMemRequired(assemble, derivative),
               stopsAtPoints ? yateto::getMaxTmpMemRequired(devicePointStepPrototype_)
                             : yateto::getMaxTmpMemRequired(deviceStepPrototype_));
  auto tmpMem = runtime.memoryHandle<real>((maxTmpMem * numElements) / sizeof(real));

  // What the recursion transports by, at the cell mean of this step, from the geometry the cell
  // keeps.
  // (where the material varies inside the cell, of the geometry and the density alone, as on the
  // host)
  if constexpr (requires { assemble.Q; }) {
    assemble.Q = constPointers(inner_keys::Wp::Id::Dofs);
    assemble.epsInit = localIntegrationPtrs;
    assemble.extraOffset_epsInit = EpsInitOffset / sizeof(real);
    assemble.invariantFloor = invariantFloor<real>();
  }
  assemble.materialParameters = localIntegrationPtrs;
  assemble.extraOffset_materialParameters = ParametersOffset / sizeof(real);
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::star<Cfg>>(); ++i) {
    assemble.star(i) = localIntegrationPtrs;
    assemble.extraOffset_star(i) = SEISSOL_ARRAY_OFFSET(LocalIntegrationData<Cfg>, starMatrices, i);
    assemble.transport(i) = transportPtrs;
    assemble.extraOffset_transport(i) = yateto::computeFamilySize<tensor::transport<Cfg>>(1, i);
  }
  assemble.linearAllocator.initialize(tmpMem.get());
  assemble.streamPtr = runtime.stream();
  assemble.execute();

  // The expansion of the state, the zeroth coefficient of which the kernel takes from the state
  // into the expansion, as the linear solver does on the device.
  derivative.I = pointers(inner_keys::Wp::Id::Idofs);
  derivative.Q = constPointers(inner_keys::Wp::Id::Dofs);
  if constexpr (requires { derivative.transport; }) {
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transport<Cfg>>(); ++i) {
      derivative.transport(i) = const_cast<const real**>(transportPtrs);
      derivative.extraOffset_transport(i) = yateto::computeFamilySize<tensor::transport<Cfg>>(1, i);
    }
  }
  // where the cell may be curved, the operator is applied at the points, with the metric there
  // and the density of the cell, as on the host
  if constexpr (requires { derivative.curvedGradients; }) {
    SEISSOL_ARRAY_OFFSET_ASSERT(NonLinearLocalData<Cfg>, curvedGradients);
    for (std::size_t i = 0; i < Cell::Dim; ++i) {
      derivative.curvedGradients(i) = localIntegrationPtrs;
      derivative.extraOffset_curvedGradients(i) =
          SpecificOffset / sizeof(real) +
          SEISSOL_ARRAY_OFFSET(NonLinearLocalData<Cfg>, curvedGradients, i);
    }
    derivative.materialParameters = localIntegrationPtrs;
    derivative.extraOffset_materialParameters = ParametersOffset / sizeof(real);
  }
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    derivative.dQ(i) = derivativesPtrs;
    derivative.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
  }
  for (std::size_t der = 0; der < Cfg::ConvergenceOrder; ++der) {
    derivative.power(der) = coeffs.integral.state[der];
  }
  // where the material varies inside the cell, the tangent at each point, as on the host
  if constexpr (requires { derivative.materialParametersNodal; }) {
    constexpr auto NodalOffset =
        SpecificOffset + offsetof(NonLinearLocalData<Cfg>, parametersNodal);
    constexpr auto EpsInitNodalOffset =
        SpecificOffset + offsetof(NonLinearLocalData<Cfg>, epsInitNodal);
    derivative.materialParametersNodal = localIntegrationPtrs;
    derivative.extraOffset_materialParametersNodal = NodalOffset / sizeof(real);
    derivative.epsInitNodal = localIntegrationPtrs;
    derivative.extraOffset_epsInitNodal = EpsInitNodalOffset / sizeof(real);
    derivative.invariantFloor = invariantFloor<real>();
  }
  derivative.linearAllocator.initialize(tmpMem.get());
  derivative.streamPtr = runtime.stream();
  derivative.execute();

  // Everything nonlinear, with the rule the step samples with (CompoundStep), as on the host.
  const auto& quadrature = coeffs.quadrature;
  assert(quadrature.nodes.size() == stepNodes<Cfg>());
  const auto runStep = [&](auto step) {
    step.numElements = numElements;
    for (std::size_t q = 0; q < quadrature.nodes.size(); ++q) {
      for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
        step.evaluate(q, i) = quadrature.coefficients[q].state[i];
      }
      step.weight(q) = quadrature.weights[q];
    }
    step.stepWidth = timeStepWidth;
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
      step.dQ(i) = const_cast<const real**>(derivativesPtrs);
      step.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    }
    // the expansion of what the cell carries beyond its state, behind the one of the state in the
    // same buffer, as on the host
    for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transportDer<Cfg>>(); ++i) {
      step.transportDer(i) = derivativesPtrs;
      step.extraOffset_transportDer(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>() +
                                         yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, i);
    }
    step.I = pointers(inner_keys::Wp::Id::Idofs);
    step.sourceI = pointers(inner_keys::Wp::Id::SourceIntegral);
    if constexpr (requires { step.internalDeviation; }) {
      step.internalDeviation = const_cast<const real**>(deviation->getDeviceDataPtr());
      step.deviationI = pointers(inner_keys::Wp::Id::DeviationIntegral);
    }
    if constexpr (requires { step.epsInit; }) {
      step.epsInit = localIntegrationPtrs;
      step.extraOffset_epsInit = EpsInitOffset / sizeof(real);
    }
    if constexpr (requires { step.materialParametersNodal; }) {
      constexpr auto NodalOffset =
          SpecificOffset + offsetof(NonLinearLocalData<Cfg>, parametersNodal);
      constexpr auto EpsInitNodalOffset =
          SpecificOffset + offsetof(NonLinearLocalData<Cfg>, epsInitNodal);
      static_assert(NodalOffset % sizeof(real) == 0 && EpsInitNodalOffset % sizeof(real) == 0,
                    "The material per point has to sit on a multiple of a real in the local data.");
      step.materialParametersNodal = localIntegrationPtrs;
      step.extraOffset_materialParametersNodal = NodalOffset / sizeof(real);
      step.epsInitNodal = localIntegrationPtrs;
      step.extraOffset_epsInitNodal = EpsInitNodalOffset / sizeof(real);
    }
    step.materialParameters = localIntegrationPtrs;
    step.extraOffset_materialParameters = ParametersOffset / sizeof(real);
    step.invariantFloor = invariantFloor<real>();
    step.linearAllocator.initialize(tmpMem.get());
    step.streamPtr = runtime.stream();
    step.execute();
  };
  if (stopsAtPoints) {
    runStep(devicePointStepPrototype_);
  } else {
    runStep(deviceStepPrototype_);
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
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    krnl.dQ(i) = timeDerivativesOrSTP + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
  }
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transportDer<Cfg>>(); ++i) {
    krnl.transportDer(i) = timeDerivativesOrSTP + yateto::computeFamilySize<tensor::dQ<Cfg>>() +
                           yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, i);
  }
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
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
      inner_keys::Wp::Id::FaceBuffer,
      dataTable,
      runtime,
      [](auto& krnl, auto& entry, std::size_t /*face*/) {
        auto** derivatives = const_cast<const real**>(
            entry.template get<real*>(inner_keys::Wp::Id::Derivatives)->getDeviceDataPtr());
        for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
          krnl.dQ(i) = derivatives;
          krnl.extraOffset_dQ(i) = yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
        }
        // the expansion of what the cell carries beyond its state, behind the one of the state
        for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transportDer<Cfg>>(); ++i) {
          krnl.transportDer(i) = derivatives;
          krnl.extraOffset_transportDer(i) =
              yateto::computeFamilySize<tensor::dQ<Cfg>>() +
              yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, i);
        }
        kernels::bindFaceDerivativesBatched<Cfg>(
            krnl, entry.template get<real*>(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr());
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
  kernel::derivativeTaylorExpansion<Cfg> krnl;
  krnl.I = timeEvaluated;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::dQ<Cfg>>(); ++i) {
    krnl.dQ(i) = timeDerivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>(1, i);
    krnl.power(i) = coeffs.state[i];
  }
  krnl.execute();

  // And the columns that are not: out of the expansion projected for them, with the coefficients
  // of the basis it was projected into. Reconstructing them rather than rebuilding the stress is
  // the point -- the stress of a cell is a question about that cell's material.
  kernel::carriedTaylorExpansion<Cfg> carried;
  carried.I = timeEvaluated;
  for (std::size_t i = 0; i < yateto::numFamilyMembers<tensor::transportDer<Cfg>>(); ++i) {
    carried.transportDer(i) = timeDerivatives + yateto::computeFamilySize<tensor::dQ<Cfg>>() +
                              yateto::computeFamilySize<tensor::transportDer<Cfg>>(1, i);
    carried.extraPower(i) = coeffs.extra[i];
  }
  carried.execute();
}

template <typename Cfg>
void Time<Cfg>::evaluateTrace(const TimeCoefficients<Cfg>& coeffs,
                              const real* faceDerivatives,
                              real* faceTrace) {
  kernel::faceDerivativesAtTime<Cfg> krnl;
  krnl.faceTraceNeighbor = faceTrace;
  kernels::bindFaceDerivatives<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
    krnl.extraPower(i) = coeffs.extra[i];
  }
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
  krnl.faceTraceNeighbor = faceTraces;
  kernels::bindFaceDerivativesBatched<Cfg>(krnl, faceDerivatives);
  for (std::size_t i = 0; i < Cfg::ConvergenceOrder; ++i) {
    krnl.power(i) = coeffs.state[i];
    krnl.extraPower(i) = coeffs.extra[i];
  }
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
  krnl.Q = dofs;
  krnl.I = transported;
  if constexpr (requires { krnl.epsInit; }) {
    krnl.epsInit = local.epsInit;
  }
  if constexpr (requires { krnl.materialParametersNodal; }) {
    krnl.materialParametersNodal = local.parametersNodal;
    krnl.epsInitNodal = local.epsInitNodal;
  }
  krnl.materialParameters = local.parameters;
  krnl.invariantFloor = invariantFloor<real>();
  krnl.execute();
}

template <typename Cfg>
void Solver<Cfg>::accumulateFaceTrace(Real<Cfg>* buffer, const Real<Cfg>* trace) {
  kernel::accumulateFaceTrace<Cfg> krnl;
  krnl.faceTraceAccumulated = buffer;
  krnl.faceTrace = trace;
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
  krnl.faceTraceAccumulated = buffers;
  krnl.faceTrace = traces;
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
