// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Stephanie Wollherr

#include "Plasticity.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/Executor.h"
#include "Core/Common/Marker.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/Plasticity/Physics/DruckerPrager.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Tree/Layer.h"
#include "DeviceAux/PlasticityAux.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "WavePropagation/Solver/Storage.h"
using namespace device;
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels {
template <typename Cfg>
PlasticityOutcome
    Plasticity<Cfg>::computePlasticity(real oneMinusIntegratingFactor,
                                       const GlobalData<Cfg>* global,
                                       const seissol::model::PlasticityData<Cfg>* plasticityData,
                                       real degreesOfFreedom[tensor::Q<Cfg>::size()],
                                       real* pstrain) {
  // a material without the stresses of a solid has nothing that yields
  if constexpr (!model::MaterialOf<Cfg>::SupportsPlasticity) {
    return {};
  }

  assert(reinterpret_cast<uintptr_t>(degreesOfFreedom) % Vectorsize == 0);

  // The stress of the waves is far below what most cells can take; a bound of it at the nodes takes
  // a small part of the time of the nodes themselves.
  alignas(Alignment) real stressBound[tensor::stressBound<Cfg>::size()]{};
  kernel::plBoundStress<Cfg> boundKrnl;
  boundKrnl.bindGlobals(*global);
  boundKrnl.QStress = degreesOfFreedom;
  boundKrnl.stressBound = stressBound;
  boundKrnl.execute();
  bool mayYield = false;
  for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
    mayYield = mayYield || stressBound[sim] > plasticityData->yieldMargin[sim];
  }
  if (!mayYield) {
    return {};
  }

  alignas(Alignment) real qStressNodal[tensor::QStressNodal<Cfg>::size()]{};

  // the nodes of all simulations of the cell; the stress components of a node lie this far apart
  // (a tensor may be longer than its columns, since a layout rule rounds it up as a whole, see
  // DEVICE_LAYOUT_RULE)
  constexpr auto NumTotalPoints = multisim::linearDim<Cfg, init::QStressNodal<Cfg>>();
  static_assert(tensor::meanStress<Cfg>::size() >= NumTotalPoints &&
                    tensor::QEtaNodal<Cfg>::size() >= NumTotalPoints,
                "the parameters of the plasticity and eta have one value per node");
  static_assert(tensor::QStressNodal<Cfg>::size() >=
                    NumTotalPoints * model::plasticity::StressComponents,
                "the nodal stresses hold the six stress components of every node");

  alignas(Alignment) real yieldFactor[NumTotalPoints]{};

  /* Convert modal to nodal and add sigma0.
   * Stores s_{ij} := sigma_{ij} + sigma0_{ij} for every node.
   * sigma0 is constant
   * also stores the previous DOFs before adding the new initial loading
   */

  kernel::plConvertToNodal<Cfg> m2nKrnl;
  m2nKrnl.bindGlobals(*global);
  m2nKrnl.QStress = degreesOfFreedom;
  m2nKrnl.QStressNodal = qStressNodal;
  m2nKrnl.initialLoading = plasticityData->initialLoading;
  m2nKrnl.execute();

  // the yield criterion at every node (see model::plasticity::yieldOfNode); the nodal stresses
  // keep their deviatoric part for the relaxation
  // (what a loop does at a node is a function of its own: GCC keeps the arrays that the body of an
  // `omp simd` loop declares in memory, once for each lane, and leaves such a loop scalar)
  const auto checkNode = [&](std::size_t ip) {
    real stress[model::plasticity::StressComponents];
    for (int x = 0; x < model::plasticity::StressComponents; ++x) {
      stress[x] = qStressNodal[ip + NumTotalPoints * x];
    }
    const auto node =
        model::plasticity::yieldOfNode(stress,
                                       plasticityData->cohesionTimesCosAngularFriction[ip],
                                       plasticityData->sinAngularFriction[ip],
                                       oneMinusIntegratingFactor);
    for (int x = 0; x < model::plasticity::StressComponents; ++x) {
      qStressNodal[ip + NumTotalPoints * x] = node.deviator[x];
    }
    yieldFactor[ip] = node.factor;
    return static_cast<std::int32_t>(node.yields ? 1 : 0);
  };

  std::int32_t adjust = 0;

  // Not with NVHPC (24.9): in an `omp simd` loop, it loses what the body writes into an array that
  // is a member of a struct, as the deviator of a node is, so that no node would ever yield.
#ifndef __NVCOMPILER
#pragma omp simd reduction(max : adjust)
#endif
  for (std::size_t ip = 0; ip < NumTotalPoints; ++ip) {
    // Combine with the previous value: under the reduction, each SIMD lane keeps only its own
    // last value, so a plain assignment would discard all but the last chunk of nodes.
    adjust = std::max(adjust, checkNode(ip));
  }

  if (adjust != 0) {
    real* __restrict qEtaNodal = &pstrain[tensor::QStressNodal<Cfg>::size()];

    // the relaxation of every node (see model::plasticity::relaxNode); the nodal stresses hold
    // the update of the stress, yield s_{ij}, afterwards, which is zero where a node does not
    // yield
    const auto relaxNode = [&](std::size_t qp) {
      model::plasticity::NodeYield<real> node{};
      for (int x = 0; x < model::plasticity::StressComponents; ++x) {
        node.deviator[x] = qStressNodal[qp + NumTotalPoints * x];
      }
      node.factor = yieldFactor[qp];

      real stressUpdate[model::plasticity::StressComponents];
      real pstrainUpdate[model::plasticity::StressComponents];
      qEtaNodal[qp] += model::plasticity::relaxNode(
          node, plasticityData->mufactor[qp], stressUpdate, pstrainUpdate);

      for (int x = 0; x < model::plasticity::StressComponents; ++x) {
        const auto q = qp + NumTotalPoints * x;
        pstrain[q] += pstrainUpdate[x];
        qStressNodal[q] = stressUpdate[x];
      }
    };

    // (not with NVHPC either, see above)
#ifndef __NVCOMPILER
#pragma omp simd
#endif
    for (std::size_t qp = 0; qp < NumTotalPoints; ++qp) {
      relaxNode(qp);
    }

    // added to the DOFs once, for the reason given in Local::computeIntegral
    alignas(Alignment) real stressUpdate[tensor::QStress<Cfg>::size()]{};
    kernel::plConvertToModal<Cfg> adjKrnl;
    adjKrnl.QStress = stressUpdate;
    adjKrnl.bindGlobals(*global);
    adjKrnl.QStressNodal = qStressNodal;
    adjKrnl.execute();
#pragma omp simd
    for (std::size_t i = 0; i < tensor::QStress<Cfg>::size(); ++i) {
      degreesOfFreedom[i] += stressUpdate[i];
    }
  }
  return {.checked = true, .yielded = adjust != 0};
}

template <typename Cfg>
void Plasticity<Cfg>::computePlasticityBatched(
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM double tV,
    SEISSOL_GPU_PARAM const GlobalData<Cfg>* global,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    SEISSOL_GPU_PARAM std::int32_t* steps,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  constexpr auto OnDevice = initializer::AllocationPlace::Device;

  auto& table = layer.getConditionalTable();
  const ConditionalKey key(*KernelNames::Plasticity);
  if (!table.contains(key)) {
    return;
  }
  auto& entry = table[key];

  // the batch holds only the cells with plasticity, by their number in the layer
  auto* batch = entry.get<unsigned>(inner_keys::Indices::Id::Cells);
  const unsigned* cells = batch->getDeviceDataPtr();
  const std::size_t numElements = batch->getSize();
  const auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg(), OnDevice);
  const auto oneMinusIntegratingFactor = static_cast<real>(computeRelaxTime(tV, timeStepWidth));

  // (the generator writes neither for a material without the stresses of a solid)
  if constexpr (!std::is_void_v<kernel::gpu_plasticity<Cfg>>) {
    using CellPlasticity = seissol::model::PlasticityData<Cfg>;
    static_assert(sizeof(CellPlasticity) % sizeof(real) == 0,
                  "the parameters of the next cell lie a whole number of values further on");
    constexpr std::size_t ParameterDistance = sizeof(CellPlasticity) / sizeof(real);
    constexpr std::size_t StrainDistance = sizeof(LTSPlasticity::PStrainArray<Cfg>) / sizeof(real);
    auto* strains = reinterpret_cast<real*>(layer.var<LTSPlasticity::PStrain>(Cfg(), OnDevice));

    kernel::gpu_plasticity<Cfg> krnl;
    krnl.bindGlobals(*global);
    krnl.oneMinusIntegratingFactor = oneMinusIntegratingFactor;
    krnl.QStress = reinterpret_cast<real*>(layer.var<LTS::Dofs>(Cfg(), OnDevice));
    krnl.stride_QStress = tensor::Q<Cfg>::size();
    krnl.pstrain = strains;
    krnl.stride_pstrain = StrainDistance;
    krnl.QEtaNodal = strains + tensor::QStressNodal<Cfg>::size();
    krnl.stride_QEtaNodal = StrainDistance;
    krnl.initialLoading = plasticity->initialLoading;
    krnl.stride_initialLoading = ParameterDistance;
    krnl.cohesionTimesCosAngularFriction = plasticity->cohesionTimesCosAngularFriction;
    krnl.stride_cohesionTimesCosAngularFriction = ParameterDistance;
    krnl.sinAngularFriction = plasticity->sinAngularFriction;
    krnl.stride_sinAngularFriction = ParameterDistance;
    krnl.mufactor = plasticity->mufactor;
    krnl.stride_mufactor = ParameterDistance;
    krnl.yieldMargin = plasticity->yieldMargin;
    krnl.stride_yieldMargin = ParameterDistance;
    krnl.checkedSteps = steps;
    krnl.stride_checkedSteps = 1;
    krnl.yieldedSteps = steps + layer.size();
    krnl.stride_yieldedSteps = 1;
    krnl.elementIndices = cells;
    krnl.numElements = numElements;
    krnl.streamPtr = runtime.stream();
    krnl.execute();
  } else if constexpr (!std::is_void_v<kernel::gpu_plConvertToNodal<Cfg>>) {
    // the number of nodes is that of the plasticity point set and need not be the number of basis
    // functions; buffers and kernels take it from QStressNodal
    static_assert(tensor::QStressNodal<Cfg>::Shape[multisim::BasisDim<Cfg>] ==
                      tensor::v<Cfg>::Shape[0],
                  "nodal stresses and Vandermonde matrix must have the same number of nodes");
    static_assert(tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>] == tensor::v<Cfg>::Shape[1],
                  "modal dofs and Vandermonde matrix must have the same number of basis functions");

    auto* stream = runtime.stream();
    auto* isAdjustableVector = layer.var<LTSPlasticity::FlagScratch>(OnDevice);

    // Convert modal to nodal
    real** modalStressTensors = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
    real** nodalStressTensors =
        entry.get<real*>(inner_keys::Wp::Id::NodalStressTensor)->getDeviceDataPtr();

    static_assert(kernel::gpu_plConvertToNodal<Cfg>::TmpMaxMemRequiredInBytes == 0);
    real** initLoad = entry.get<real*>(inner_keys::Wp::Id::InitialLoad)->getDeviceDataPtr();
    kernel::gpu_plConvertToNodal<Cfg> m2nKrnl;
    m2nKrnl.bindGlobals(*global);
    m2nKrnl.QStress = const_cast<const real**>(modalStressTensors);
    m2nKrnl.QStressNodal = nodalStressTensors;
    m2nKrnl.initialLoading = const_cast<const real**>(initLoad);
    m2nKrnl.streamPtr = stream;
    m2nKrnl.numElements = numElements;
    m2nKrnl.execute();

    real** pstrains = entry.get<real*>(inner_keys::Wp::Id::Pstrains)->getDeviceDataPtr();

    device::aux::plasticity::plasticityNonlinear(nodalStressTensors,
                                                 pstrains,
                                                 isAdjustableVector,
                                                 steps + layer.size(),
                                                 plasticity,
                                                 cells,
                                                 oneMinusIntegratingFactor,
                                                 numElements,
                                                 stream);

    kernel::gpu_plConvertToModal<Cfg> n2mKrnl;
    n2mKrnl.bindGlobals(*global);
    n2mKrnl.QStressNodal = const_cast<const real**>(nodalStressTensors);
    n2mKrnl.QStress = modalStressTensors;
    n2mKrnl.streamPtr = stream;
    n2mKrnl.flags = isAdjustableVector;
    n2mKrnl.numElements = numElements;
    n2mKrnl.execute();
  }
#else
  logError() << "No GPU implementation provided";
#endif // ACL_DEVICE
}

template <typename Cfg>
PlasticityEstimate Plasticity<Cfg>::metrics(Executor executor) {
  // reset flops
  PerformanceEstimate check;
  PerformanceEstimate yield;

  // (the nodes the kernels go over, not the storage of the tensors, which may be longer)
  constexpr auto NumTotalPoints = multisim::linearDim<Cfg, init::QStressNodal<Cfg>>();

  // the chain of kernels on the device, if there is one (see computePlasticityBatched)
  constexpr bool DeviceChain = !std::is_void_v<kernel::gpu_plConvertToNodal<Cfg>>;

  // flops from checking, i.e. outside if (adjust) {}
  if constexpr (DeviceChain) {
    check +=
        SEISSOL_KERNEL_ESTIMATE(kernel::plConvertToNodal<Cfg>, kernel::gpu_plConvertToNodal<Cfg>)();
  } else {
    check += PerformanceEstimate::fromKernel<kernel::plConvertToNodal<Cfg>>();
  }

  // compute mean stress
  check += PerformanceEstimate::fromKernel<kernel::plComputeMean<Cfg>>();

  // subtract mean stress
  check += PerformanceEstimate::fromKernel<kernel::plSubtractMean<Cfg>>();

  // compute second invariant
  check += PerformanceEstimate::fromKernel<kernel::plComputeSecondInvariant<Cfg>>();

  // compute taulim (1 add, 1 mul, max NOT counted)
  check.nonzeroFlop += static_cast<std::uint64_t>(2 * NumTotalPoints);
  check.hardwareFlop += static_cast<std::uint64_t>(2 * NumTotalPoints);

  // check for yield (NOT counted, as it would require counting the number of yielding points)

  // flops from plastic yielding, i.e. inside if (adjust) {}
  if constexpr (DeviceChain) {
    yield +=
        SEISSOL_KERNEL_ESTIMATE(kernel::plConvertToModal<Cfg>, kernel::gpu_plConvertToModal<Cfg>)();
  } else {
    yield += PerformanceEstimate::fromKernel<kernel::plConvertToModal<Cfg>>();
  }

  // manually counted
  constexpr auto NumStresses = NumTotalPoints * model::plasticity::StressComponents;
  yield.nonzeroFlop += static_cast<std::uint64_t>(NumStresses * 6);
  yield.hardwareFlop += static_cast<std::uint64_t>(NumStresses * 6);
  yield.nonzeroFlop += static_cast<std::uint64_t>(NumTotalPoints * 3);
  yield.hardwareFlop += static_cast<std::uint64_t>(NumTotalPoints * 3);

  if (executor == Executor::Device && DeviceChain) {
    return {.cell = check, .check = {}, .yield = yield};
  }

  PlasticityEstimate estimate{.cell = PerformanceEstimate::fromKernel<kernel::plBoundStress<Cfg>>(),
                              .check = check,
                              .yield = yield};
  if constexpr (KernelHardwareFlopSource == HardwareFlopSource::DeviceKernels &&
                !std::is_void_v<kernel::gpu_plasticity<Cfg>>) {
    if (executor == Executor::Device) {
      // the one kernel of the device says what it does for a cell that stops at the bound, at the
      // check or not at all; the nonzero FLOP stay those of the host, see
      // PerformanceEstimate::fromKernels
      const auto done = [](bool mayYield, bool adjusts) {
        typename kernel::gpu_plasticity<Cfg>::Conditions conditions;
        conditions.plMayYield = mayYield;
        conditions.plAdjusts = adjusts;
        return PerformanceEstimate::fromKernel<kernel::gpu_plasticity<Cfg>>(conditions);
      };
      const auto toBound = done(false, false);
      const auto toCheck = done(true, false);
      const auto toEnd = done(true, true);
      estimate.cell.hardwareFlop = toBound.hardwareFlop;
      estimate.cell.kernelBytes = toBound.kernelBytes;
      estimate.check.hardwareFlop = toCheck.hardwareFlop - toBound.hardwareFlop;
      estimate.check.kernelBytes = toCheck.kernelBytes - toBound.kernelBytes;
      estimate.yield.hardwareFlop = toEnd.hardwareFlop - toCheck.hardwareFlop;
      estimate.yield.kernelBytes = toEnd.kernelBytes - toCheck.kernelBytes;
    }
  }
  return estimate;
}

#define SEISSOL_INSTANTIATE(Cfg) template class Plasticity<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
