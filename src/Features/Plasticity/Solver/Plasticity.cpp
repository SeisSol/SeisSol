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
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/Quantities.h"

#include <cassert>
#include <cstddef>
#include <cstdint>
#include <type_traits>

#ifdef ACL_DEVICE
#include "Core/Common/MultipleSimulations.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Tree/Layer.h"
#include "DeviceAux/PlasticityAux.h"
#include "Features/Plasticity/Physics/Hysteresis.h"
#include "WavePropagation/Solver/Storage.h"

using namespace device;
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels {

namespace {

/// The work of the correction as the one kernel `KernelT` does it: that of a cell which stops at
/// the bound of its stress, that of the check of its nodes, and that of the relaxation.
template <typename KernelT>
PlasticityEstimate estimateOf() {
  const auto done = [](bool mayYield, bool adjusts) {
    typename KernelT::Conditions conditions;
    conditions.plMayYield = mayYield;
    conditions.plAdjusts = adjusts;
    return PerformanceEstimate::fromKernel<KernelT>(conditions);
  };
  const auto toBound = done(false, false);
  const auto toCheck = done(true, false);
  return {.cell = toBound, .check = toCheck - toBound, .yield = done(true, true) - toCheck};
}

/// Where the quantity `quantity` starts in the unknowns of a cell, which hold the modes of one
/// after those of the other.
template <typename Cfg>
constexpr std::size_t offsetOf(std::size_t quantity) {
  constexpr std::size_t Distance = kernels::LastStride<init::Q<Cfg>>;
  static_assert(kernels::LastStride<init::QStress<Cfg>> == Distance,
                "the kernel takes the stress to lie as the unknowns of the cell do");
  return quantity * Distance;
}

/// Binds what the correction by the kernel `krnl` needs besides the stress: the pressure in the
/// pores of a porous solid, and the memory variables of an attenuating one. Both are among the
/// unknowns `dofs` of a cell, except for the memory variables of the solver linearckanelastic
/// (`dofsAne`).
template <typename Cfg, typename KernelT>
void bindFurther(KernelT& krnl, Real<Cfg>* dofs, [[maybe_unused]] Real<Cfg>* dofsAne) {
  constexpr auto Groups = model::MaterialOf<Cfg>::PrimaryGroups;
  if constexpr (requires { krnl.QPressure; }) {
    krnl.QPressure =
        dofs + offsetOf<Cfg>(model::roleOffset(Groups, model::FaceRole::ExtraTraction));
  }
  if constexpr (requires { krnl.QMemory; }) {
    constexpr bool Apart = size<tensor::Qane<Cfg>>() > 0;
    krnl.QMemory = Apart ? dofsAne : dofs + offsetOf<Cfg>(model::totalExtent(Groups));
  }
}

/// Corrects a cell on the host by the kernel `krnl`, which already has the elements of the soil
/// where the cell has hysteresis. (A function rather than a lambda: Clang 18 crashes where a lambda
/// in a template asks which members its parameter has.)
template <typename Cfg, typename KernelT>
PlasticityOutcome correctCell(KernelT& krnl,
                              Real<Cfg> oneMinusIntegratingFactor,
                              const GlobalData<Cfg>& global,
                              const model::PlasticityData<Cfg>& data,
                              Real<Cfg>* dofs,
                              Real<Cfg>* memory,
                              Real<Cfg>* pstrain) {
  std::int32_t checked = 0;
  std::int32_t yielded = 0;
  krnl.bindGlobals(global);
  krnl.oneMinusIntegratingFactor = oneMinusIntegratingFactor;
  krnl.QStress = dofs;
  bindFurther<Cfg>(krnl, dofs, memory);
  if constexpr (requires { krnl.plMemoryRate; }) {
    krnl.plMemoryRate = data.memoryRate;
  }
  krnl.pstrain = pstrain;
  krnl.QEtaNodal = pstrain + tensor::QStressNodal<Cfg>::size();
  krnl.initialLoading = data.initialLoading;
  krnl.cohesionTimesCosAngularFriction = data.cohesionTimesCosAngularFriction;
  krnl.sinAngularFriction = data.sinAngularFriction;
  krnl.tensionCutoff = data.tensionCutoff;
  krnl.plCompliance = data.compliance;
  if constexpr (requires { krnl.plBulkCompliance; }) {
    krnl.plBulkCompliance = data.bulkCompliance;
  }
  krnl.yieldMargin = data.yieldMargin;
  krnl.checkedSteps = &checked;
  krnl.yieldedSteps = &yielded;
  krnl.execute();
  return {.checked = checked != 0, .yielded = yielded != 0};
}

#ifdef ACL_DEVICE
/// Where the cells of a layer count their steps on the device, each at its number in the layer.
struct StepCounts {
  /// those in which a cell checks its nodes
  std::int32_t* checked;
  /// those in which it yields
  std::int32_t* yielded;
};

/// Corrects the cells of the batch `key` of a layer on the device by the kernel `krnl`, which
/// already has the elements of the soils where the cells have hysteresis. The kernel finds the
/// cells by their number in the layer.
template <typename Cfg, typename KernelT>
void correctBatch(KernelT& krnl,
                  Real<Cfg> oneMinusIntegratingFactor,
                  const GlobalData<Cfg>& global,
                  LTS::Layer& layer,
                  const recording::ConditionalKey& key,
                  const StepCounts& counts,
                  parallel::runtime::StreamRuntime& runtime) {
  using namespace seissol::recording;
  using real = Real<Cfg>;
  constexpr auto OnDevice = initializer::AllocationPlace::Device;

  using CellPlasticity = model::PlasticityData<Cfg>;
  static_assert(sizeof(CellPlasticity) % sizeof(real) == 0,
                "the parameters of the next cell lie a whole number of values further on");
  constexpr std::size_t ParameterDistance = sizeof(CellPlasticity) / sizeof(real);
  constexpr std::size_t StrainDistance = sizeof(LTSPlasticity::PStrainArray<Cfg>) / sizeof(real);
  const auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg(), OnDevice);
  auto* strains = reinterpret_cast<real*>(layer.var<LTSPlasticity::PStrain>(Cfg(), OnDevice));

  auto* batch =
      layer.getConditionalTable()[key].template get<unsigned>(inner_keys::Indices::Id::Cells);
  krnl.bindGlobals(global);
  krnl.oneMinusIntegratingFactor = oneMinusIntegratingFactor;
  auto* dofs = reinterpret_cast<real*>(layer.var<LTS::Dofs>(Cfg(), OnDevice));
  krnl.QStress = dofs;
  krnl.stride_QStress = tensor::Q<Cfg>::size();
  bindFurther<Cfg>(krnl, dofs, reinterpret_cast<real*>(layer.var<LTS::DofsAne>(Cfg(), OnDevice)));
  if constexpr (requires { krnl.QPressure; }) {
    krnl.stride_QPressure = tensor::Q<Cfg>::size();
  }
  if constexpr (requires { krnl.QMemory; }) {
    constexpr std::size_t Apart = size<tensor::Qane<Cfg>>();
    krnl.stride_QMemory = Apart > 0 ? Apart : tensor::Q<Cfg>::size();
    krnl.plMemoryRate = plasticity->memoryRate;
    krnl.stride_plMemoryRate = ParameterDistance;
  }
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
  krnl.tensionCutoff = plasticity->tensionCutoff;
  krnl.stride_tensionCutoff = ParameterDistance;
  krnl.plCompliance = plasticity->compliance;
  krnl.stride_plCompliance = ParameterDistance;
  if constexpr (requires { krnl.plBulkCompliance; }) {
    krnl.plBulkCompliance = plasticity->bulkCompliance;
    krnl.stride_plBulkCompliance = ParameterDistance;
  }
  krnl.yieldMargin = plasticity->yieldMargin;
  krnl.stride_yieldMargin = ParameterDistance;
  krnl.checkedSteps = counts.checked;
  krnl.stride_checkedSteps = 1;
  krnl.yieldedSteps = counts.yielded;
  krnl.stride_yieldedSteps = 1;
  krnl.elementIndices = batch->getDeviceDataPtr();
  krnl.numElements = batch->getSize();
  krnl.streamPtr = runtime.stream();
  krnl.execute();
}
#endif

} // namespace

template <typename Cfg>
PlasticityOutcome
    Plasticity<Cfg>::computePlasticity(real oneMinusIntegratingFactor,
                                       const GlobalData<Cfg>* global,
                                       const seissol::model::PlasticityData<Cfg>* plasticityData,
                                       real degreesOfFreedom[tensor::Q<Cfg>::size()],
                                       real* memory,
                                       real* pstrain,
                                       const CellHysteresis<Cfg>& hysteresis) {
  if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
    assert(reinterpret_cast<uintptr_t>(degreesOfFreedom) % Vectorsize == 0);

    if (hysteresis.elements == nullptr) {
      kernel::plasticity<Cfg> krnl;
      return correctCell<Cfg>(krnl,
                              oneMinusIntegratingFactor,
                              *global,
                              *plasticityData,
                              degreesOfFreedom,
                              memory,
                              pstrain);
    }
    kernel::plasticityHysteresis<Cfg> krnl;
    krnl.elementStress = hysteresis.stresses;
    krnl.elementShare = hysteresis.elements->share;
    krnl.elementStrength = hysteresis.elements->strength;
    krnl.referenceStress = hysteresis.elements->referenceStress;
    return correctCell<Cfg>(krnl,
                            oneMinusIntegratingFactor,
                            *global,
                            *plasticityData,
                            degreesOfFreedom,
                            memory,
                            pstrain);
  } else {
    // a material without the stresses of a solid has nothing that yields
    return {};
  }
}

template <typename Cfg>
void Plasticity<Cfg>::computePlasticityBatched(
    SEISSOL_GPU_PARAM double timeStepWidth,
    SEISSOL_GPU_PARAM double tV,
    SEISSOL_GPU_PARAM const GlobalData<Cfg>* global,
    SEISSOL_GPU_PARAM LTS::Layer& layer,
    SEISSOL_GPU_PARAM LTSHysteresis::Layer& hysteresis,
    SEISSOL_GPU_PARAM std::int32_t* steps,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  constexpr auto OnDevice = initializer::AllocationPlace::Device;

  const auto& table = layer.getConditionalTable();
  const ConditionalKey key(*KernelNames::Plasticity);
  const auto oneMinusIntegratingFactor = static_cast<real>(computeRelaxTime(tV, timeStepWidth));

  // (the generator writes neither for a material without the stresses of a solid)
  if constexpr (!std::is_void_v<kernel::gpu_plasticity<Cfg>>) {
    if (table.contains(key)) {
      kernel::gpu_plasticity<Cfg> krnl;
      const StepCounts counts{.checked = steps, .yielded = steps + layer.size()};
      correctBatch<Cfg>(krnl, oneMinusIntegratingFactor, *global, layer, key, counts, runtime);
    }
    const ConditionalKey hysteresisKey(*KernelNames::PlasticityHysteresis);
    if (table.contains(hysteresisKey)) {
      using CellElements = seissol::model::HysteresisData<Cfg>;
      static_assert(sizeof(CellElements) % sizeof(real) == 0,
                    "the elements of the next cell lie a whole number of values further on");
      constexpr std::size_t ElementsDistance = sizeof(CellElements) / sizeof(real);
      // (the batch holds the cells in the order of their elements)
      const auto* elements = hysteresis.var<LTSHysteresis::Elements>(Cfg(), OnDevice);
      kernel::gpu_plasticityHysteresis<Cfg> krnl;
      krnl.elementStress =
          reinterpret_cast<real*>(hysteresis.var<LTSHysteresis::Stresses>(Cfg(), OnDevice));
      krnl.stride_elementStress = sizeof(seissol::model::ElementStresses<Cfg>) / sizeof(real);
      krnl.elementShare = elements->share;
      krnl.stride_elementShare = ElementsDistance;
      krnl.elementStrength = elements->strength;
      krnl.stride_elementStrength = ElementsDistance;
      krnl.referenceStress = elements->referenceStress;
      krnl.stride_referenceStress = ElementsDistance;
      const StepCounts counts{.checked = steps + 2 * layer.size(),
                              .yielded = steps + 3 * layer.size()};
      correctBatch<Cfg>(
          krnl, oneMinusIntegratingFactor, *global, layer, hysteresisKey, counts, runtime);
    }
  } else if constexpr (!std::is_void_v<kernel::gpu_plConvertToNodal<Cfg>>) {
    if (!table.contains(key)) {
      return;
    }
    auto& entry = layer.getConditionalTable()[key];
    // the batch holds only the cells with plasticity, by their number in the layer
    auto* batch = entry.get<unsigned>(inner_keys::Indices::Id::Cells);
    const unsigned* cells = batch->getDeviceDataPtr();
    const std::size_t numElements = batch->getSize();

    // the number of nodes is that of the plasticity point set and need not be the number of basis
    // functions; buffers and kernels take it from QStressNodal
    static_assert(tensor::QStressNodal<Cfg>::Shape[multisim::BasisDim<Cfg>] ==
                      tensor::v<Cfg>::Shape[0],
                  "nodal stresses and Vandermonde matrix must have the same number of nodes");
    static_assert(tensor::Q<Cfg>::Shape[multisim::BasisDim<Cfg>] == tensor::v<Cfg>::Shape[1],
                  "modal dofs and Vandermonde matrix must have the same number of basis functions");
    // (the code generators that need the chain refuse porous and attenuating solids anyway, by
    // their other kernels)
    static_assert(model::roleExtent(model::MaterialOf<Cfg>::PrimaryGroups,
                                    model::FaceRole::ExtraTraction) == 0,
                  "the chain of kernels leaves the pressure in the pores out");
    static_assert(model::PlasticityData<Cfg>::Mechanisms == 0,
                  "the chain of kernels leaves the memory variables out");

    auto* stream = runtime.stream();
    const auto* plasticity = layer.var<LTSPlasticity::Plasticity>(Cfg(), OnDevice);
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
PlasticityEstimate Plasticity<Cfg>::metrics(Executor executor, bool hysteresis) {
  if constexpr (model::MaterialOf<Cfg>::SupportsPlasticity) {
    const auto host = hysteresis ? estimateOf<kernel::plasticityHysteresis<Cfg>>()
                                 : estimateOf<kernel::plasticity<Cfg>>();
    if (executor == Executor::Host) {
      return host;
    }
#ifdef ACL_DEVICE
    if constexpr (!std::is_void_v<kernel::gpu_plasticity<Cfg>>) {
      const auto device = hysteresis ? estimateOf<kernel::gpu_plasticityHysteresis<Cfg>>()
                                     : estimateOf<kernel::gpu_plasticity<Cfg>>();
      return {.cell = host.cell.runAs(device.cell),
              .check = host.check.runAs(device.check),
              .yield = host.yield.runAs(device.yield)};
    } else {
      // the chain checks the nodes of every cell; its kernels convert the stress to the nodes and
      // back, and what it does at the nodes themselves is written by hand
      using ToNodal = kernel::plConvertToNodal<Cfg>;
      using ToModal = kernel::plConvertToModal<Cfg>;
      const auto check = host.check - PerformanceEstimate::fromKernel<ToNodal>();
      const auto yield = host.yield - PerformanceEstimate::fromKernel<ToModal>();
      return {.cell = check + SEISSOL_KERNEL_ESTIMATE(ToNodal, kernel::gpu_plConvertToNodal<Cfg>)(),
              .check = {},
              .yield =
                  yield + SEISSOL_KERNEL_ESTIMATE(ToModal, kernel::gpu_plConvertToModal<Cfg>)()};
    }
#endif
    return host;
  } else {
    return {};
  }
}

template <typename Cfg>
bool Plasticity<Cfg>::supportsHysteresis(Executor executor) {
  if (executor == Executor::Host) {
    return !std::is_void_v<kernel::plasticityHysteresis<Cfg>>;
  }
  return !std::is_void_v<kernel::gpu_plasticityHysteresis<Cfg>>;
}

#define SEISSOL_INSTANTIATE(Cfg) template class Plasticity<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
