// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_COUPLEDCORRECTOR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_COUPLEDCORRECTOR_H_

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/EncodedConstants.h"
#include "WavePropagation/Physics/Common.h"
#endif

namespace seissol::kernels {

/**
 * The correctors of the faces of the cells of the configuration `Cfg`, a companion or a damaged
 * solid, towards a medium of another kind (TakesCorrector).
 *
 * The operands of the regular corrector of a companion only know neighbors that its own quantities
 * can state (applyFaceCorrectors), and the flux of a damaged solid is no matrix of its state, so
 * such a face takes another one. It reads the trace of the cell and the one of the neighbor, in the
 * quantities of the neighbor (ConfigBoundary), at the points of the face as the interface variables
 * of either side, and the matrices the face keeps there (CouplingLayout) make the state at the face
 * of both; next to a damaged solid, less its background stress over the interval of the traces.
 *
 * What the state lifts carries no material in a companion, so that it goes into the flux buffer of
 * the cell, which is weight-adjusted (weightAdjustedTowards). A damaged solid transports its strain
 * and has its density in the matrices: there it goes where the other faces of the cell lift into.
 *
 * A class of its own, so that a build without the kernels never instantiates what names their
 * operands.
 */
template <bool Enabled, typename Cfg>
class CoupledCorrector {
  public:
  using real = Real<Cfg>;
  using KernelT = kernel::coupledCorrector<Cfg>;
#ifdef ACL_DEVICE
  using DeviceKernelT = kernel::gpu_coupledCorrector<Cfg>;
#endif

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    devicePrototype_.bindGlobals(*global.onDevice);
#endif
  }

  void bindGlobals(const GlobalData<Cfg>& global) { prototype_.bindGlobals(global); }

  /// Lifts the flux of the faces of a cell whose neighbor has its trace in `coupledTraces` (null
  /// for the other faces), over the interval of the length `interval` of the cell; `bindTarget`
  /// hands the kernel what the faces of the cell lift into.
  template <typename BindT>
  void apply(LTS::Ref<Cfg>& data,
             const std::array<const real*, Cell::NumFaces>& coupledTraces,
             double interval,
             const BindT& bindTarget) const {
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (coupledTraces[face] == nullptr) {
        continue;
      }
      std::size_t family = 0;
      [[maybe_unused]] const bool coupled =
          coupledFace<Cfg>(data.template get<LTS::CellInformation>(), face, &family);
      assert(coupled);
      apply(face,
            family,
            data.template get<LTS::FaceTraces>()[face],
            coupledTraces[face],
            data.template get<LTS::Coupling>()[face],
            interval,
            bindTarget);
    }
  }

  /// The same for the face `face` alone, towards a neighbor of the family `family`: from the trace
  /// `faceTrace` of the cell, the one of the neighbor `coupledTrace` and what the face keeps
  /// (`coupling`, see CouplingLayout).
  template <typename BindT>
  void apply(std::size_t face,
             std::size_t family,
             const real* faceTrace,
             const real* coupledTrace,
             const real* coupling,
             double interval,
             const BindT& bindTarget) const {
    using Layout = CouplingLayout<Cfg>;
    assert(coupling != nullptr);
    KernelT krnl = prototype_;
    bindTarget(krnl);
    krnl.faceTrace = faceTrace;
    krnl.coupledTrace(family) = coupledTrace;
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      krnl.faceNormal(d) = coupling + Layout::NormalOffset + d * Layout::NormalStride;
    }
    krnl.couplingOwn = coupling + Layout::OwnOffset;
    krnl.couplingNeighbor(family) = coupling + Layout::NeighborOffset;
    if constexpr (HasBackground<KernelT>) {
      if (Layout::background(family)) {
        krnl.couplingBackground = coupling + Layout::backgroundOffset(family);
        krnl.interval = static_cast<real>(interval);
      }
    }
    krnl.execute(face, family);
  }

  /// The same as apply for the cells of a layer, by the batches the recorder noted
  /// (recording::NeighIntegrationRecorder); `bindTarget` hands the kernel what the cells of a batch
  /// lift into from its entry.
  template <typename BindT>
  void applyBatched(SEISSOL_GPU_PARAM recording::ConditionalTable& table,
                    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime,
                    SEISSOL_GPU_PARAM double interval,
                    SEISSOL_GPU_PARAM const BindT& bindTarget) const {
#ifdef ACL_DEVICE
    using namespace seissol::recording;
    using Layout = CouplingLayout<Cfg>;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      for (std::size_t family = 0; family < model::FamilyCount; ++family) {
        const auto key = configboundary::correctorKey(face, family);
        if (!table.contains(key)) {
          continue;
        }
        auto& entry = table[key];
        const auto pointers = [&](auto id) {
          return const_cast<const real**>(entry.template get<real*>(id)->getDeviceDataPtr());
        };
        const auto numElements =
            entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getSize();
        DeviceKernelT krnl = devicePrototype_;
        krnl.numElements = numElements;
        bindTarget(krnl, entry);
        krnl.faceTrace = pointers(inner_keys::Wp::Id::FaceTrace);
        krnl.coupledTrace(family) = pointers(inner_keys::Wp::Id::FaceTraceNeighbor);
        const auto** coupling = pointers(inner_keys::Wp::Id::Coupling);
        for (std::size_t d = 0; d < Cell::Dim; ++d) {
          krnl.faceNormal(d) = coupling;
          krnl.extraOffset_faceNormal(d) = Layout::NormalOffset + d * Layout::NormalStride;
        }
        krnl.couplingOwn = coupling;
        krnl.extraOffset_couplingOwn = Layout::OwnOffset;
        krnl.couplingNeighbor(family) = coupling;
        krnl.extraOffset_couplingNeighbor(family) = Layout::NeighborOffset;
        if constexpr (HasBackground<DeviceKernelT>) {
          if (Layout::background(family)) {
            krnl.couplingBackground = coupling;
            krnl.extraOffset_couplingBackground = Layout::backgroundOffset(family);
            krnl.interval = static_cast<real>(interval);
          }
        }
        auto tmpMem = runtime.memoryHandle<real>(
            (DeviceKernelT::TmpMaxMemRequiredInBytes * numElements) / sizeof(real));
        krnl.linearAllocator.initialize(tmpMem.get());
        krnl.streamPtr = runtime.stream();
        krnl.execute(face, family);
      }
    }
#endif
  }

  /// What the corrector of the face `face` towards a neighbor of the family `family` costs.
  [[nodiscard]] static PerformanceEstimate metrics(std::size_t face, std::size_t family) {
    return PerformanceEstimate::fromKernel<KernelT>(face, family);
  }

  private:
  /// Whether some face of the cells takes the background stress of a damaged solid off.
  template <typename Kernel>
  static constexpr bool HasBackground = requires(Kernel& krnl) { krnl.couplingBackground; };

  KernelT prototype_;
#ifdef ACL_DEVICE
  DeviceKernelT devicePrototype_;
#endif
};

template <typename Cfg>
class CoupledCorrector<false, Cfg> {
  public:
  using real = Real<Cfg>;

  void setGlobalData(const CompoundGlobalData<Cfg>& /*global*/) {}
  template <typename BindT>
  void apply(LTS::Ref<Cfg>& /*data*/,
             const std::array<const real*, Cell::NumFaces>& /*coupledTraces*/,
             double /*interval*/,
             const BindT& /*bindTarget*/) const {}
  template <typename BindT>
  void applyBatched(recording::ConditionalTable& /*table*/,
                    parallel::runtime::StreamRuntime& /*runtime*/,
                    double /*interval*/,
                    const BindT& /*bindTarget*/) const {}
  [[nodiscard]] static PerformanceEstimate metrics(std::size_t /*face*/, std::size_t /*family*/) {
    return {};
  }
};

/// The one of the configuration `Cfg` in this build.
template <typename Cfg>
using CoupledCorrectorT = CoupledCorrector<HasCoupledCorrector<Cfg>, Cfg>;

/// What the correctors of the faces of a cell with the information `cellInformation` cost. Both
/// sides of a face cost the same. A face towards a medium of another kind takes a corrector of its
/// own in a companion and in a damaged solid (CoupledCorrector), and elsewhere the regular one
/// twice: for the trace of the cell and for the converted one of the neighbor
/// (applyFaceCorrectors). So does a face whose flux has a part in the trace of the cell alone
/// (CellLocalInformation::ownTraceFluxes). A fault face takes the regular one where
/// `correctsFaultFaces` says so (kernels:: CorrectsFaultFaces of the solver).
template <typename Cfg>
PerformanceEstimate faceCorrectorMetrics(const CellLocalInformation& cellInformation,
                                         bool correctsFaultFaces) {
  PerformanceEstimate estimate;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    const auto faceType = cellInformation.faceTypes[face];
    if (!appliesFaceCorrector<Cfg>(faceType) ||
        (faceType == FaceType::DynamicRupture && !correctsFaultFaces)) {
      continue;
    }
    std::size_t family = 0;
    const bool coupled = coupledFace<Cfg>(cellInformation, face, &family);
    if (coupled && CoupledCorrectors<Cfg>) {
      estimate += CoupledCorrectorT<Cfg>::metrics(face, family);
    } else {
      estimate +=
          PerformanceEstimate::fromKernel<kernel::faceCorrector<Cfg>>(face) *
          static_cast<std::uint64_t>(coupled || cellInformation.hasOwnTraceFlux(face) ? 2 : 1);
    }
  }
  return estimate;
}

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_COUPLEDCORRECTOR_H_
