// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTLIFT_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTLIFT_H_

#include "Alignment.h"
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
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"

#include <Device/device.h>
#include <iterator>
#endif

namespace seissol::kernels {

/// Lifts the flux of the state that the friction law imposes on the faces of faults into the cells
/// of the configuration `Cfg`, where the fault does not hand them the traction as the trace of a
/// neighbor, which the correctors of the faces apply (FaultHandsTraction). A class of its own, so
/// that a build without the kernels never instantiates what names their operands.
template <bool Enabled, typename Cfg>
class FaultLift {
  public:
  using real = Real<Cfg>;
  using KernelT = dynamicRupture::kernel::nodalFlux<Cfg>;
#ifdef ACL_DEVICE
  using DeviceKernelT = dynamicRupture::kernel::gpu_nodalFlux<Cfg>;
#endif

  void setGlobalData(const CompoundGlobalData<Cfg>& global) {
    prototype_.bindGlobals(*global.onHost);
#ifdef ACL_DEVICE
    devicePrototype_.bindGlobals(*global.onDevice);
#endif
  }

  /// `bindTarget` hands the kernel the field that the faces of the cell lift into.
  template <typename BindT>
  void apply(LTS::Ref<Cfg>& data, const BindT& bindTarget) const {
    const auto& cellDrMapping = data.template get<LTS::DRMapping>();
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (data.template get<LTS::CellInformation>().faceTypes[face] == FaceType::DynamicRupture) {
        assert(reinterpret_cast<uintptr_t>(cellDrMapping[face].godunov) % Vectorsize == 0);

        KernelT krnl = prototype_;
        kernels::bindFaultFluxOperands<Cfg>(krnl, cellDrMapping[face].fluxSolver);
        krnl.QInterpolated = cellDrMapping[face].godunov;
        bindTarget(krnl);
        krnl.execute(cellDrMapping[face].side, cellDrMapping[face].faceRelation);
      }
    }
  }

  /// The same for the cells of a layer on the device; `bindTarget` hands the kernel the fields from
  /// the entry of a batch.
  template <typename BindT>
  void applyBatched(SEISSOL_GPU_PARAM recording::ConditionalTable& table,
                    SEISSOL_GPU_PARAM parallel::runtime::StreamRuntime& runtime,
                    SEISSOL_GPU_PARAM const BindT& bindTarget) const {
#ifdef ACL_DEVICE
    using namespace seissol::recording;
    static_assert(std::size(DeviceKernelT::ExecutePtrs) == *DrFaceRelations::Count);

    // the face relations of one face are different cells
    DeviceKernelT krnl = devicePrototype_;
    auto& api = device::DeviceInstance::instance().api();
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      // the side is the minor index here, cf. the NeighIntegrationRecorder
      const auto keyOf = [&](std::size_t i) {
        return ConditionalKey(*KernelNames::NeighborFlux,
                              *FaceKinds::DynamicRupture,
                              face,
                              face + Cell::NumFaces * i);
      };
      // only the face relations with cells get a branch, and so a node in a graph
      runtime.envMany(
          *DrFaceRelations::PerFace,
          [&](void* stream, std::size_t i) {
            const auto faceRelation = face + Cell::NumFaces * i;
            const ConditionalKey key = keyOf(i);

            if (table.contains(key)) {
              auto& entry = table[key];

              const auto numElements =
                  entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
              krnl.numElements = numElements;

              kernels::bindFaultFluxOperandsBatched<Cfg>(
                  krnl,
                  const_cast<const real**>(
                      entry.template get<real*>(inner_keys::Wp::Id::FluxSolver)
                          ->getDeviceDataPtr()));
              krnl.QInterpolated = const_cast<const real**>(
                  entry.template get<real*>(inner_keys::Wp::Id::Godunov)->getDeviceDataPtr());
              bindTarget(krnl, entry);

              // the lift keeps a temporary where the face carries it per point
              real* tmpMem = nullptr;
              if constexpr (DeviceKernelT::TmpMaxMemRequiredInBytes > 0) {
                tmpMem = reinterpret_cast<real*>(api.allocMemAsync(
                    DeviceKernelT::TmpMaxMemRequiredInBytes * numElements, stream));
                krnl.linearAllocator.initialize(tmpMem);
              }

              krnl.streamPtr = stream;
              (krnl.*DeviceKernelT::ExecutePtrs[faceRelation])();
              if (tmpMem != nullptr) {
                api.freeMemAsync(reinterpret_cast<void*>(tmpMem), stream);
              }
            }
          },
          [&](std::size_t i) { return table.contains(keyOf(i)); });
    }
#endif
  }

  /// what a cell with these faces takes
  [[nodiscard]] static PerformanceEstimate
      metrics(const CellLocalInformation& cellInformation,
              const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) {
    PerformanceEstimate estimate;
    for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
      if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
        estimate += SEISSOL_KERNEL_ESTIMATE(KernelT, DeviceKernelT)(
            cellDrMapping[face].side, cellDrMapping[face].faceRelation);
      }
    }
    return estimate;
  }

  private:
  KernelT prototype_;
#ifdef ACL_DEVICE
  DeviceKernelT devicePrototype_;
#endif
};

template <typename Cfg>
class FaultLift<false, Cfg> {
  public:
  void setGlobalData(const CompoundGlobalData<Cfg>& /*global*/) {}
  template <typename BindT>
  void apply(LTS::Ref<Cfg>& /*data*/, const BindT& /*bindTarget*/) const {}
  template <typename BindT>
  void applyBatched(recording::ConditionalTable& /*table*/,
                    parallel::runtime::StreamRuntime& /*runtime*/,
                    const BindT& /*bindTarget*/) const {}
  [[nodiscard]] static PerformanceEstimate
      metrics(const CellLocalInformation& /*cellInformation*/,
              const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& /*cellDrMapping*/) {
    return {};
  }
};

/// The one of the configuration `Cfg` in this build.
template <typename Cfg>
using FaultLiftT = FaultLift<!FaultHandsTraction<Cfg>, Cfg>;

} // namespace seissol::kernels

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_FAULTLIFT_H_
