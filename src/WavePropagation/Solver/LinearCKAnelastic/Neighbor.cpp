// SPDX-FileCopyrightText: 2013 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#include "Neighbor.h"

#include "Alignment.h"
#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/CoupledCorrector.h"
#include "WavePropagation/Solver/FaceTraces.h"
#include "WavePropagation/Solver/StarOperands.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WeightAdjustment.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iterator>
#include <utility>

#ifdef ACL_DEVICE
#include "Core/Common/Offset.h"
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels::solver::linearckanelastic {

template <typename Cfg>
void Neighbor<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  correctorKrnlPrototype_.bindGlobals(*global.onHost);
  drKrnlPrototype_.bindGlobals(*global.onHost);
  coupledCorrector_.setGlobalData(global);
  weightAdjustment_.setGlobalData(global);

#ifdef ACL_DEVICE
  deviceCorrectorsKrnlPrototype_.bindGlobals(*global.onDevice);
  deviceDrKrnlPrototype_.bindGlobals(*global.onDevice);
#endif
}

template <typename Cfg>
void Neighbor<Cfg>::computeNeighborsIntegral(
    LTS::Ref<Cfg>& data,
    const std::array<const real*, Cell::NumFaces>& neighborTraces,
    const std::array<const real*, Cell::NumFaces>* coupledTraces) {
  // The corrector family is indexed by the face: a cell works in its own parametrisation of the
  // face and reads the neighbor's trace through the reflection of the face. The face orientation
  // index is not part of it, since the canonical vertex numbering pins it to zero on every interior
  // face (initializer::checkFaceOrientations).
  static_assert(std::size(seissol::kernel::faceCorrector<Cfg>::ExecutePtrs) == Cell::NumFaces);

  const auto& cellDrMapping = data.template get<LTS::DRMapping>();

  // alignment of the degrees of freedom
  assert((reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>())) % Vectorsize == 0);

  alignas(PagesizeStack) real qext[tensor::Qext<Cfg>::size()] = {};

  // a weight-adjusted cell collects what its faces lift in its flux buffer, which the local
  // integral started, and adds the inverse weight applied to it to the extended field once they
  // are all in (WeightAdjustable)
  const bool weightAdjusted =
      WeightAdjustable<Cfg> && data.template get<LTS::CellInformation>().weightAdjusted;
  real* fluxTarget = weightAdjusted ? data.template get<LTS::FluxBuffer>() : qext;

  kernel::faceCorrector<Cfg> correctorKrnl = correctorKrnlPrototype_;
  correctorKrnl.Qext = fluxTarget;
  kernels::applyFaceCorrectors<Cfg>(correctorKrnl, neighborTraces, data, coupledTraces);
  if (coupledTraces != nullptr) {
    coupledCorrector_.apply(data, *coupledTraces, [&](auto& krnl) { krnl.Qext = fluxTarget; });
  }

  // the flux the fault supplies on its faces
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (data.template get<LTS::CellInformation>().faceTypes[face] == FaceType::DynamicRupture) {
      assert((reinterpret_cast<uintptr_t>(cellDrMapping[face].godunov)) % Vectorsize == 0);

      dynamicRupture::kernel::nodalFlux<Cfg> drKrnl = drKrnlPrototype_;
      kernels::bindFaultFluxOperands<Cfg>(drKrnl, cellDrMapping[face].fluxSolver);
      drKrnl.QInterpolated = cellDrMapping[face].godunov;
      drKrnl.Qext = fluxTarget;
      drKrnl.execute(cellDrMapping[face].side, cellDrMapping[face].faceRelation);
    }
  }

  if (weightAdjusted) {
    weightAdjustment_.apply(data, [&](auto& krnl) { krnl.Qext = qext; });
  }

  kernel::neighbor<Cfg> nKrnl = nKrnlPrototype_;
  nKrnl.Qext = qext;
  nKrnl.Q = data.template get<LTS::Dofs>();
  nKrnl.Qane = data.template get<LTS::DofsAne>();
  nKrnl.w = data.template get<LTS::NeighboringIntegration>().specific.w;

  nKrnl.execute();
}

template <typename Cfg>
std::pair<PerformanceEstimate, PerformanceEstimate> Neighbor<Cfg>::metrics(
    const CellLocalInformation& cellInformation,
    const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const {

  PerformanceEstimate regular = kernels::faceCorrectorMetrics<Cfg>(cellInformation);
  PerformanceEstimate dr;

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      dr += SEISSOL_KERNEL_ESTIMATE(dynamicRupture::kernel::nodalFlux<Cfg>,
                                    dynamicRupture::kernel::gpu_nodalFlux<Cfg>)(
          cellDrMapping[face].side, cellDrMapping[face].faceRelation);
    }
  }

  regular += SEISSOL_KERNEL_ESTIMATE(kernel::neighbor<Cfg>, kernel::gpu_neighbor<Cfg>)();

  // legacy memory estimate
  std::uint64_t reals = 0;

  // 8 traces load, DOFs load, DOFs write
  reals += 2 * Cell::NumFaces * tensor::faceTrace<Cfg>::size() + 2 * tensor::Q<Cfg>::size() +
           2 * tensor::Qane<Cfg>::size();
  // relaxation load
  reals += tensor::w<Cfg>::size();

  regular.bytes = reals * sizeof(real);

  return {regular, dr};
}

template <typename Cfg>
void Neighbor<Cfg>::computeBatchedFaceCorrectors(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  {
    const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
    if (table.contains(key)) {
      auto& entry = table[key];
      device::DeviceInstance::instance().algorithms().setToValue(
          entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr(),
          static_cast<real>(0.0),
          tensor::Qext<Cfg>::Size,
          entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getSize(),
          runtime.stream());
    }
  }

  // the corrector of every face, into what the faces of the cells lift into (FluxTarget)
  coupledCorrector_.applyBatched(table, runtime, [](auto& krnl, auto& entry) {
    krnl.Qext = entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();
  });
  kernels::applyFaceCorrectorsBatched<Cfg>(
      deviceCorrectorsKrnlPrototype_, table, runtime, [](auto& krnl, auto& entry) {
        SEISSOL_BIND_BATCH(
            krnl,
            Qext,
            entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getBatchData(),
            0);
      });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
void Neighbor<Cfg>::computeBatchedFaultFluxes(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  // the flux the fault supplies on its faces: in each round for one face of a cell at the most (see
  // the NeighIntegrationRecorder), so its batches can run at the same time
  dynamicRupture::kernel::gpu_nodalFlux<Cfg> drKrnl = deviceDrKrnlPrototype_;
  for (std::size_t round = 0; round < Cell::NumFaces; ++round) {
    const auto keyOf = [&](std::size_t faceRelation) {
      return ConditionalKey(
          *KernelNames::NeighborFlux, *FaceKinds::DynamicRupture, round, faceRelation);
    };
    // only the face relations with cells get a branch, and so a node in a graph
    runtime.envMany(
        *DrFaceRelations::Count,
        [&](void* stream, std::size_t faceRelation) {
          const ConditionalKey key = keyOf(faceRelation);

          if (table.contains(key)) {
            auto& entry = table[key];

            const auto numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
            drKrnl.numElements = numElements;

            kernels::bindFaultFluxOperandsBatched<Cfg>(
                drKrnl,
                const_cast<const real**>(
                    entry.get<real*>(inner_keys::Wp::Id::FluxSolver)->getDeviceDataPtr()));
            drKrnl.QInterpolated = const_cast<const real**>(
                entry.get<real*>(inner_keys::Wp::Id::Godunov)->getDeviceDataPtr());
            drKrnl.Qext = entry.get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();

            // the lift keeps a temporary where the face carries it per point
            real* tmpMem = nullptr;
            if constexpr (seissol::dynamicRupture::kernel::gpu_nodalFlux<
                              Cfg>::TmpMaxMemRequiredInBytes > 0) {
              tmpMem = reinterpret_cast<real*>(device_.api().allocMemAsync(
                  seissol::dynamicRupture::kernel::gpu_nodalFlux<Cfg>::TmpMaxMemRequiredInBytes *
                      numElements,
                  stream));
              drKrnl.linearAllocator.initialize(tmpMem);
            }

            drKrnl.streamPtr = stream;
            (drKrnl.*
             seissol::dynamicRupture::kernel::gpu_nodalFlux<Cfg>::ExecutePtrs[faceRelation])();
            if (tmpMem != nullptr) {
              device_.api().freeMemAsync(reinterpret_cast<void*>(tmpMem), stream);
            }
          }
        },
        [&](std::size_t faceRelation) { return table.contains(keyOf(faceRelation)); });
  }

  // the weight-adjusted cells have all of their fluxes in their buffers now, and add the weight
  // applied to them to their extended fields, which are cleared above (WeightAdjustable)
  weightAdjustment_.applyBatched(table, runtime, [](auto& krnl, auto& entry) {
    krnl.Qext = entry.template get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr();
  });

  const ConditionalKey key(KernelNames::Time || KernelNames::Volume);
  if (table.contains(key)) {
    auto& entry = table[key];
    kernel::gpu_neighbor<Cfg> nKrnl = deviceNKrnlPrototype_;
    nKrnl.numElements = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getSize();
    nKrnl.Qext =
        const_cast<const real**>(entry.get<real*>(inner_keys::Wp::Id::DofsExt)->getDeviceDataPtr());
    nKrnl.Q = entry.get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
    nKrnl.Qane = entry.get<real*>(inner_keys::Wp::Id::DofsAne)->getDeviceDataPtr();
    nKrnl.w = const_cast<const real**>(
        entry.get<real*>(inner_keys::Wp::Id::LocalIntegrationData)->getDeviceDataPtr());
    nKrnl.extraOffset_w = SEISSOL_OFFSET(LocalIntegrationData<Cfg>, specific.w);

    SEISSOL_OFFSET_ASSERT(LocalIntegrationData<Cfg>, specific.w);

    nKrnl.streamPtr = runtime.stream();

    nKrnl.execute();
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

#define SEISSOL_INSTANTIATE(Cfg) template class Neighbor<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCKANELASTIC(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearckanelastic
