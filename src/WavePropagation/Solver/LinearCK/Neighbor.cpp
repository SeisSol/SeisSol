// SPDX-FileCopyrightText: 2013 SeisSol Group
// SPDX-FileCopyrightText: 2014-2015 Intel Corporation
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Alexander Heinecke (Intel Corp.)

#include "WavePropagation/Solver/LinearCK/Neighbor.h"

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
#include <iterator>
#include <utility>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/BatchData.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

namespace seissol::kernels::solver::linearck {

template <typename Cfg>
void Neighbor<Cfg>::setGlobalData(const CompoundGlobalData<Cfg>& global) {
  correctorKrnlPrototype_.bindGlobals(*global.onHost);
  drKrnlPrototype_.bindGlobals(*global.onHost);
  coupledCorrector_.setGlobalData(global);
  weightAdjustment_.setGlobalData(global);

#ifdef ACL_DEVICE
  assert(global.onDevice != nullptr);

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
  static_assert(std::size(kernel::faceCorrector<Cfg>::ExecutePtrs) == Cell::NumFaces);

  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);
  const auto& cellDrMapping = data.template get<LTS::DRMapping>();

  // added to the DOFs once, for the reason given in Local::computeIntegral
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};

  // a weight-adjusted cell collects what its faces lift in its flux buffer, which the local
  // integral started, and applies the inverse weight once they are all in (WeightAdjustable)
  const bool weightAdjusted =
      WeightAdjustable<Cfg> && data.template get<LTS::CellInformation>().weightAdjusted;
  real* fluxTarget = weightAdjusted ? data.template get<LTS::FluxBuffer>() : update;

  kernel::faceCorrector<Cfg> correctorKrnl = correctorKrnlPrototype_;
  correctorKrnl.Q = fluxTarget;
  kernels::applyFaceCorrectors<Cfg>(correctorKrnl, neighborTraces, data, coupledTraces);
  if (coupledTraces != nullptr) {
    coupledCorrector_.apply(data, *coupledTraces, [&](auto& krnl) { krnl.Q = fluxTarget; });
  }

  // the flux the fault supplies on its faces
  for (std::size_t face = 0; face < Cell::NumFaces; face++) {
    if (data.template get<LTS::CellInformation>().faceTypes[face] == FaceType::DynamicRupture) {
      assert(reinterpret_cast<uintptr_t>(cellDrMapping[face].godunov) % Vectorsize == 0);

      dynamicRupture::kernel::nodalFlux<Cfg> drKrnl = drKrnlPrototype_;
      kernels::bindFaultFluxOperands<Cfg>(drKrnl, cellDrMapping[face].fluxSolver);
      drKrnl.QInterpolated = cellDrMapping[face].godunov;
      drKrnl.Q = fluxTarget;
      drKrnl.execute(cellDrMapping[face].side, cellDrMapping[face].faceRelation);
    }
  }

  real* dofs = data.template get<LTS::Dofs>();
  if (weightAdjusted) {
    weightAdjustment_.apply(data, [&](auto& krnl) { krnl.Q = update; });
  }
#pragma omp simd
  for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
    dofs[i] += update[i];
  }
}

template <typename Cfg>
void Neighbor<Cfg>::computeBatchedFaceCorrectors(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  // the corrector of every face, into what the faces of the cells lift into (FluxTarget)
  kernels::applyFaceCorrectorsBatched<Cfg>(
      deviceCorrectorsKrnlPrototype_, table, runtime, [](auto& krnl, auto& entry) {
        SEISSOL_BIND_BATCH(
            krnl, Q, entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getBatchData(), 0);
      });
  coupledCorrector_.applyBatched(table, runtime, [](auto& krnl, auto& entry) {
    krnl.Q = entry.template get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();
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
  static_assert(std::size(dynamicRupture::kernel::gpu_nodalFlux<Cfg>::ExecutePtrs) ==
                *seissol::recording::DrFaceRelations::Count);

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
            drKrnl.Q = entry.get<real*>(inner_keys::Wp::Id::FluxTarget)->getDeviceDataPtr();

            real* tmpMem = reinterpret_cast<real*>(device_.api().allocMemAsync(
                seissol::dynamicRupture::kernel::gpu_nodalFlux<Cfg>::TmpMaxMemRequiredInBytes *
                    numElements,
                stream));
            drKrnl.linearAllocator.initialize(tmpMem);

            drKrnl.streamPtr = stream;
            (drKrnl.*
             seissol::dynamicRupture::kernel::gpu_nodalFlux<Cfg>::ExecutePtrs[faceRelation])();
            device_.api().freeMemAsync(reinterpret_cast<void*>(tmpMem), stream);
          }
        },
        [&](std::size_t faceRelation) { return table.contains(keyOf(faceRelation)); });
  }

  // the weight-adjusted cells have all of their fluxes in their buffers now (WeightAdjustable)
  weightAdjustment_.applyBatched(table, runtime, [](auto& krnl, auto& entry) {
    krnl.Q = entry.template get<real*>(inner_keys::Wp::Id::Dofs)->getDeviceDataPtr();
  });
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
std::pair<PerformanceEstimate, PerformanceEstimate> Neighbor<Cfg>::metrics(
    const CellLocalInformation& cellInformation,
    const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const {
  PerformanceEstimate neigh = kernels::faceCorrectorMetrics<Cfg>(cellInformation);
  PerformanceEstimate neighDR;

  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      neighDR += SEISSOL_KERNEL_ESTIMATE(dynamicRupture::kernel::nodalFlux<Cfg>,
                                         dynamicRupture::kernel::gpu_nodalFlux<Cfg>)(
          cellDrMapping[face].side, cellDrMapping[face].faceRelation);
    }
  }

  // legacy memory estimate
  std::uint64_t reals = 0;

  // 8 traces load, DOFs load, DOFs write
  reals += 2 * Cell::NumFaces * tensor::faceTrace<Cfg>::size() + 2 * tensor::Q<Cfg>::size();

  neigh.bytes = reals * sizeof(real);

  return {neigh, neighDR};
}

#define SEISSOL_INSTANTIATE(Cfg) template class Neighbor<Cfg>;
SEISSOL_FOR_EACH_CONFIG_LINEARCK(SEISSOL_INSTANTIATE)
SEISSOL_FOR_EACH_CONFIG_STP(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels::solver::linearck
