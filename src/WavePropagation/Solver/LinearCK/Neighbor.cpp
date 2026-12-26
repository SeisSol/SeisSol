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
#include "Core/Kernels/Operands.h"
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
#include "WavePropagation/Solver/FaultFluxes.h"
#include "WavePropagation/Solver/Storage.h"
#include "WavePropagation/Solver/WeightAdjustment.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <utility>

#ifdef ACL_DEVICE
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
    const std::array<const real*, Cell::NumFaces>* coupledTraces,
    double timeStepWidth) {
  // The corrector family is indexed by the face: a cell works in its own parametrisation of the
  // face and reads the neighbor's trace through the reflection of the face. The face orientation
  // index is not part of it, since the canonical vertex numbering pins it to zero on every interior
  // face (initializer::checkFaceOrientations).
  static_assert(std::size(kernel::faceCorrector<Cfg>::ExecutePtrs) == Cell::NumFaces);

  assert(reinterpret_cast<uintptr_t>(data.template get<LTS::Dofs>()) % Vectorsize == 0);

  // added to the DOFs once, for the reason given in Local::computeIntegral
  alignas(Alignment) real update[tensor::Q<Cfg>::size()]{};

  // a weight-adjusted cell collects what its faces lift in its flux buffer, which the local
  // integral started, and applies the inverse weight once they are all in (WeightAdjustable)
  const bool weightAdjusted =
      WeightAdjustable<Cfg> && data.template get<LTS::CellInformation>().weightAdjusted;
  const auto target =
      kernels::operand<tensor::Q>(weightAdjusted ? data.template get<LTS::FluxBuffer>() : update);

  kernels::applyFaceCorrectors<Cfg>(
      correctorKrnlPrototype_, target, neighborTraces, data, coupledTraces);
  if (coupledTraces != nullptr) {
    coupledCorrector_.apply(data, *coupledTraces, timeStepWidth, target);
  }
  // the flux the fault supplies on its faces
  kernels::applyFaultFluxes<Cfg>(drKrnlPrototype_, target, data);

  if (weightAdjusted) {
    weightAdjustment_.apply(data, kernels::operand<tensor::Q>(update));
  }
  real* dofs = data.template get<LTS::Dofs>();
#pragma omp simd
  for (std::size_t i = 0; i < tensor::Q<Cfg>::size(); ++i) {
    dofs[i] += update[i];
  }
}

template <typename Cfg>
void Neighbor<Cfg>::computeBatchedNeighborsIntegral(
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM seissol::parallel::runtime::StreamRuntime& runtime,
    SEISSOL_GPU_PARAM double timeStepWidth) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;

  // the corrector of every face, into what the faces of the cells lift into (FluxTarget)
  const auto target = kernels::operand<tensor::Q>(inner_keys::Wp::Id::FluxTarget);
  kernels::applyFaceCorrectorsBatched<Cfg>(deviceCorrectorsKrnlPrototype_, target, table, runtime);
  coupledCorrector_.applyBatched(table, runtime, timeStepWidth, target);
  // the flux the fault supplies on its faces
  kernels::applyFaultFluxesBatched<Cfg>(deviceDrKrnlPrototype_, target, table, runtime);

  // the weight-adjusted cells have all of their fluxes in their buffers now (WeightAdjustable)
  weightAdjustment_.applyBatched(
      table, runtime, kernels::operand<tensor::Q>(inner_keys::Wp::Id::Dofs));
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
std::pair<PerformanceEstimate, PerformanceEstimate> Neighbor<Cfg>::metrics(
    const CellLocalInformation& cellInformation,
    const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& cellDrMapping) const {
  PerformanceEstimate neigh = kernels::faceCorrectorMetrics<Cfg>(cellInformation, true);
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
