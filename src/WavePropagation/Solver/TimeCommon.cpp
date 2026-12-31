// SPDX-FileCopyrightText: 2016 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Alexander Breuer
// SPDX-FileContributor: Carsten Uphoff

#include "TimeCommon.h"

#include "Config.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Marker.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/LtsSetup.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/CellData.h"
#include "WavePropagation/Solver/ConfigBoundary.h"
#include "WavePropagation/Solver/Solver.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <array>
#include <cassert>
#include <cstddef>
#include <cstdint>

#ifdef ACL_DEVICE
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#endif

#ifndef ACL_DEVICE
#include <utils/logger.h>
#endif

#ifndef NDEBUG
#include "Alignment.h"
#endif

namespace seissol::kernels {

#ifdef ACL_DEVICE
namespace {
/// the neighbors that take a larger time step, over the part of it the cell takes
recording::ConditionalKey evaluatedTracesKey() {
  using namespace seissol::recording;
  return ConditionalKey(*KernelNames::NeighborFlux, *ComputationKind::WithLtsDerivatives);
}
} // namespace
#endif
template <typename Cfg>
void TimeCommon<Cfg>::computeNeighborTraces(
    Time<Cfg>& time,
    const CellLocalInformation& cellInformation,
    const TimeCoefficients<Cfg>& subtimeCoeffs,
    std::size_t substep,
    const std::array<void*, Cell::NumFaces>& faceNeighbors,
    const std::array<CellDRMapping<Cfg>, Cell::NumFaces>& drMapping,
    const real* zeroTrace,
    const std::array<real*, Cell::NumFaces>& traceBuffers,
    std::array<const real*, Cell::NumFaces>& neighborTraces) {
  const auto& ltsSetup = cellInformation.ltsSetup;
  for (std::size_t face = 0; face < Cell::NumFaces; ++face) {
    if (FaultHandsTraction<Cfg> && cellInformation.faceTypes[face] == FaceType::DynamicRupture) {
      neighborTraces[face] = drMapping[face].tractionTrace;
    } else if (cellInformation.faceTypes[face] != FaceType::Regular) {
      neighborTraces[face] = zeroTrace;
    } else if (cellInformation.neighborConfigIds[face] != configIdOf<Cfg>() &&
               !traceCompatible(configIdOf<Cfg>(), cellInformation.neighborConfigIds[face])) {
      // a neighbor of another configuration: ConfigBoundary converts what it wrote
      continue;
    } else if (ltsSetup.neighborBuffer(face) != BufferType::Derivatives) {
      // the neighbor wrote the trace over the time step of the cell
      neighborTraces[face] =
          static_cast<const real*>(faceNeighbors[face]) +
          ltsSetup.neighborTraceIndex(face, substep) * SolverOf<Cfg>::FaceTraceSize;
    } else {
      // the neighbor takes a larger time step (see LtsSetup), and the traces of its time
      // derivatives are evaluated over the part of it the cell takes
      assert(!ltsSetup.neighborGTSRelation(face));
      assert(reinterpret_cast<uintptr_t>(traceBuffers[face]) % Vectorsize == 0);
      time.evaluateTrace(
          subtimeCoeffs, static_cast<const real*>(faceNeighbors[face]), traceBuffers[face]);
      neighborTraces[face] = traceBuffers[face];
    }
  }
}

template <typename Cfg>
void TimeCommon<Cfg>::computeBatchedNeighborTraces(
    SEISSOL_GPU_PARAM Time<Cfg>& time,
    SEISSOL_GPU_PARAM const TimeCoefficients<Cfg>& subtimeCoeffs,
    SEISSOL_GPU_PARAM recording::ConditionalTable& table,
    SEISSOL_GPU_PARAM void* stream) {
#ifdef ACL_DEVICE
  using namespace seissol::recording;
  const auto key = evaluatedTracesKey();
  if (table.contains(key)) {
    auto& entry = table[key];
    time.evaluateTraceBatched(
        subtimeCoeffs,
        const_cast<const real**>(
            entry.get<real*>(inner_keys::Wp::Id::FaceBuffer)->getDeviceDataPtr()),
        entry.get<real*>(inner_keys::Wp::Id::FaceTraceNeighbor)->getDeviceDataPtr(),
        entry.get<real*>(inner_keys::Wp::Id::FaceTraceNeighbor)->getSize(),
        stream);
  }
#else
  logError() << "No GPU implementation provided";
#endif
}

template <typename Cfg>
bool TimeCommon<Cfg>::hasBatchedNeighborTraces(
    SEISSOL_GPU_PARAM const recording::ConditionalTable& table) {
#ifdef ACL_DEVICE
  return table.contains(evaluatedTracesKey());
#else
  return false;
#endif
}

#define SEISSOL_INSTANTIATE(Cfg) template struct TimeCommon<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

} // namespace seissol::kernels
