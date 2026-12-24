// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRuptureRecorder.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <cstddef>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

template <typename Cfg>
void DynamicRuptureRecorder<Cfg>::record(DynamicRupture::Layer& layer) {
  setUpContext(layer);
  recordSpaceInterpolation();
}

template <typename Cfg>
void DynamicRuptureRecorder<Cfg>::recordSpaceInterpolation() {
  auto* qInterpolatedPlus =
      currentLayer_->var<DynamicRupture::QInterpolatedPlus>(Cfg(), AllocationPlace::Device);
  auto* qInterpolatedMinus =
      currentLayer_->var<DynamicRupture::QInterpolatedMinus>(Cfg(), AllocationPlace::Device);
  real* tracesScratch = static_cast<real*>(
      currentLayer_->var<DynamicRupture::TracesOnDevice>(Cfg(), AllocationPlace::Device));

  DRGodunovData<Cfg>* godunovData =
      currentLayer_->var<DynamicRupture::GodunovData>(Cfg(), AllocationPlace::Device);

  // of cells in the configuration of the face: a device has no kernels for the faults between two
  // configurations (see dr::faultConvertible)
  void* const* timeDerivativePlus = currentLayer_->var<DynamicRupture::TimeDerivativePlusDevice>();
  void* const* timeDerivativeMinus =
      currentLayer_->var<DynamicRupture::TimeDerivativeMinusDevice>();

  const auto size = currentLayer_->size();
  if (size > 0) {
    // A batch per side of every face: a side writes its traces in its own parametrisation of the
    // face, which the kernel of the side reads (see DynamicRupture::batchedSpaceTimeInterpolation).
    constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;
    for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
      void* const* timeDerivatives = side == 0 ? timeDerivativePlus : timeDerivativeMinus;
      std::vector<real*> faceDerivativesPtrs(size);
      std::vector<real*> tracePtrs(size);
      std::vector<real*> qInterpolatedPtrs(size);
      std::vector<real*> tInvTPtrs(size);
      for (std::size_t faceId = 0; faceId < size; ++faceId) {
        faceDerivativesPtrs[faceId] = static_cast<real*>(timeDerivatives[faceId]);
        tracePtrs[faceId] = tracesScratch + (2 * faceId + side) * TraceSize;
        qInterpolatedPtrs[faceId] =
            side == 0 ? &qInterpolatedPlus[faceId][0][0] : &qInterpolatedMinus[faceId][0][0];
        tInvTPtrs[faceId] = godunovData[faceId].dataTinvT;
      }

      const ConditionalKey key(*KernelNames::DrSpaceMap, *ComputationKind::None, side);
      (*currentTable_)[key].set(inner_keys::Dr::Id::FaceDerivatives, faceDerivativesPtrs);
      (*currentTable_)[key].set(inner_keys::Dr::Id::Trace, tracePtrs);
      (*currentTable_)[key].set(inner_keys::Dr::Id::QInterpolated, qInterpolatedPtrs);
      (*currentTable_)[key].set(inner_keys::Dr::Id::TinvT, tInvTPtrs);
    }
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class seissol::recording::DynamicRuptureRecorder<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

namespace seissol::dr {

void sizeFaceScratchpads(DynamicRupture::Storage& faces) {
  for (auto& layer : faces.leaves()) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      // the trace of each side at one point in time, two per face
      constexpr std::size_t TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize * sizeof(Real<Cfg>);
      layer.setEntrySize<DynamicRupture::TracesOnDevice>(2 * TraceSize * layer.size());
    });
  }
}

void recordFaceBatches(DynamicRupture::Storage& faces) {
  for (auto& layer : faces.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      recording::DynamicRuptureRecorder<decltype(cfg)>().record(layer);
    });
  }
}

} // namespace seissol::dr
