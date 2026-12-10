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

  real* const* timeDerivativePlus =
      currentLayer_->var<DynamicRupture::TimeDerivativePlusDevice>(Cfg());
  real* const* timeDerivativeMinus =
      currentLayer_->var<DynamicRupture::TimeDerivativeMinusDevice>(Cfg());

  const auto size = currentLayer_->size();
  if (size > 0) {
    // Both sides of every face at once: they write their traces in the same parametrisation of
    // the face, which one kernel reads for either.
    std::vector<real*> faceDerivativesPtrs;
    std::vector<real*> tracePtrs;
    std::vector<real*> qInterpolatedPtrs;
    std::vector<real*> tInvTPtrs;
    faceDerivativesPtrs.reserve(2 * size);
    tracePtrs.reserve(2 * size);
    qInterpolatedPtrs.reserve(2 * size);
    tInvTPtrs.reserve(2 * size);

    constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;
    for (std::size_t faceId = 0; faceId < size; ++faceId) {
      faceDerivativesPtrs.push_back(timeDerivativePlus[faceId]);
      tracePtrs.push_back(tracesScratch + 2 * faceId * TraceSize);
      qInterpolatedPtrs.push_back(&qInterpolatedPlus[faceId][0][0]);
      tInvTPtrs.push_back(godunovData[faceId].dataTinvT);

      faceDerivativesPtrs.push_back(timeDerivativeMinus[faceId]);
      tracePtrs.push_back(tracesScratch + (2 * faceId + 1) * TraceSize);
      qInterpolatedPtrs.push_back(&qInterpolatedMinus[faceId][0][0]);
      tInvTPtrs.push_back(godunovData[faceId].dataTinvT);
    }

    const ConditionalKey key(*KernelNames::DrSpaceMap);
    (*currentTable_)[key].set(inner_keys::Dr::Id::FaceDerivatives, faceDerivativesPtrs);
    (*currentTable_)[key].set(inner_keys::Dr::Id::Trace, tracePtrs);
    (*currentTable_)[key].set(inner_keys::Dr::Id::QInterpolated, qInterpolatedPtrs);
    (*currentTable_)[key].set(inner_keys::Dr::Id::TinvT, tInvTPtrs);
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
