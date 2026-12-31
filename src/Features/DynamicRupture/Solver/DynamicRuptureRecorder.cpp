// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRuptureRecorder.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/FaultConfigBoundary.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/SolverSelector.h"

#include <algorithm>
#include <cstddef>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

template <typename Cfg>
void DynamicRuptureRecorder<Cfg>::record(DynamicRupture::Layer& layer) {
  setUpContext(layer);
  if (FaultHandsTraction<Cfg>) {
    recordFaultLoad();
    recordTractionTraces();
  } else {
    recordSpaceInterpolation();
  }
}

template <typename Cfg>
void DynamicRuptureRecorder<Cfg>::recordFaultLoad() {
  auto* godunovData =
      currentLayer_->var<DynamicRupture::GodunovData>(Cfg(), AllocationPlace::Device);
  auto* faultLoad = currentLayer_->var<DynamicRupture::FaultLoad>(Cfg(), AllocationPlace::Device);
  void* const* timeDerivativePlus = currentLayer_->var<DynamicRupture::TimeDerivativePlusDevice>();
  void* const* timeDerivativeMinus =
      currentLayer_->var<DynamicRupture::TimeDerivativeMinusDevice>();
  const auto* faceInformation = currentLayer_->var<DynamicRupture::FaceInformation>();

  // the faces between two cells of this configuration; those with a side in another one are in
  // batches of their own (kernels::FaultConfigBoundary)
  std::vector<real*> derivativesPlusPtrs;
  std::vector<real*> derivativesMinusPtrs;
  std::vector<real*> loadMatricesPtrs;
  std::vector<real*> faultLoadPtrs;
  for (std::size_t face = 0; face < currentLayer_->size(); ++face) {
    if (std::ranges::any_of(faceInformation[face].sideConfigs,
                            [](ConfigId config) { return config != configIdOf<Cfg>(); })) {
      continue;
    }
    derivativesPlusPtrs.push_back(static_cast<real*>(timeDerivativePlus[face]));
    derivativesMinusPtrs.push_back(static_cast<real*>(timeDerivativeMinus[face]));
    loadMatricesPtrs.push_back(&godunovData[face].loadMatrices[0][0]);
    faultLoadPtrs.push_back(&faultLoad[face][0][0]);
  }
  if (faultLoadPtrs.empty()) {
    return;
  }

  auto& batch = (*currentTable_)[ConditionalKey(*KernelNames::DrSpaceMap)];
  batch.set(inner_keys::Dr::Id::DerivativesPlus, derivativesPlusPtrs);
  batch.set(inner_keys::Dr::Id::DerivativesMinus, derivativesMinusPtrs);
  batch.set(inner_keys::Dr::Id::LoadMatrices, loadMatricesPtrs);
  batch.set(inner_keys::Dr::Id::FaultLoad, faultLoadPtrs);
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

  void* const* timeDerivativePlus = currentLayer_->var<DynamicRupture::TimeDerivativePlusDevice>();
  void* const* timeDerivativeMinus =
      currentLayer_->var<DynamicRupture::TimeDerivativeMinusDevice>();
  const auto* faceInformation = currentLayer_->var<DynamicRupture::FaceInformation>();

  // A batch per side of the faces: a side writes its traces in its own parametrisation of the face,
  // which the kernel of the side reads (see DynamicRupture::batchedSpaceTimeInterpolation). Those
  // of the cells in another configuration are in batches of their own
  // (kernels::FaultConfigBoundary).
  constexpr auto TraceSize = kernels::SolverOf<Cfg>::FaceTraceSize;
  for (std::size_t side = 0; side < dr::misc::NumFaceRelations; ++side) {
    void* const* timeDerivatives = side == 0 ? timeDerivativePlus : timeDerivativeMinus;
    std::vector<real*> faceDerivativesPtrs;
    std::vector<real*> tracePtrs;
    std::vector<real*> qInterpolatedPtrs;
    std::vector<real*> tInvTPtrs;
    for (std::size_t faceId = 0; faceId < currentLayer_->size(); ++faceId) {
      if (faceInformation[faceId].sideConfigs[side] != configIdOf<Cfg>()) {
        continue;
      }
      faceDerivativesPtrs.push_back(static_cast<real*>(timeDerivatives[faceId]));
      tracePtrs.push_back(tracesScratch + (2 * faceId + side) * TraceSize);
      qInterpolatedPtrs.push_back(side == 0 ? &qInterpolatedPlus[faceId][0][0]
                                            : &qInterpolatedMinus[faceId][0][0]);
      tInvTPtrs.push_back(godunovData[faceId].dataTinvT);
    }
    if (faceDerivativesPtrs.empty()) {
      continue;
    }

    const ConditionalKey key(*KernelNames::DrSpaceMap, *ComputationKind::None, side);
    (*currentTable_)[key].set(inner_keys::Dr::Id::FaceDerivatives, faceDerivativesPtrs);
    (*currentTable_)[key].set(inner_keys::Dr::Id::Trace, tracePtrs);
    (*currentTable_)[key].set(inner_keys::Dr::Id::QInterpolated, qInterpolatedPtrs);
    (*currentTable_)[key].set(inner_keys::Dr::Id::TinvT, tInvTPtrs);
  }
}

template <typename Cfg>
void DynamicRuptureRecorder<Cfg>::recordTractionTraces() {
  const auto size = currentLayer_->size();
  if (size == 0) {
    return;
  }
  auto* godunovData =
      currentLayer_->var<DynamicRupture::GodunovData>(Cfg(), AllocationPlace::Device);
  auto* imposedTraction =
      currentLayer_->var<DynamicRupture::ImposedTraction>(Cfg(), AllocationPlace::Device);
  auto* tractionTraces =
      currentLayer_->var<DynamicRupture::TractionTraces>(Cfg(), AllocationPlace::Device);

  // all faces of the layer
  std::vector<real*> tInvTPtrs(size);
  std::vector<real*> imposedTractionPtrs(size);
  std::vector<real*> tractionTracePtrs(size);
  for (std::size_t face = 0; face < size; ++face) {
    tInvTPtrs[face] = godunovData[face].dataTinvT;
    imposedTractionPtrs[face] = &imposedTraction[face][0];
    tractionTracePtrs[face] = &tractionTraces[face][0][0];
  }

  auto& batch = (*currentTable_)[ConditionalKey(*KernelNames::DrTraction)];
  batch.set(inner_keys::Dr::Id::TinvT, tInvTPtrs);
  batch.set(inner_keys::Dr::Id::ImposedTraction, imposedTractionPtrs);
  batch.set(inner_keys::Dr::Id::TractionTraces, tractionTracePtrs);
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
      layer.setEntrySize<DynamicRupture::SidesOnDevice>(
          kernels::FaultConfigBoundary<Cfg>::scratchBytes(layer));
    });
  }
}

void recordFaceBatches(DynamicRupture::Storage& faces, FaultSides::Storage& sides) {
  for (auto& layer : faces.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      recording::DynamicRuptureRecorder<Cfg>().record(layer);
      kernels::FaultConfigBoundary<Cfg>::record(layer, sides);
    });
  }
}

} // namespace seissol::dr
