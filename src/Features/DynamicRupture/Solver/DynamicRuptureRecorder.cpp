// SPDX-FileCopyrightText: 2021 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRuptureRecorder.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Typedefs.h"
#include "GeneratedCode/tensor.h"

#include <array>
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

  real* idofsPlus = static_cast<real*>(
      currentLayer_->var<DynamicRupture::IdofsPlusOnDevice>(Cfg(), AllocationPlace::Device));
  real* idofsMinus = static_cast<real*>(
      currentLayer_->var<DynamicRupture::IdofsMinusOnDevice>(Cfg(), AllocationPlace::Device));

  DRGodunovData<Cfg>* godunovData =
      currentLayer_->var<DynamicRupture::GodunovData>(Cfg(), AllocationPlace::Device);
  const DRFaceInformation* faceInfo = currentLayer_->var<DynamicRupture::FaceInformation>();

  real* const* timeDerivativePlus =
      currentLayer_->var<DynamicRupture::TimeDerivativePlusDevice>(Cfg());
  real* const* timeDerivativeMinus =
      currentLayer_->var<DynamicRupture::TimeDerivativeMinusDevice>(Cfg());

  // (null for a run without further stress fields in the cells)
  auto* tractionOfFieldsPlus =
      currentLayer_->var<DynamicRupture::TractionOfFieldsPlus>(Cfg(), AllocationPlace::Device);
  auto* tractionOfFieldsMinus =
      currentLayer_->var<DynamicRupture::TractionOfFieldsMinus>(Cfg(), AllocationPlace::Device);

  const auto size = currentLayer_->size();
  if (size > 0) {
    std::array<std::vector<real*>[dr::misc::NumFaceRelations], *FaceId::Count>
        qInterpolatedMinusPtr {};
    std::array<std::vector<real*>[dr::misc::NumFaceRelations], *FaceId::Count> idofsMinusPtr {};
    std::array<std::vector<real*>[dr::misc::NumFaceRelations], *FaceId::Count> tInvTMinusPtr {};
    std::array<std::vector<real*>[dr::misc::NumFaceRelations], *FaceId::Count>
        timeDerivativeMinusPtrs {};
    std::array<std::vector<real*>[dr::misc::NumFaceRelations], *FaceId::Count>
        tractionOfFieldsPtrs {};

    const size_t idofsSize = tensor::Q<Cfg>::size();
    for (std::size_t faceId = 0; faceId < size; ++faceId) {
      const auto plusSide = faceInfo[faceId].plusSide;
      qInterpolatedMinusPtr[plusSide][0].push_back(&qInterpolatedPlus[faceId][0][0]);
      idofsMinusPtr[plusSide][0].push_back(&idofsPlus[faceId * idofsSize]);
      tInvTMinusPtr[plusSide][0].push_back((&godunovData[faceId])->dataTinvT);
      timeDerivativeMinusPtrs[plusSide][0].push_back(timeDerivativePlus[faceId]);

      const auto minusSide = faceInfo[faceId].minusSide;
      const auto faceRelation = faceInfo[faceId].faceRelation;
      qInterpolatedMinusPtr[minusSide][faceRelation].push_back(&qInterpolatedMinus[faceId][0][0]);
      idofsMinusPtr[minusSide][faceRelation].push_back(&idofsMinus[faceId * idofsSize]);
      tInvTMinusPtr[minusSide][faceRelation].push_back((&godunovData[faceId])->dataTinvT);
      timeDerivativeMinusPtrs[minusSide][faceRelation].push_back(timeDerivativeMinus[faceId]);

      if (tractionOfFieldsPlus != nullptr) {
        tractionOfFieldsPtrs[plusSide][0].push_back(&tractionOfFieldsPlus[faceId][0]);
        tractionOfFieldsPtrs[minusSide][faceRelation].push_back(&tractionOfFieldsMinus[faceId][0]);
      }
    }

    for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
      for (std::size_t faceRelation = 0; faceRelation < dr::misc::NumFaceRelations;
           ++faceRelation) {
        if (!qInterpolatedMinusPtr[side][faceRelation].empty()) {
          const ConditionalKey key(*KernelNames::DrSpaceMap, side, faceRelation);
          (*currentTable_)[key].set(inner_keys::Dr::Id::QInterpolatedMinus,
                                    qInterpolatedMinusPtr[side][faceRelation]);
          (*currentTable_)[key].set(inner_keys::Dr::Id::IdofsMinus,
                                    idofsMinusPtr[side][faceRelation]);
          (*currentTable_)[key].set(inner_keys::Dr::Id::TinvT, tInvTMinusPtr[side][faceRelation]);
          (*currentTable_)[key].set(inner_keys::Dr::Id::DerivativesMinus,
                                    timeDerivativeMinusPtrs[side][faceRelation]);
          if (tractionOfFieldsPlus != nullptr) {
            (*currentTable_)[key].set(inner_keys::Dr::Id::TractionOfFields,
                                      tractionOfFieldsPtrs[side][faceRelation]);
          }
        }
      }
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
      constexpr std::size_t IdofsSize = tensor::Q<Cfg>::size() * sizeof(Real<Cfg>);
      layer.setEntrySize<DynamicRupture::IdofsPlusOnDevice>(IdofsSize * layer.size());
      layer.setEntrySize<DynamicRupture::IdofsMinusOnDevice>(IdofsSize * layer.size());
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
