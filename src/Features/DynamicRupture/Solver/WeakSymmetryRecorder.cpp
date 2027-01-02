// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WeakSymmetryRecorder.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "WavePropagation/Solver/Storage.h"

#include <array>
#include <cstddef>
#include <vector>

namespace seissol::dr {

namespace {

/// The data of the cells of a batch.
template <typename RealT>
struct CellBatch {
  std::vector<RealT*> dofs;
  std::vector<RealT*> saved;
  std::vector<RealT*> amplitudes;
  std::vector<RealT*> misfits;
  std::vector<RealT*> matrices;

  /// Records the batch as `key` in `table`, and returns its entry there; null for an empty one.
  recording::BatchTable* setTo(recording::ConditionalTable& table,
                               const recording::ConditionalKey& key) {
    if (dofs.empty()) {
      return nullptr;
    }
    auto& entry = table[key];
    entry.set(recording::inner_keys::Wp::Id::Dofs, dofs);
    entry.set(WeakSymmetryBatches::Saved, saved);
    entry.set(WeakSymmetryBatches::Amplitudes, amplitudes);
    entry.set(WeakSymmetryBatches::Misfits, misfits);
    entry.set(WeakSymmetryBatches::Matrices, matrices);
    return &entry;
  }
};

template <typename Cfg>
void recordLayer(LTS::Layer& cells, LTSWeakSymmetry::Layer& fields) {
  using real = Real<Cfg>;
  using Ids = recording::inner_keys::Wp::Id;
  constexpr auto Place = initializer::AllocationPlace::Device;
  if (fields.size() == 0) {
    return;
  }
  auto& table = cells.getConditionalTable();

  // the integral of the prediction over its time step, where the wave propagation has put it
  const auto& integralOfCell = table
                                   .at(recording::ConditionalKey(recording::KernelNames::Time ||
                                                                 recording::KernelNames::Volume))
                                   .template get<real*>(Ids::Idofs)
                                   ->getHostData();
  auto* const* derivativesOfCell = cells.var<LTS::DerivativesDevice>(Cfg());
  const auto* facesOfCell = cells.var<LTS::DRMappingDevice>(Cfg());
  auto* dofsOfCell = cells.var<LTS::Dofs>(Cfg(), Place);

  const auto* owners = fields.var<LTSWeakSymmetry::Owner>();
  auto* saved = fields.var<LTSWeakSymmetry::Saved>(Cfg(), Place);
  auto* amplitudes = fields.var<LTSWeakSymmetry::Amplitudes>(Cfg(), Place);
  auto* misfits = fields.var<LTSWeakSymmetry::Misfits>(Cfg(), Place);
  auto* matrices = fields.var<LTSWeakSymmetry::Matrices>(Cfg(), Place);

  struct Batch : public CellBatch<real> {
    // of the prediction
    std::vector<real*> integrals;
    std::vector<real*> derivatives;
    // of the correction: what the friction imposes on the side of the cell
    std::vector<real*> imposed;
  };
  // (in vectors: NVHPC 24.9 fails with an internal error at a value-initialized array of batches)
  std::vector<Batch> predictions(Cell::NumFaces);
  std::vector<std::array<Batch, misc::NumFaceRelations>> corrections(Cell::NumFaces);

  for (std::size_t place = 0; place < fields.size(); ++place) {
    const auto cell = owners[place].cell;
    const auto side = owners[place].side;
    const auto& face = facesOfCell[cell][side];
    auto& prediction = predictions[side];
    auto& correction = corrections[side][face.faceRelation];
    for (auto* batch : {&prediction, &correction}) {
      batch->dofs.push_back(static_cast<real*>(dofsOfCell[cell]));
      batch->saved.push_back(static_cast<real*>(saved[place]));
      batch->amplitudes.push_back(static_cast<real*>(amplitudes[place]));
      batch->misfits.push_back(static_cast<real*>(misfits[place]));
      batch->matrices.push_back(reinterpret_cast<real*>(&matrices[place]));
    }
    prediction.integrals.push_back(integralOfCell[cell]);
    prediction.derivatives.push_back(derivativesOfCell[cell]);
    correction.imposed.push_back(face.godunov);
  }

  for (std::size_t side = 0; side < Cell::NumFaces; ++side) {
    auto& prediction = predictions[side];
    if (auto* entry = prediction.setTo(
            table, recording::ConditionalKey(*WeakSymmetryBatches::Prediction, side));
        entry != nullptr) {
      entry->set(Ids::Idofs, prediction.integrals);
      entry->set(Ids::Derivatives, prediction.derivatives);
    }
    for (std::size_t relation = 0; relation < misc::NumFaceRelations; ++relation) {
      auto& correction = corrections[side][relation];
      if (auto* entry = correction.setTo(
              table, recording::ConditionalKey(*WeakSymmetryBatches::Correction, side, relation));
          entry != nullptr) {
        entry->set(Ids::Godunov, correction.imposed);
      }
    }
  }
}

} // namespace

void recordWeakSymmetry(LTS::Storage& cells, LTSWeakSymmetry::Storage& fields) {
  for (auto& layer : fields.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      if constexpr (LTSWeakSymmetry::Available<Cfg>) {
        recordLayer<Cfg>(cells.layer(layer.id()), layer);
      }
    });
  }
}

} // namespace seissol::dr
