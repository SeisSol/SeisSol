// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "EquilibriumRecorder.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/Equilibrium/Solver/Storage.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <vector>

namespace seissol::recording {

namespace {

/// Records the batches of the equilibrium of a layer of the configuration `Cfg`.
template <typename Cfg>
class EquilibriumRecorder : public AbstractRecorder {
  public:
  using real = Real<Cfg>;

  void record(LTS::Layer& layer) override {
    setUpContext(layer);
    if (layer.size() == 0) {
      return;
    }
    std::vector<real*> dofsPtrs;
    std::vector<real*> ratePtrs;
    dofsPtrs.reserve(layer.size());
    ratePtrs.reserve(layer.size());
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      auto data = layer.cellRef<Cfg>(cell, initializer::AllocationPlace::Device);
      dofsPtrs.push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
      ratePtrs.push_back(static_cast<real*>(data.template get<LTSEquilibrium::Rate>()));
    }

    const ConditionalKey key(*KernelNames::Equilibrium);
    checkKey(key);
    auto& entry = (*currentTable_)[key];
    entry.set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    entry.set(inner_keys::Wp::Id::EquilibriumRate, ratePtrs);
  }
};

} // namespace

} // namespace seissol::recording

namespace seissol::equilibrium {

void recordEquilibrium(LTS::Storage& cells) {
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      recording::EquilibriumRecorder<decltype(cfg)>().record(layer);
    });
  }
}

} // namespace seissol::equilibrium
