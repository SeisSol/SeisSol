// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "SpongeRecorder.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Kernels/BatchRecorders/Recorders.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/Sponge/Solver/Storage.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <vector>

namespace seissol::recording {

namespace {

/// Records the batches of the sponge of a layer of the configuration `Cfg`.
template <typename Cfg>
class SpongeRecorder : public AbstractRecorder {
  public:
  using real = Real<Cfg>;

  void record(LTS::Layer& layer) override {
    setUpContext(layer);

    std::vector<real*> dofsPtrs;
    std::vector<real*> ratePtrs;
    const auto* cellInformation = layer.var<LTS::CellInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      if (!cellInformation[cell].spongeEnabled) {
        continue;
      }
      auto data = layer.cellRef<Cfg>(cell, initializer::AllocationPlace::Device);
      dofsPtrs.push_back(static_cast<real*>(data.template get<LTS::Dofs>()));
      ratePtrs.push_back(static_cast<real*>(data.template get<LTSSponge::Rate>()));
    }
    if (dofsPtrs.empty()) {
      return;
    }

    const ConditionalKey key(*KernelNames::Sponge);
    checkKey(key);
    auto& entry = (*currentTable_)[key];
    entry.set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    entry.set(inner_keys::Wp::Id::SpongeRate, ratePtrs);
    if constexpr (kernels::size<tensor::Qane<Cfg>>() > 0) {
      std::vector<real*> dofsAnePtrs;
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        if (cellInformation[cell].spongeEnabled) {
          auto data = layer.cellRef<Cfg>(cell, initializer::AllocationPlace::Device);
          dofsAnePtrs.push_back(static_cast<real*>(data.template get<LTS::DofsAne>()));
        }
      }
      entry.set(inner_keys::Wp::Id::DofsAne, dofsAnePtrs);
    }
  }
};

} // namespace

} // namespace seissol::recording

namespace seissol::kernels {

void recordSponge(LTS::Storage& cells) {
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { recording::SpongeRecorder<decltype(cfg)>().record(layer); });
  }
}

} // namespace seissol::kernels
