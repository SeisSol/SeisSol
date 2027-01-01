// SPDX-FileCopyrightText: 2020 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityRecorder.h"

#include "Config.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Batch/ConditionalKey.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

template <typename Cfg>
void PlasticityRecorder<Cfg>::record(LTS::Layer& layer) {
  setUpContext(layer);

  real* qStressNodalScratch = static_cast<real*>(
      currentLayer_->var<LTSPlasticity::QStressNodalScratch>(Cfg(), AllocationPlace::Device));
  const auto size = currentLayer_->size();

  std::size_t psize = 0;
  for (std::size_t cell = 0; cell < size; ++cell) {
    const auto dataHost = currentLayer_->cellRef<Cfg>(cell);

    if (dataHost.template get<LTS::CellInformation>().plasticityEnabled) {
      ++psize;
    }
  }

  if (psize > 0) {
    std::vector<real*> dofsPtrs(psize, nullptr);
    std::vector<real*> pstrainsPtrs(psize, nullptr);
    std::vector<real*> initialLoadPtrs(psize, nullptr);
    std::vector<real*> qStressNodalPtrs(psize, nullptr);
    // the layer index of each plastic cell, for the per-cell LTSPlasticity::Plasticity data
    std::vector<unsigned> cellIndices(psize, 0);

    std::size_t pcell = 0;
    for (std::size_t cell = 0; cell < size; ++cell) {
      const auto dataHost = currentLayer_->cellRef<Cfg>(cell);
      auto data = currentLayer_->cellRef<Cfg>(cell, AllocationPlace::Device);

      if (dataHost.template get<LTS::CellInformation>().plasticityEnabled) {
        dofsPtrs[pcell] = static_cast<real*>(data.template get<LTS::Dofs>());
        pstrainsPtrs[pcell] = static_cast<real*>(data.template get<LTSPlasticity::PStrain>());
        initialLoadPtrs[pcell] =
            static_cast<real*>(data.template get<LTSPlasticity::Plasticity>().initialLoading);
        qStressNodalPtrs[pcell] = qStressNodalScratch + pcell * tensor::QStressNodal<Cfg>::size();
        cellIndices[pcell] = static_cast<unsigned>(cell);
        ++pcell;
      }
    }

    const ConditionalKey key(*KernelNames::Plasticity);
    checkKey(key);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::NodalStressTensor, qStressNodalPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Pstrains, pstrainsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::InitialLoad, initialLoadPtrs);
    (*currentTable_)[key].set(inner_keys::Indices::Id::Cells, cellIndices);
  }
}

#define SEISSOL_INSTANTIATE(Cfg) template class seissol::recording::PlasticityRecorder<Cfg>;
SEISSOL_FOR_EACH_CONFIG(SEISSOL_INSTANTIATE)
#undef SEISSOL_INSTANTIATE

namespace seissol::kernels {

void sizePlasticityScratchpads(LTS::Storage& cells) {
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      const auto* cellInformation = layer.var<LTS::CellInformation>();
      std::size_t plasticCells = 0;
      for (std::size_t cell = 0; cell < layer.size(); ++cell) {
        if (cellInformation[cell].plasticityEnabled) {
          ++plasticCells;
        }
      }
      layer.setEntrySize<LTSPlasticity::FlagScratch>(plasticCells * sizeof(unsigned));
      layer.setEntrySize<LTSPlasticity::QStressNodalScratch>(
          plasticCells * tensor::QStressNodal<Cfg>::Size * sizeof(Real<Cfg>));
    });
  }
}

void recordPlasticity(LTS::Storage& cells) {
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config,
                   [&](auto cfg) { recording::PlasticityRecorder<decltype(cfg)>().record(layer); });
  }
}

} // namespace seissol::kernels
