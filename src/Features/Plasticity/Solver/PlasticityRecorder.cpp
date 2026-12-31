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
#include "GeneratedCode/kernel.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/Storage.h"

#include <cassert>
#include <cstddef>
#include <type_traits>
#include <vector>
#include <yateto.h>

using namespace seissol::initializer;
using namespace seissol::recording;

namespace {

// Whether the device corrects the cells by a chain of kernels, which hand each other the nodal
// stresses, and find the data of a cell through tables of pointers; otherwise by a single kernel,
// which finds them by the number of the cell (see Plasticity::computePlasticityBatched).
template <typename Cfg>
constexpr bool RunsChain = !std::is_void_v<seissol::kernel::gpu_plConvertToNodal<Cfg>>;

} // namespace

template <typename Cfg>
void PlasticityRecorder<Cfg>::record(LTS::Layer& layer) {
  setUpContext(layer);

  // the number of each cell with plasticity in the layer; those of the cells with hysteresis in a
  // batch of their own, in the order of their slots (see LTSHysteresis::layoutCells)
  std::vector<unsigned> cellIndices;
  std::vector<unsigned> withHysteresis;
  for (std::size_t cell = 0; cell < currentLayer_->size(); ++cell) {
    const auto dataHost = currentLayer_->cellRef<Cfg>(cell);
    if (dataHost.template get<LTS::CellInformation>().plasticityEnabled) {
      const auto slot = dataHost.template get<LTSPlasticity::HysteresisSlot>();
      (slot > 0 ? withHysteresis : cellIndices).push_back(static_cast<unsigned>(cell));
      assert(slot == 0 || slot == withHysteresis.size());
    }
  }
  if (!withHysteresis.empty()) {
    const ConditionalKey key(*KernelNames::PlasticityHysteresis);
    checkKey(key);
    (*currentTable_)[key].set(inner_keys::Indices::Id::Cells, withHysteresis);
  }
  if (cellIndices.empty()) {
    return;
  }

  const ConditionalKey key(*KernelNames::Plasticity);
  checkKey(key);
  (*currentTable_)[key].set(inner_keys::Indices::Id::Cells, cellIndices);

  if constexpr (RunsChain<Cfg>) {
    real* qStressNodalScratch = static_cast<real*>(
        currentLayer_->var<LTSPlasticity::QStressNodalScratch>(Cfg(), AllocationPlace::Device));

    const auto psize = cellIndices.size();
    std::vector<real*> dofsPtrs(psize, nullptr);
    std::vector<real*> pstrainsPtrs(psize, nullptr);
    std::vector<real*> initialLoadPtrs(psize, nullptr);
    std::vector<real*> qStressNodalPtrs(psize, nullptr);
    for (std::size_t pcell = 0; pcell < psize; ++pcell) {
      auto data = currentLayer_->cellRef<Cfg>(cellIndices[pcell], AllocationPlace::Device);
      dofsPtrs[pcell] = static_cast<real*>(data.template get<LTS::Dofs>());
      pstrainsPtrs[pcell] = static_cast<real*>(data.template get<LTSPlasticity::PStrain>());
      initialLoadPtrs[pcell] =
          static_cast<real*>(data.template get<LTSPlasticity::Plasticity>().initialLoading);
      qStressNodalPtrs[pcell] = qStressNodalScratch + pcell * tensor::QStressNodal<Cfg>::size();
    }

    (*currentTable_)[key].set(inner_keys::Wp::Id::Dofs, dofsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::NodalStressTensor, qStressNodalPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::Pstrains, pstrainsPtrs);
    (*currentTable_)[key].set(inner_keys::Wp::Id::InitialLoad, initialLoadPtrs);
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
        if (RunsChain<Cfg> && cellInformation[cell].plasticityEnabled) {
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
