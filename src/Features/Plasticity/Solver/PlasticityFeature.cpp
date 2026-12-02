// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "PlasticityFeature.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/Plasticity/PlasticityParameters.h"
#include "Features/Plasticity/Solver/PlasticityRecorder.h"
#include "Features/Plasticity/Solver/PlasticityStage.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>
#include <memory>
#include <utility>

namespace seissol::kernels {

PlasticityFeature::PlasticityFeature(RunContext& run,
                                     initializer::parameters::PlasticityParameters parameters,
                                     GlobalDataStore& globalData,
                                     LTS::Storage& cells,
                                     const geometry::MeshReader& mesh)
    : run_(run), parameters_(std::move(parameters)), globalData_(globalData),
      moment_(cells, mesh, parameters_.enabled) {}

void PlasticityFeature::addStorage(LTS::Storage& cells) {
  LTSPlasticity::addTo(cells, parameters_.enabled);
}

void PlasticityFeature::addStages(seissol::solver::TimeManager& timeManager, LTS::Storage& cells) {
  if (!parameters_.enabled) {
    return;
  }
  for (auto& layer : cells.leaves(Ghost)) {
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      timeManager.addCellStage(
          layer.id(),
          std::make_unique<PlasticityStage<Cfg>>(
              run_.flopCounter(), parameters_.tv, globalData_.get<Cfg>(), layer));
    });
  }
}

void PlasticityFeature::sizeScratchpads(LTS::Storage& cells) {
  if (parameters_.enabled) {
    sizePlasticityScratchpads(cells);
  }
}

void PlasticityFeature::recordBatches(LTS::Storage& cells) {
  if (parameters_.enabled) {
    recordPlasticity(cells);
  }
}

void PlasticityFeature::registerCheckpoint(io::instance::checkpoint::CheckpointManager& checkpoint,
                                           LTS::Storage& cells) {
  LTSPlasticity::registerCheckpointVariables(checkpoint, cells);
}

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
