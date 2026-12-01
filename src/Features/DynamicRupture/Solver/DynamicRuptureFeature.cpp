// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "DynamicRuptureFeature.h"

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/Real.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Run/Context.h"
#include "Features/DynamicRupture/Output/OutputManager.h"
#include "Features/DynamicRupture/Solver/DynamicRuptureRecorder.h"
#include "Features/DynamicRupture/Solver/FrictionLaws/FrictionSolver.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>

namespace seissol::dr {

DynamicRuptureFeature::DynamicRuptureFeature(
    RunContext& run,
    DynamicRupture::Storage& storage,
    const DynamicRupture& descriptor,
    std::size_t copyCount,
    GlobalDataStore& globalData,
    const friction_law::FrictionSolverFactory& frictionLaw,
    const friction_law::FrictionSolverFactory& frictionLawDevice,
    output::OutputManager* outputManager,
    double endTime)
    : storage_(storage), descriptor_(descriptor), copyCount_(copyCount),
      clusters_(run, storage, globalData, frictionLaw, frictionLawDevice, outputManager, endTime) {}

void DynamicRuptureFeature::recordBatches(LTS::Storage& /*cells*/) { recordFaceBatches(storage_); }

void DynamicRuptureFeature::registerCheckpoint(
    io::instance::checkpoint::CheckpointManager& checkpoint, LTS::Storage& cells) {
  // a face of the fault is identified by its plus side (see Faces), on every rank it is on
  checkpoint.registerTree(
      "dynrup", storage_, initializer::faceIdentifiers(cells, storage_, copyCount_));
  descriptor_.registerCheckpointVariables(checkpoint, storage_);
}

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
