// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "WeakSymmetryFeature.h"

#include "Core/Common/BasicTypedefs.h"
#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Common/ConfigValue.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/CellLocalInformation.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/MPI.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/TimeManager.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Misc.h"
#include "Features/DynamicRupture/Setup/StrengthCorrection.h"
#include "Features/DynamicRupture/Setup/StrengthCorrectionMatrices.h"
#include "Features/DynamicRupture/Setup/WeakSymmetryMatrices.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryRecorder.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "WavePropagation/Output/DofSync.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <mpi.h>
#include <utils/logger.h>

namespace seissol::dr {

namespace {

/// The number of faces of a cell that are on a fault.
std::size_t faultFaceCount(const CellLocalInformation& cell) {
  return std::ranges::count(cell.faceTypes, FaceType::DynamicRupture);
}

} // namespace

WeakSymmetryFeature::WeakSymmetryFeature(
    RunContext& run,
    const seissol::initializer::parameters::DRParameters& parameters,
    DynamicRupture::Storage& faces,
    writer::DofSync& dofSync,
    std::size_t copyCount,
    GlobalDataStore& globalData)
    : run_(run), enabled_(parameters.isDynamicRuptureEnabled &&
                          parameters.faultStressSymmetry ==
                              seissol::initializer::parameters::FaultStressSymmetry::Weak),
      correctsStrength_(enabled_ &&
                        parameters.strengthNormalStress == misc::StrengthNormalStress::Corrected),
      faces_(faces), dofSync_(dofSync), copyCount_(copyCount), globalData_(globalData) {}

void WeakSymmetryFeature::addStorage(LTS::Storage& cells) {
  LTSWeakSymmetry::addToCells(cells, enabled_);
}

std::size_t WeakSymmetryFeature::valuesBehindDerivatives(ConfigId config) const {
  if (!enabled_) {
    return 0;
  }
  return dispatchConfig(
      config, [](auto cfg) { return LTSWeakSymmetry::valuesBehindDerivatives<decltype(cfg)>(); });
}

void WeakSymmetryFeature::layoutCells(LTS::Storage& cells) {
  if (!enabled_) {
    return;
  }

  // the cells with the fields, those of them with a second face on a fault, and the cells at the
  // faults without the fields
  std::array<std::size_t, 3> counts{};
  for (const auto& layer : cells.leaves(Ghost)) {
    const auto config = layer.getIdentifier().config;
    const bool available =
        dispatchConfig(config, [](auto cfg) { return LTSWeakSymmetry::Available<decltype(cfg)>; });
    const bool correctable = dispatchConfig(config, [](auto cfg) {
      return decltype(cfg)::ConvergenceOrder >= StrengthCorrection::MinOrder;
    });
    const auto* information = layer.var<LTS::CellInformation>();
    for (std::size_t cell = 0; cell < layer.size(); ++cell) {
      const auto faces = faultFaceCount(information[cell]);
      if (faces == 0) {
        continue;
      }
      if (!available) {
        logError() << "The stress of the cells at the faults can be symmetric weakly "
                      "(faultStressSymmetry = 'weak') only in a solid without pores, and on a "
                      "device only if TensorForge has generated the kernels; not in the "
                      "configuration"
                   << configName(configValue(config)) << "of this build, in which a fault lies.";
      }
      if (correctsStrength_ && !correctable) {
        logError() << "The strength can leave out the normal stress that the cells at the faults "
                      "make up (strengthNormalStress = 'corrected') only from order"
                   << StrengthCorrection::MinOrder
                   << "on, since these cells tell too little of it below; not in the configuration"
                   << configName(configValue(config)) << "of this build, in which a fault lies.";
      }
      const bool hasFields = LTSWeakSymmetry::sideOf(information[cell]).has_value();
      counts[0] += hasFields ? 1 : 0;
      counts[1] += hasFields && faces > 1 ? 1 : 0;
      counts[2] += hasFields ? 0 : 1;
    }
  }
  Mpi::mpi.allreduceContainer(counts, MPI_SUM);
  logInfo() << "The stress of" << counts[0]
            << "cells at the faults is symmetric only weakly at one of their faces.";
  if (counts[1] > 0) {
    logInfo() << counts[1] << "of these cells have further faces on a fault, at which it is not.";
  }
  if (counts[2] > 0) {
    logInfo() << counts[2]
              << "cells at the faults have a free surface under gravity, and thus a symmetric "
                 "stress.";
  }

  LTSWeakSymmetry::addTo(fields_, cells);
  LTSWeakSymmetry::layoutCells(fields_, cells);
}

void WeakSymmetryFeature::addStages(solver::TimeManager& timeManager, LTS::Storage& cells) {
  if (!enabled_) {
    return;
  }
  for (auto& layer : fields_.leaves(Ghost)) {
    if (layer.size() == 0) {
      continue;
    }
    dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
      using Cfg = decltype(cfg);
      timeManager.addCellStage(
          layer.id(),
          makeWeakSymmetryStage<Cfg>(
              run_.flopCounter(), globalData_.get<Cfg>(), cells.layer(layer.id()), layer));
    });
  }
}

void WeakSymmetryFeature::initModel(const geometry::MeshReader& mesh,
                                    LTS::Storage& cells,
                                    const LTS::Backmap& /*backmap*/) {
  if (enabled_) {
    initializeWeakSymmetryMatrices(mesh, cells, fields_, faces_);
    if (correctsStrength_) {
      initializeStrengthCorrectionMatrices(mesh, faces_);
    }
    dofSync_.add<LTSWeakSymmetry::Amplitudes, LTSWeakSymmetry::AmplitudesHalo>(
        LTSWeakSymmetry::exchangedCells(dofSync_.layout(), cells), fields_);
  }
}

void WeakSymmetryFeature::recordBatches(LTS::Storage& cells) {
  if (enabled_) {
    recordWeakSymmetry(cells, fields_);
  }
}

void WeakSymmetryFeature::synchronizeTo(seissol::initializer::AllocationPlace place, void* stream) {
  if (enabled_) {
    fields_.synchronizeTo(place, stream);
  }
}

void WeakSymmetryFeature::registerCheckpoint(
    io::instance::checkpoint::CheckpointManager& checkpoint, LTS::Storage& cells) {
  if (enabled_) {
    LTSWeakSymmetry::registerCheckpointVariables(checkpoint, fields_, cells, copyCount_);
  }
}

void* WeakSymmetryFeature::unknownsOf(const LTS::Storage& cells,
                                      const seissol::initializer::StoragePosition& position,
                                      seissol::initializer::AllocationPlace place) {
  if (!enabled_) {
    return nullptr;
  }
  const auto slot = cells.lookup<LTSWeakSymmetry::Slot>(position);
  if (slot == 0) {
    return nullptr;
  }
  auto& layer = fields_.layer(position.color);
  return dispatchConfig(layer.getIdentifier().config, [&](auto cfg) -> void* {
    return layer.var<LTSWeakSymmetry::Amplitudes>(cfg, place)[slot - 1];
  });
}

std::size_t WeakSymmetryFeature::unknownCount(ConfigId config) const {
  return dispatchConfig(config,
                        [](auto cfg) { return LTSWeakSymmetry::amplitudeCount<decltype(cfg)>(); });
}

void WeakSymmetryFeature::shiftOf(const LTS::Storage& cells,
                                  const seissol::initializer::StoragePosition& position,
                                  const void* unknowns,
                                  void* shift) {
  const auto place = cells.lookup<LTSWeakSymmetry::Slot>(position) - 1;
  auto& layer = fields_.layer(position.color);
  dispatchConfig(layer.getIdentifier().config, [&](auto cfg) {
    using Cfg = decltype(cfg);
    predictionShift<Cfg>(globalData_.get<Cfg>(),
                         layer,
                         place,
                         static_cast<const Real<Cfg>*>(unknowns),
                         static_cast<Real<Cfg>*>(shift));
  });
}

} // namespace seissol::dr
