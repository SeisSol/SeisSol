// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_WEAKSYMMETRYFEATURE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_WEAKSYMMETRYFEATURE_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/GlobalDataStore.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Run/Context.h"
#include "Core/TimeStepping/Compute/PredictionShift.h"
#include "Core/TimeStepping/Feature.h"
#include "Features/DynamicRupture/DRParameters.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "WavePropagation/Output/DofSync.h"

#include <cstddef>

namespace seissol::dr {

/**
 * The weak symmetry of the stress in the cells at the faults as a feature of a run, if its
 * parameters ask for it (FaultStressSymmetry::Weak): these cells in a storage of their own with
 * what they have beyond the others (see LTSWeakSymmetry), and a cell stage per cluster that works
 * on them (see makeWeakSymmetryStage()). It follows the feature of the dynamic rupture, whose faces
 * it completes. The amplitudes of the fields shift the prediction of these cells.
 */
class WeakSymmetryFeature : public solver::Feature, public solver::PredictionShift {
  public:
  /// For the cells next to the faces `faces` of the faults, which hold `copyCount` copies of the
  /// faces of the mesh for the simulations of the run `run`; `dofSync` takes the amplitudes of the
  /// fields to the outputs of the other ranks.
  WeakSymmetryFeature(RunContext& run,
                      const seissol::initializer::parameters::DRParameters& parameters,
                      DynamicRupture::Storage& faces,
                      writer::DofSync& dofSync,
                      std::size_t copyCount,
                      GlobalDataStore& globalData);

  [[nodiscard]] const char* name() const override { return "weak symmetry at the faults"; }

  void addStorage(LTS::Storage& cells) override;

  /// the amplitudes of the fields, which the faces of the faults read
  [[nodiscard]] std::size_t valuesBehindDerivatives(ConfigId config) const override;

  /// lays out the cells with the fields in their storage
  void layoutCells(LTS::Storage& cells) override;

  void addStages(solver::TimeManager& timeManager, LTS::Storage& cells) override;

  /// the matrices of these cells and of the faces next to them, also those for the strength if it
  /// corrects the normal stress, and what the outputs take from these cells
  void initModel(const geometry::MeshReader& mesh,
                 LTS::Storage& cells,
                 const LTS::Backmap& backmap) override;

  void recordBatches(LTS::Storage& cells) override;

  void synchronizeTo(seissol::initializer::AllocationPlace place, void* stream) override;

  /// the amplitudes of the fields, in a tree of their own
  void registerCheckpoint(io::instance::checkpoint::CheckpointManager& checkpoint,
                          LTS::Storage& cells) override;

  [[nodiscard]] void* unknownsOf(const LTS::Storage& cells,
                                 const seissol::initializer::StoragePosition& position,
                                 seissol::initializer::AllocationPlace place) override;

  [[nodiscard]] std::size_t unknownCount(ConfigId config) const override;

  void shiftOf(const LTS::Storage& cells,
               const seissol::initializer::StoragePosition& position,
               const void* unknowns,
               void* shift) override;

  private:
  RunContext& run_;
  bool enabled_;
  bool correctsStrength_;
  DynamicRupture::Storage& faces_;
  writer::DofSync& dofSync_;
  std::size_t copyCount_;
  GlobalDataStore& globalData_;
  LTSWeakSymmetry::Storage fields_;
};

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_WEAKSYMMETRYFEATURE_H_
