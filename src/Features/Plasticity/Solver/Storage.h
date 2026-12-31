// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_STORAGE_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_STORAGE_H_

#include "Alignment.h"
#include "Core/Common/Real.h"
#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/LTSTree.h"
#include "Core/Memory/Tree/Layer.h"
#include "Core/Parallel/Helper.h"
#include "Features/Plasticity/Physics/Hysteresis.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "GeneratedCode/tensor.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace seissol {

/**
 * The data of the plasticity in the storage of the cells (see LTS), which the plasticity adds there
 * itself (see addTo()).
 */
struct LTSPlasticity {
  /// The plastic strain of a cell and, behind it, its accumulated plastic strain (eta), nodal.
  template <typename Cfg>
  using PStrainArray =
      Real<Cfg>[tensor::QStressNodal<Cfg>::size() + tensor::QEtaNodal<Cfg>::size()];

  /// The parameters of the plasticity of a cell.
  struct Plasticity : public initializer::VariantVariable<model::PlasticityData> {};
  /// The plastic strain of a cell (see PStrainArray); it is part of the checkpoints.
  struct PStrain : public initializer::VariantVariable<PStrainArray> {};
  /// The place of a cell with hysteresis among those of its layer (see LTSHysteresis), counted from
  /// one; zero for the other cells. On the host only.
  struct HysteresisSlot : public initializer::Variable<std::uint32_t> {};

  /// Whether each of the plastic cells of a layer yields in the step; on the device only.
  struct FlagScratch : public initializer::Scratchpad<unsigned> {};
  /// The nodal stresses of the plastic cells of a layer in a correction; on the device only.
  struct QStressNodalScratch : public initializer::VariantScratchpad<Real> {};

  /// Adds the data to the storage of the cells; without plasticity, for no layer.
  static void addTo(LTS::Storage& storage, bool plasticity);

  /// The data to checkpoint, if there is plasticity.
  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                          LTS::Storage& storage);
};

/**
 * The cells with hysteresis (see model::HysteresisData) in a storage of their own: with the layers
 * of the storage of the cells (see LTS), and in the order the cells have there. The stresses of
 * their elements take several times the memory of all else that a cell keeps.
 */
struct LTSHysteresis {
  using Storage = initializer::Storage;
  using Layer = initializer::Layer;

  /// The number of the cell in its layer of the storage of the cells; on the host only.
  struct Cell : public initializer::Variable<std::uint32_t> {};
  /// The stresses that the elements of the cell bear; they are part of the checkpoints.
  struct Stresses : public initializer::VariantVariable<model::ElementStresses> {};
  /// The elements of the cell.
  struct Elements : public initializer::VariantVariable<model::HysteresisData> {};

  /// Adds the data to `storage`, and gives it the layers of `cells`, without cells so far.
  static void addTo(Storage& storage, const LTS::Storage& cells);

  /// Lays out the cells `cellsOfLayer` of `cells` in `storage`: those of each layer (by its color)
  /// by their numbers there, in increasing order. Notes their places in `cells` (see
  /// LTSPlasticity::HysteresisSlot).
  static void layoutCells(Storage& storage,
                          LTS::Storage& cells,
                          const std::vector<std::vector<std::uint32_t>>& cellsOfLayer);

  /// Registers `storage` and the data to checkpoint; a cell is identified by its global id and its
  /// copy, of the `copyCount` copies of the cells.
  static void registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                          Storage& storage,
                                          const LTS::Storage& cells,
                                          std::size_t copyCount);
};

} // namespace seissol

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_STORAGE_H_
