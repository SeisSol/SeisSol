// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_PREDICTIONSHIFT_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_PREDICTIONSHIFT_H_

#include "Core/Common/ConfigRegistry.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Backmap.h"
#include "Core/Memory/Tree/Layer.h"

#include <cstddef>

namespace seissol::solver {

/**
 * What a feature adds to the degrees of freedom of some cells for their prediction, and takes off
 * again from what the prediction gives, whatever the time in the step. In the clusters of the
 * cells, a stage of the feature does so (see DiscretizationStage); this is for whoever else
 * predicts a cell on the host, as the receivers do. The shift of a cell follows from unknowns that
 * the feature keeps of it. All values are in the reals of the configuration of the cell.
 */
class PredictionShift {
  public:
  PredictionShift() = default;
  virtual ~PredictionShift() = default;

  PredictionShift(const PredictionShift&) = delete;
  PredictionShift(PredictionShift&&) = delete;
  auto operator=(const PredictionShift&) = delete;
  auto operator=(PredictionShift&&) = delete;

  /// The unknowns that the shift of the cell at `position` of `cells` follows from, at `place` (the
  /// host, or the device); null for a cell whose prediction is not shifted.
  [[nodiscard]] virtual void* unknownsOf(const LTS::Storage& cells,
                                         const initializer::StoragePosition& position,
                                         initializer::AllocationPlace place) = 0;

  /// How many such unknowns a cell of the configuration `config` has.
  [[nodiscard]] virtual std::size_t unknownCount(ConfigId config) const = 0;

  /// Sets `shift` to the shift of the cell at `position` of `cells` for the values `unknowns` of
  /// its unknowns, with the layout of the degrees of freedom, on the host.
  virtual void shiftOf(const LTS::Storage& cells,
                       const initializer::StoragePosition& position,
                       const void* unknowns,
                       void* shift) = 0;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_PREDICTIONSHIFT_H_
