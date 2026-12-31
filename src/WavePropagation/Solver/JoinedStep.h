// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_JOINEDSTEP_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_JOINEDSTEP_H_

#include "Core/Memory/Batch/ConditionalTable.h"
#include "Core/Memory/Descriptor/LTS.h"

#include <cstddef>
#include <functional>
#include <optional>
#include <vector>

namespace seissol::recording {

/**
 * The batches of a layer whose correction predicts the next step of some of its cells along, with
 * one kernel for both (kernels::Spacetime::JoinsStepsOnDevice): on a device, the correctors and the
 * predictor are kernels over many cells each, and either of them reads the field of a cell from the
 * memory and writes it back.
 *
 * The kernel leaves the field of a cell as the prediction of the next step does, and the time
 * integral and the derivatives of that step in the memory of the layer. So nobody may ask for the
 * field at the end of the step in between. What a cell leaves on its faces, it still writes in the
 * prediction, once its neighbors have read what is there.
 */
struct JoinedStep {
  /// the cells whose steps the kernel joins, under the keys of the members of the predictor: their
  /// numbers, where their derivatives go, and the traces their correctors read
  ConditionalTable joined;
  /// the batches of the layer for a step that begins (or ends) with that kernel: those of the
  /// layer, but for the predictor (or the correctors) with the other cells alone
  ConditionalTable others;
};

/**
 * Divides the batches `table` of a layer into those of the cells with `joins[cell]` and those of
 * the others. The batches of the correctors and of the predictor have to list their cells
 * (inner_keys::Indices::Id::Cells), and hold what the cells have in reals of the type `RealT`.
 */
template <typename RealT>
JoinedStep divideBatches(ConditionalTable& table, const std::vector<bool>& joins);

/**
 * Divides the batches of a layer of the configuration `Cfg`, once they are recorded: the steps of a
 * cell can be joined if nobody but the kernels of the wave propagation works on its field, which
 * `untouched` tells, and in a build with FactoredFlux, if the cell has the numbers of the waves at
 * its faces. Nothing if there is no such cell, or no kernel for it; or if there are fewer than
 * `leastCells` of them besides others, whose correctors and predictor are launches of their own.
 */
template <typename Cfg>
std::optional<JoinedStep> joinedStep(LTS::Layer& layer,
                                     std::size_t leastCells,
                                     const std::function<bool(std::size_t cell)>& untouched);

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_JOINEDSTEP_H_
