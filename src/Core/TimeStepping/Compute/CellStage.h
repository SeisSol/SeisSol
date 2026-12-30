// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_CELLSTAGE_H_
#define SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_CELLSTAGE_H_

#include "Core/Common/ConfigDispatch.h"
#include "Core/Common/ConfigRegistry.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"

#include <array>
#include <cstddef>

namespace seissol::solver {

/// What a stage counts in the cells it works on, e.g. for the FLOPs it takes: two sums over the
/// cells, whose meaning is up to the stage.
using CellCounts = std::array<std::size_t, 2>;

/// What a stage does with the unknowns of a cell that the correction has brought to the end of the
/// step: nothing, reading them, or changing them.
enum class CellAccess { None, Reads, Changes };

/// What a cell cluster sees of a cell stage, whatever the configuration of its cells.
class CellStageBase {
  public:
  CellStageBase() = default;
  virtual ~CellStageBase() = default;

  CellStageBase(const CellStageBase&) = delete;
  CellStageBase(CellStageBase&&) = delete;
  auto operator=(const CellStageBase&) = delete;
  auto operator=(CellStageBase&&) = delete;

  /// the configuration of the cells the stage works on
  [[nodiscard]] virtual ConfigId config() const = 0;

  /// the correction of the step `params` begins, on the host, before its cells
  virtual void beginCorrection(const StepParams& /*params*/) {}

  /// the correction ends, on the host, with the sum of the counts its cells returned
  virtual void endCorrection(const CellCounts& /*counts*/) {}

  /// the work on all cells after the correction of the step `params`, on the device; `recurring`
  /// tells whether the width of the step recurs, so that a recording of its work pays off. The
  /// cluster may record it as well then, and replay it for other steps of the same width, so the
  /// work must not depend on anything else of the step.
  virtual void correctDevice(const StepParams& /*params*/,
                             bool /*recurring*/,
                             parallel::runtime::StreamRuntime& /*runtime*/) {}

  /// What the stage does with the unknowns of the cell `cell`, in any of the corrections: where it
  /// leaves them alone, the correction may already predict the next step of the cell. Asked once,
  /// before the first step.
  [[nodiscard]] virtual CellAccess accessTo(std::size_t /*cell*/) const {
    return CellAccess::Changes;
  }

  /// a correction gets planned, e.g. to count its FLOPs (also when a replay of a recording does the
  /// work on the device, instead of correctDevice())
  virtual void countCorrection() {}

  /// the end of a phase of the simulation, e.g. to collect what the device counted
  virtual void finishPhase() {}
};

/**
 * Work that a feature adds to the corrections of a cell cluster over its cells: on the host right
 * after the neighbor integral of each cell, while the data of the cell are in the cache, and on the
 * device after the neighbor integral of all cells. E.g. the plasticity.
 */
template <typename Cfg>
class CellStage : public CellStageBase {
  public:
  [[nodiscard]] ConfigId config() const final { return configIdOf<Cfg>(); }

  /// the work on the cell `cell`, with its data `data`, after its correction on the host; returns
  /// counts that the cluster sums up over the cells for endCorrection()
  virtual CellCounts correctCell(std::size_t cell, LTS::Ref<Cfg>& data) = 0;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_CELLSTAGE_H_
