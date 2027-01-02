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
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Core/TimeStepping/Actor/StepParams.h"

#include <cstddef>
#include <cstdint>

namespace seissol::solver {

/// When a cell stage works among those of its cluster: they run in this order after the correction
/// of a cell, those of the same order as they were added.
enum class CorrectionOrder : std::uint8_t {
  //! completes the correction
  Discretization,
  //! what the material does then, e.g. yield
  Material,
  //! takes waves away
  Damping,
  //! only reads the result
  Output
};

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

  /// when the stage works among those of the cluster
  [[nodiscard]] virtual CorrectionOrder order() const = 0;

  /// the correction of the step `params` begins, on the host, before its cells
  virtual void beginCorrection(const StepParams& /*params*/) {}

  /// the correction ends, on the host, with the sum of the counts its cells returned
  virtual void endCorrection(std::size_t /*count*/) {}

  /// the work on all cells after the correction of the step `params`, on the device; `recurring`
  /// tells whether the width of the step recurs, so that a recording of its work pays off
  virtual void correctDevice(const StepParams& /*params*/,
                             bool /*recurring*/,
                             parallel::runtime::StreamRuntime& /*runtime*/) {}

  /// a prediction gets planned, on the host and also for the device, e.g. to count its FLOPs
  virtual void countPrediction() {}

  /// a correction gets planned, as above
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
  /// a count that the cluster sums up over the cells for endCorrection()
  virtual std::size_t correctCell(std::size_t cell, LTS::Ref<Cfg>& data) = 0;
};

/**
 * A cell stage that changes the discretization of some cells: besides the end of their correction
 * (see CellStage), it works between the parts of their step. On the host, for each cell while its
 * data are in the cache; on the device, for all its cells before or after a part of all cells of
 * the cluster, as part of the recordings of the cluster. E.g. the weak symmetry of the stress in
 * the cells at the faults.
 */
template <typename Cfg>
class DiscretizationStage : public CellStage<Cfg> {
  public:
  [[nodiscard]] CorrectionOrder order() const final { return CorrectionOrder::Discretization; }

  /// before the prediction of the cell `cell`, which starts from its degrees of freedom
  virtual void beforePrediction(std::size_t cell, LTS::Ref<Cfg>& data) = 0;

  /// after its prediction over the time `timeStepWidth`, which gave its time integral `integrals`
  /// and its evolution `derivatives` (null if the cell keeps none)
  virtual void afterPrediction(std::size_t cell,
                               LTS::Ref<Cfg>& data,
                               double timeStepWidth,
                               Real<Cfg>* integrals,
                               Real<Cfg>* derivatives) = 0;

  /// after its local integral over the time `timeStepWidth`, which changed its degrees of freedom
  virtual void afterLocalIntegral(std::size_t cell, LTS::Ref<Cfg>& data, double timeStepWidth) = 0;

  /// before the contributions of its neighbors
  virtual void beforeNeighborIntegral(std::size_t cell, LTS::Ref<Cfg>& data) = 0;

  // as above, for all cells of the stage on the device
  virtual void beforePredictionDevice(parallel::runtime::StreamRuntime& runtime) = 0;
  virtual void afterPredictionDevice(double timeStepWidth,
                                     parallel::runtime::StreamRuntime& runtime) = 0;
  virtual void afterLocalIntegralDevice(double timeStepWidth,
                                        parallel::runtime::StreamRuntime& runtime) = 0;
  virtual void beforeNeighborIntegralDevice(parallel::runtime::StreamRuntime& runtime) = 0;
};

} // namespace seissol::solver

#endif // SEISSOL_SRC_CORE_TIMESTEPPING_COMPUTE_CELLSTAGE_H_
