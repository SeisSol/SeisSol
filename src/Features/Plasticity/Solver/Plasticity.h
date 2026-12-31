// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff
// SPDX-FileContributor: Stephanie Wollherr

#ifndef SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITY_H_
#define SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITY_H_

#include "Core/Common/Executor.h"
#include "Core/Common/Real.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Typedefs.h"
#include "Core/Monitoring/Metric.h"
#include "Core/Parallel/Runtime/Stream.h"
#include "Features/Plasticity/Physics/Hysteresis.h"
#include "Features/Plasticity/Physics/Plasticity.h"
#include "Features/Plasticity/Solver/Storage.h"
#include "GeneratedCode/tensor.h"

#include <cmath>
#include <cstddef>
#include <cstdint>

namespace seissol::kernels {

/// The elements of a cell with hysteresis, and the stresses they bear (see model::ElementStresses);
/// null for a cell without.
template <typename Cfg>
struct CellHysteresis {
  const seissol::model::HysteresisData<Cfg>* elements{nullptr};
  Real<Cfg>* stresses{nullptr};
};

/// What the plastic correction of a cell did.
struct PlasticityOutcome {
  /// whether it checked the nodes of the cell, since some of them might yield
  bool checked{false};
  /// whether a node yielded; the cell has not changed otherwise
  bool yielded{false};
};

/// The work of the plastic correction of a cell.
struct PlasticityEstimate {
  /// that of every cell
  PerformanceEstimate cell;
  /// that of the check of the nodes, unless every cell has it
  PerformanceEstimate check;
  /// that of the relaxation, where a node yields
  PerformanceEstimate yield;
};

/// The plastic correction of the cells of the configuration `Cfg`.
template <typename Cfg>
class Plasticity {
  public:
  using real = Real<Cfg>;

  /// How many counts computePlasticityBatched() needs for each cell of a layer.
  static constexpr std::size_t CountsPerCell = 4;

  /// The share of the stress beyond the yield that a step releases (not a time), with the
  /// relaxation time `tV`: 1 - exp(-timestep / tV), and one for tV = 0.
  static constexpr double computeRelaxTime(double tV, double timestep) {
    return (tV > 0.0) ? -std::expm1(-timestep / tV) : 1.0;
  }

  /** The plastic correction of a cell. The relaxation of a step of the time tV turns the stress
   * beyond the yield down by 1 - `oneMinusIntegratingFactor`, see computeRelaxTime. The nodes only
   * get checked where the stress of the waves exceeds the yield margin of the cell (see
   * PlasticityData::updateYieldMargin), as none of them yields otherwise. `memory` are the memory
   * variables of a solver that keeps those of an attenuating material apart (LTS::DofsAne), else
   * unused. In a cell with `hysteresis`, the elements take up the change of the stress first, and
   * those that reach their strength yield, whatever tV; what they bear together may then exceed the
   * yield of the solid as elsewhere.
   */
  static PlasticityOutcome
      computePlasticity(real oneMinusIntegratingFactor,
                        const GlobalData<Cfg>* global,
                        const seissol::model::PlasticityData<Cfg>* plasticityData,
                        real degreesOfFreedom[tensor::Q<Cfg>::size()],
                        real* memory,
                        real* pstrain,
                        const CellHysteresis<Cfg>& hysteresis = {});

  /** The plastic correction of the cells of `layer` with plasticity on the device, for a step of
   * the width `timeStepWidth` with the relaxation time `tV`; `hysteresis` holds those of them with
   * hysteresis. `steps` counts for every cell of the layer the corrections that checked its nodes,
   * because some might yield, behind these counts those in which a node yielded, and then the same
   * for the cells with hysteresis, which do not count among the first (CountsPerCell in all).
   *
   * As the host, the device runs one kernel of the code generator, if that one can write it for the
   * device (kernels.plasticity.wholeCorrection in codegen). With the other generators, it runs a
   * chain of three kernels, which checks the nodes of every cell and counts those that yielded
   * only.
   */
  static void computePlasticityBatched(double timeStepWidth,
                                       double tV,
                                       const GlobalData<Cfg>* global,
                                       LTS::Layer& layer,
                                       LTSHysteresis::Layer& hysteresis,
                                       std::int32_t* steps,
                                       seissol::parallel::runtime::StreamRuntime& runtime);

  /// The work of the correction of a cell on `executor`, with or without `hysteresis`; a chain of
  /// kernels on the device checks the nodes of every cell.
  static PlasticityEstimate metrics(Executor executor, bool hysteresis = false);

  /// Whether `executor` can correct cells with hysteresis: the chain of kernels on the device
  /// cannot.
  static bool supportsHysteresis(Executor executor);
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITY_H_
