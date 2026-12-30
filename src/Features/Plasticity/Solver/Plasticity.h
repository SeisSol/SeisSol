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
#include "Features/Plasticity/Physics/Plasticity.h"
#include "GeneratedCode/tensor.h"

#include <cmath>
#include <cstdint>

namespace seissol::kernels {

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
   * unused.
   */
  static PlasticityOutcome
      computePlasticity(real oneMinusIntegratingFactor,
                        const GlobalData<Cfg>* global,
                        const seissol::model::PlasticityData<Cfg>* plasticityData,
                        real degreesOfFreedom[tensor::Q<Cfg>::size()],
                        real* memory,
                        real* pstrain);

  /** The plastic correction of the cells of `layer` with plasticity on the device, for a step of
   * the width `timeStepWidth` with the relaxation time `tV`. `steps` counts for every cell of the
   * layer the corrections that checked its nodes, because some might yield, and behind these counts
   * those in which a node yielded.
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
                                       std::int32_t* steps,
                                       seissol::parallel::runtime::StreamRuntime& runtime);

  /// The work of the correction of a cell on `executor`; a chain of kernels on the device checks
  /// the nodes of every cell.
  static PlasticityEstimate metrics(Executor executor);
};

} // namespace seissol::kernels

#endif // SEISSOL_SRC_FEATURES_PLASTICITY_SOLVER_PLASTICITY_H_
