// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERBATCHES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERBATCHES_H_

#include "Core/Common/Real.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>

namespace seissol::recording {

/// Nothing beyond what every solver takes.
struct NoSolverBatches {
  void add(LTS::Layer& /*layer*/, std::size_t /*cell*/) {}
  void setTo(BatchTable& /*entry*/) {}
};

/**
 * What the batches of the cells of a layer of the configuration `Cfg` take beyond what every solver
 * takes, by the kind of the solver of `Cfg` (`Solver`): for the time and the volume integrals
 * (Time), for the fluxes into the cells, of the local and the neighbor integrals and of the
 * boundary conditions (Flux), and for the analytical boundary (Analytical). Each collects the
 * pointers of the cells of a batch (add(), in the order of the batch) and sets them in its entry
 * (setTo()).
 *
 * A solver whose batches take more specializes it in its Recording.h (in its folder,
 * `WavePropagation/Solver/<kind of solver>/`), which the build gathers (src/configprint.cmake),
 * and the batch recorders of the wave propagation take it from there; those of the other solvers
 * take nothing more.
 */
template <SolverType Solver, typename Cfg>
struct SolverBatches {
  using Time = NoSolverBatches;
  using Flux = NoSolverBatches;
  using Analytical = NoSolverBatches;
};

/// What the batches of the cells of the configuration `Cfg` take beyond what every solver takes.
template <typename Cfg>
using SolverBatchesOf = SolverBatches<Cfg::Solver, Cfg>;

/// What the faces of the cell `cell` of the layer `layer` of the configuration `Cfg` lift into on
/// the device where the cell is not weight-adjusted: the extended unknowns of a solver that keeps
/// them (the static member liftedField of its SolverBatches), the unknowns otherwise.
template <typename Cfg>
Real<Cfg>* liftedFieldOf(LTS::Layer& layer, std::size_t cell) {
  if constexpr (requires { SolverBatchesOf<Cfg>::liftedField(layer, cell); }) {
    return SolverBatchesOf<Cfg>::liftedField(layer, cell);
  } else {
    return layer.var<LTS::Dofs>(Cfg(), initializer::AllocationPlace::Device)[cell];
  }
}

/// What the faces of the cell `cell` of the layer `layer` of the configuration `Cfg` lift into on
/// the device: its flux buffer where it is weight-adjusted (see WeightAdjustable), the field of
/// liftedFieldOf otherwise.
template <typename Cfg>
Real<Cfg>* fluxTargetOf(LTS::Layer& layer, std::size_t cell) {
  if constexpr (WeightAdjustable<Cfg>) {
    if (layer.var<LTS::CellInformation>()[cell].weightAdjusted) {
      return layer.var<LTS::FluxBuffer>(Cfg(), initializer::AllocationPlace::Device)[cell];
    }
  }
  return liftedFieldOf<Cfg>(layer, cell);
}

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_SOLVERBATCHES_H_
