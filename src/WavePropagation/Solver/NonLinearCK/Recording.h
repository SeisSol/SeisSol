// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_RECORDING_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_RECORDING_H_

#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Solver/NonLinearCK/Storage.h"
#include "WavePropagation/Solver/SolverBatches.h"

#include <cstddef>
#include <vector>

namespace seissol::recording {

/**
 * What the batches of the nonlinear solver take beyond what every solver takes: the predictor of a
 * cell assembles the operator its recursion transports by in the step (Transport) and integrates
 * the sources over the step (SourceIntegral), which the local integral of the cell adds afterwards;
 * on the host, they live on the stack of the cell (LocalTmp), on the device in scratchpads of the
 * layer (see NonLinearCK/Storage.h). So does what the faces of a cell that may be curved lift
 * (CurvedParameters) while the neighbor integral of the cell runs. Where every node of a cell stops
 * on its own (DamageStop, the same for all cells of a run), there is also what the nodes hold
 * beyond the polynomials (InternalDeviation) and what that gains in the step (DeviationIntegral).
 */
template <typename Cfg>
struct SolverBatches<SolverType::NonLinearCK, Cfg> {
  using real = Real<Cfg>;

  struct Time {
    std::vector<real*> transportPtrs;
    std::vector<real*> sourceIntegralPtrs;
    std::vector<real*> internalDeviationPtrs;
    std::vector<real*> deviationIntegralPtrs;

    void add(LTS::Layer& layer, std::size_t cell) {
      auto* transport =
          layer.var<LTS::TransportScratch>(Cfg(), initializer::AllocationPlace::Device);
      auto* sourceIntegral =
          layer.var<LTS::SourceIntegralScratch>(Cfg(), initializer::AllocationPlace::Device);
      transportPtrs.push_back(static_cast<real*>(transport) +
                              kernels::familySize<tensor::transport<Cfg>>() * cell);
      sourceIntegralPtrs.push_back(static_cast<real*>(sourceIntegral) +
                                   kernels::size<tensor::sourceI<Cfg>>() * cell);

      if (layer.var<LTS::LocalIntegration>(Cfg())[cell].specific.stopsAtPoints) {
        auto* deviation =
            layer.var<LTS::InternalDeviation>(Cfg(), initializer::AllocationPlace::Device);
        auto* deviationIntegral =
            layer.var<LTS::DeviationIntegralScratch>(Cfg(), initializer::AllocationPlace::Device);
        internalDeviationPtrs.push_back(static_cast<real*>(deviation[cell]));
        deviationIntegralPtrs.push_back(static_cast<real*>(deviationIntegral) +
                                        kernels::size<tensor::deviationI<Cfg>>() * cell);
      }
    }

    void setTo(BatchTable& entry) {
      entry.set(inner_keys::Wp::Id::Transport, transportPtrs);
      entry.set(inner_keys::Wp::Id::SourceIntegral, sourceIntegralPtrs);
      if (!internalDeviationPtrs.empty()) {
        entry.set(inner_keys::Wp::Id::InternalDeviation, internalDeviationPtrs);
        entry.set(inner_keys::Wp::Id::DeviationIntegral, deviationIntegralPtrs);
      }
    }
  };

  using Flux = NoSolverBatches;
  using Analytical = NoSolverBatches;

  /// What the faces of the cell `cell` of `layer` lift into where a cell may be curved: a field of
  /// its own, without the Jacobian determinant of the cell, which the neighbor integral clears
  /// first and applies the inverse of the mass matrix weighed with that determinant to in the end.
  static real* liftedField(LTS::Layer& layer, std::size_t cell)
    requires CurvedParameters<Cfg>
  {
    auto* update = layer.var<LTS::CurvedUpdateScratch>(Cfg(), initializer::AllocationPlace::Device);
    return static_cast<real*>(update) + kernels::size<tensor::curvedUpdate<Cfg>>() * cell;
  }
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_RECORDING_H_
