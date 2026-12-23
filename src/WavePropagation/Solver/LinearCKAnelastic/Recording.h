// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_RECORDING_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_RECORDING_H_

#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/LinearCKAnelastic/Storage.h"
#include "WavePropagation/Solver/SolverBatches.h"
#include "WavePropagation/Solver/Storage.h"

#include <cstddef>
#include <vector>

namespace seissol::recording {

/**
 * What the batches of the anelastic solver take beyond what every solver takes: its integrals keep
 * the anelastic unknowns apart (DofsAne, IdofsAne), and the fluxes into its cells go into the
 * extended unknowns (DofsExt), which the local integral folds into the unknowns and the memory
 * variables afterwards.
 */
template <typename Cfg>
struct SolverBatches<SolverType::LinearCKAnelastic, Cfg> {
  using real = Real<Cfg>;

  /// the extended unknowns of the cell `cell` of `layer`
  static real* dofsExt(LTS::Layer& layer, std::size_t cell) {
    auto* dofsExt = layer.var<LTS::DofsExtScratch>(Cfg(), initializer::AllocationPlace::Device);
    return static_cast<real*>(dofsExt) + kernels::size<tensor::Qext<Cfg>>() * cell;
  }

  /// what the faces of the cell `cell` of `layer` lift into: its extended unknowns, which the local
  /// and the neighbor integrals fold into the unknowns and the memory variables
  static real* liftedField(LTS::Layer& layer, std::size_t cell) { return dofsExt(layer, cell); }

  /// the anelastic unknowns of the cell `cell` of `layer`
  static real* dofsAne(LTS::Layer& layer, std::size_t cell) {
    return layer.var<LTS::DofsAne>(Cfg(), initializer::AllocationPlace::Device)[cell];
  }

  struct Time {
    std::vector<real*> dofsAnePtrs;
    std::vector<real*> idofsAnePtrs;
    std::vector<real*> dofsExtPtrs;

    void add(LTS::Layer& layer, std::size_t cell) {
      auto* idofsAne = layer.var<LTS::IDofsAneScratch>(Cfg(), initializer::AllocationPlace::Device);
      dofsAnePtrs.push_back(dofsAne(layer, cell));
      idofsAnePtrs.push_back(static_cast<real*>(idofsAne) +
                             kernels::size<tensor::Iane<Cfg>>() * cell);
      dofsExtPtrs.push_back(dofsExt(layer, cell));
    }

    void setTo(BatchTable& entry) {
      entry.set(inner_keys::Wp::Id::DofsAne, dofsAnePtrs);
      entry.set(inner_keys::Wp::Id::DofsExt, dofsExtPtrs);
      entry.set(inner_keys::Wp::Id::IdofsAne, idofsAnePtrs);
    }
  };

  struct Flux {
    std::vector<real*> dofsExtPtrs;

    void add(LTS::Layer& layer, std::size_t cell) { dofsExtPtrs.push_back(dofsExt(layer, cell)); }

    void setTo(BatchTable& entry) { entry.set(inner_keys::Wp::Id::DofsExt, dofsExtPtrs); }
  };

  /// the nodal flux of the analytical boundary goes into the extended unknowns as well, which the
  /// boundary folds with the local integration data into the unknowns and the memory variables
  struct Analytical {
    std::vector<real*> dofsExtPtrs;
    std::vector<real*> dofsAnePtrs;
    std::vector<real*> localPtrs;

    void add(LTS::Layer& layer, std::size_t cell) {
      auto data = layer.cellRef<Cfg>(cell, initializer::AllocationPlace::Device);
      dofsExtPtrs.push_back(dofsExt(layer, cell));
      dofsAnePtrs.push_back(dofsAne(layer, cell));
      localPtrs.push_back(reinterpret_cast<real*>(&data.template get<LTS::LocalIntegration>()));
    }

    void setTo(BatchTable& entry) {
      entry.set(inner_keys::Wp::Id::DofsExt, dofsExtPtrs);
      entry.set(inner_keys::Wp::Id::DofsAne, dofsAnePtrs);
      entry.set(inner_keys::Wp::Id::LocalIntegrationData, localPtrs);
    }
  };
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_LINEARCKANELASTIC_RECORDING_H_
