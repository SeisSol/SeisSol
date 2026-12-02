// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_RECORDING_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_RECORDING_H_

#include "Core/Common/Real.h"
#include "Core/Common/TensorTraits.h"
#include "Core/Common/Typedefs.h"
#include "Core/Memory/Batch/EncodedConstants.h"
#include "Core/Memory/Batch/Table.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Solver/STP/Storage.h"
#include "WavePropagation/Solver/SolverBatches.h"

#include <cstddef>
#include <vector>

namespace seissol::recording {

/**
 * What the batches of the space-time predictor take beyond what every solver takes: its time
 * integral takes the inverses of the Z matrices of its cells (ZinvExtra).
 */
template <typename Cfg>
struct SolverBatches<SolverType::STP, Cfg> {
  using real = Real<Cfg>;

  struct Time {
    std::vector<real*> zinvExtraPtrs;

    void add(LTS::Layer& layer, std::size_t cell) {
      auto* zinvExtra = layer.var<LTS::ZinvExtra>(Cfg(), initializer::AllocationPlace::Device);
      zinvExtraPtrs.push_back(zinvExtra + kernels::familySize<tensor::Zinv<Cfg>>() * cell);
    }

    void setTo(BatchTable& entry) { entry.set(inner_keys::Wp::Id::ZinvExtra, zinvExtraPtrs); }
  };

  using Flux = NoSolverBatches;
  using Analytical = NoSolverBatches;
};

} // namespace seissol::recording

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_STP_RECORDING_H_
