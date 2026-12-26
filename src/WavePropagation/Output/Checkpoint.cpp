// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "Checkpoint.h"

#include "Core/IO/Instance/Checkpoint/CheckpointManager.h"
#include "Core/Kernels/Common.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Core/Memory/Tree/Layer.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Output/SurfaceStorage.h"
#include "WavePropagation/Solver/Storage.h"

namespace seissol::solver {

void registerCellCheckpoint(io::instance::checkpoint::CheckpointManager& manager,
                            LTS::Storage& storage) {
  manager.registerData<LTS::Dofs>("dofs", storage);
  manager.registerData<LTS::DofsAne>("dofsAne", storage, [](auto cfg) {
    return kernels::size<tensor::Qane<decltype(cfg)>>() > 0;
  });
  // what the nodes of a damaged cell hold beyond its polynomials, if each of them stops on its own
  if (kernels::solver::nonlinearck::hasInternalAtPoints(storage)) {
    manager.registerData<LTS::InternalDeviation>("internalDeviation", storage, [](auto cfg) {
      return kernels::size<tensor::internalDeviation<decltype(cfg)>>() > 0;
    });
  }
  // the time integrals of the unknowns, if the output integrates them
  if (storage.info<LTS::Integrals>().mask == initializer::LayerMask(Ghost)) {
    manager.registerData<LTS::Integrals>("integrals", storage);
  }
}

void registerSurfaceCheckpoint(io::instance::checkpoint::CheckpointManager& manager,
                               SurfaceLTS::Storage& storage) {
  manager.registerData<SurfaceLTS::DisplacementDofs>("displacementDofs", storage);
}

} // namespace seissol::solver
