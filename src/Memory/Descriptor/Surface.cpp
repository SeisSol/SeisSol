// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "Surface.h"

#include "Alignment.h"
#include "IO/Instance/Checkpoint/CheckpointManager.h"
#include "Memory/Descriptor/Boundary.h"
#include "Memory/Tree/Layer.h"

namespace seissol {

void SurfaceLTS::addTo(Storage& storage) {
  const seissol::initializer::LayerMask ghostMask(Ghost);
  storage.add<Side>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
  storage.add<MeshId>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
  storage.add<CopyId>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
  storage.add<LocationFlag>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);

  storage.add<DisplacementDofs>(ghostMask, PagesizeHeap, allocationModeBoundary());
}

void SurfaceLTS::registerCheckpointVariables(io::instance::checkpoint::CheckpointManager& manager,
                                             Storage& storage) {
  manager.registerData<DisplacementDofs>("displacementDofs", storage);
}

} // namespace seissol
