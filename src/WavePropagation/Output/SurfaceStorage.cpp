// SPDX-FileCopyrightText: 2017 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#include "SurfaceStorage.h"

#include "Alignment.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/Layer.h"
#include "WavePropagation/Solver/BoundaryStorage.h"

namespace seissol {

void SurfaceLTS::addTo(Storage& storage) {
  const seissol::initializer::LayerMask ghostMask(Ghost);
  Faces::addTo(storage);
  storage.add<MeshId>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
  storage.add<CopyId>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);
  storage.add<LocationFlag>(ghostMask, Alignment, initializer::AllocationMode::HostOnly);

  storage.add<DisplacementDofs>(ghostMask, PagesizeHeap, allocationModeBoundary());
}

} // namespace seissol
