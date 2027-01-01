// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BoundaryStorage.h"

#include "Alignment.h"
#include "Core/Common/BasicTypedefs.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/Layer.h"

namespace seissol {

void Boundary::addTo(Storage& storage, FaceType type) {
  const auto mask = initializer::LayerMask(Ghost);
  Faces::addTo(storage);
  switch (type) {
  case FaceType::FreeSurfaceGravity:
    storage.add<GravityFaces>(mask, Alignment, allocationModeBoundary());
    break;
  case FaceType::Dirichlet:
    storage.add<DirichletFaces>(mask, Alignment, allocationModeBoundary());
    break;
  case FaceType::Analytical:
    storage.add<AnalyticalFaces>(mask, Alignment, allocationModeBoundary());
    break;
  default:
    break;
  }
}

} // namespace seissol
