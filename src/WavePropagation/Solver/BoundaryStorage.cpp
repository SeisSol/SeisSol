// SPDX-FileCopyrightText: 2019 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#include "BoundaryStorage.h"

#include "Alignment.h"
#include "Core/Memory/Descriptor/Faces.h"
#include "Core/Memory/Tree/Layer.h"

namespace seissol {

void Boundary::addTo(Storage& storage) {
  const auto mask = initializer::LayerMask(Ghost);
  Faces::addTo(storage);
  storage.add<FaceInformation>(mask, Alignment, allocationModeBoundary());
}

} // namespace seissol
