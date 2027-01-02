// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FACEPLACE_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FACEPLACE_H_

#include "Core/Geometry/MeshReader.h"

#include <cstddef>
#include <string>

namespace seissol::dr::output {

/**
 * Where a face of the faults is, for the log: its center, and its side, cell and fault tag in the
 * mesh. It is the face `meshFace` among those of the faults of `mesh` on the first rank that has
 * `here` set. Collective: every rank gets the text.
 */
std::string facePlace(const geometry::MeshReader& mesh, std::size_t meshFace, bool here);

} // namespace seissol::dr::output

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_OUTPUT_FACEPLACE_H_
