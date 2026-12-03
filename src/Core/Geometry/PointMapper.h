// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_POINTMAPPER_H_
#define SEISSOL_SRC_CORE_GEOMETRY_POINTMAPPER_H_

#include "Core/Geometry/MeshReader.h"

#include <Eigen/Dense>

namespace seissol::initializer {
/** Finds the tetrahedrons that contain the points.
 *  In "contained" we save if the point source is contained in the mesh.
 *  Returns a vector if the point source is contained in the mesh.
 *  The tolerance parameter exists to mitigate numerical errors. Making it too large should have no
 * effect on finding the right cell; but might let points outside the mesh as a whole be found to be
 * inside. However, having it too small could make some points not being assigned to cells properly.
 */
std::vector<bool> findUniqueMeshIds(const Eigen::Vector3d* points,
                                    const seissol::geometry::MeshReader& mesh,
                                    std::size_t numPoints,
                                    std::size_t* meshIds,
                                    double tolerance = 0);

} // namespace seissol::initializer

#endif // SEISSOL_SRC_CORE_GEOMETRY_POINTMAPPER_H_
