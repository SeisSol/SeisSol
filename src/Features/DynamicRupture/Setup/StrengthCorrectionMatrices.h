// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTIONMATRICES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTIONMATRICES_H_

#include "Core/Geometry/MeshReader.h"
#include "Features/DynamicRupture/Solver/Storage.h"

namespace seissol::dr {

/// Sets up what the faces `faces` of the faults of the mesh `mesh` need so that the strength leaves
/// out the normal stress that the cells make up (see StrengthCorrection), once they have the
/// materials and the time derivatives of their cells: the matrices, and the places of the
/// amplitudes. All cells around a face count as cells of the order of the face, and of one
/// isotropic material: with the mean Poisson's ratio of both of its cells. The matrix is zero where
/// the fault branches at the face, or has too sharp a bend next to it. Collective.
void initializeStrengthCorrectionMatrices(const geometry::MeshReader& mesh,
                                          DynamicRupture::Storage& faces);

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTIONMATRICES_H_
