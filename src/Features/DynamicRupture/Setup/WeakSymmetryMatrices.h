// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_WEAKSYMMETRYMATRICES_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_WEAKSYMMETRYMATRICES_H_

#include "Core/Geometry/MeshDefinition.h"
#include "Core/Geometry/MeshReader.h"
#include "Core/Memory/Descriptor/LTS.h"
#include "Features/DynamicRupture/Solver/Storage.h"
#include "Features/DynamicRupture/Solver/WeakSymmetryStorage.h"
#include "WavePropagation/Physics/CommonDatastructures.h"

#include <Eigen/Core>
#include <cstddef>

namespace seissol::dr {

/// Sets up the matrices of a cell with the map of the Jacobian `jacobian`, of the material
/// `material`, whose fields belong to its side `side`, the face `face` of a fault.
template <typename Cfg>
void setupWeakSymmetryCell(const Eigen::Matrix3d& jacobian,
                           const model::Material& material,
                           const Fault& face,
                           std::size_t side,
                           LTSWeakSymmetry::CellMatrices<Cfg>& matrices);

/// Sets up the matrices of the cells in `fields`, of the mesh `mesh` in `cells`, once these have
/// their materials; and what the faces `faces` of the faults take from the fields: the matrices for
/// their tractions, and the places of their amplitudes for the outputs.
void initializeWeakSymmetryMatrices(const geometry::MeshReader& mesh,
                                    LTS::Storage& cells,
                                    LTSWeakSymmetry::Storage& fields,
                                    DynamicRupture::Storage& faces);

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_WEAKSYMMETRYMATRICES_H_
