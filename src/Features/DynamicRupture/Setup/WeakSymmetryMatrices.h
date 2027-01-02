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

/// A matrix for the components of a symmetric tensor, in the order of the quantities.
using Matrix6 = Eigen::Matrix<double, 6, 6>;

/// The matrix of the map from S' to F S' F^T, F = `jacobian`, on the components of a symmetric
/// tensor.
Matrix6 symmetricMap(const Eigen::Matrix3d& jacobian);

/// The energy per volume that the fields of a side have in each other in a cell with the map
/// `jacobian`: of the symmetric parts with the compliance `compliance` of the material, of the
/// antisymmetric ones W as (W, W) / (2 G) with its shear modulus. `above` is their part of a higher
/// degree than the cells have: the coefficients of orthonormal functions in all nine components,
/// those of the symmetric part first, as rows; the fields as columns.
Eigen::MatrixXd energyOfFields(const Eigen::MatrixXd& above,
                               const Eigen::Matrix3d& jacobian,
                               const Matrix6& compliance,
                               double shearModulus);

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
