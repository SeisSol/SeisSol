// SPDX-FileCopyrightText: 2015 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff
// SPDX-FileContributor: Carsten Uphoff

#ifndef SEISSOL_SRC_CORE_NUMERICAL_TRANSFORMATION_H_
#define SEISSOL_SRC_CORE_NUMERICAL_TRANSFORMATION_H_

#include "Core/Geometry/MeshDefinition.h"

#include <Eigen/Dense>
#include <yateto.h>

namespace seissol::transformations {
/**
 * Inverse of tensor1RotationMatrix().
 **/
template <typename RealT>
void inverseTensor1RotationMatrix(const CoordinateT& iNormal,
                                  const CoordinateT& iTangent1,
                                  const CoordinateT& iTangent2,
                                  yateto::DenseTensorView<2, RealT, unsigned>& oTinv,
                                  std::uint32_t row = 0,
                                  std::uint32_t col = 0);

/**
 * Writes a column-major matrix that rotates a first-order tensor
 * (u_n, u_s, u_t) from the coordinate system aligned with normal
 * and tangents into the global one, (u_x, u_y, u_z).
 * u = T*u'
 * It takes the 3x3 entries of oT from (row, col) on; the others stay as they are.
 **/
template <typename RealT>
void tensor1RotationMatrix(const CoordinateT& iNormal,
                           const CoordinateT& iTangent1,
                           const CoordinateT& iTangent2,
                           yateto::DenseTensorView<2, RealT, unsigned>& oT,
                           std::uint32_t row = 0,
                           std::uint32_t col = 0);

/**
 * Inverse of symmetricTensor2RotationMatrix().
 **/
template <typename RealT>
void inverseSymmetricTensor2RotationMatrix(const CoordinateT& iNormal,
                                           const CoordinateT& iTangent1,
                                           const CoordinateT& iTangent2,
                                           yateto::DenseTensorView<2, RealT, unsigned>& oTinv,
                                           std::uint32_t row = 0,
                                           std::uint32_t col = 0);

/**
 * Writes a column-major matrix that rotates a symmetric second-order
 * tensor, given as vector (u_nn, u_ss, u_tt, u_ns, u_st, u_nt),
 * from the coordinate system aligned with normal and tangents into the
 * global one, (u_xx, u_yy, u_zz, u_xy, u_yz, u_xz).
 * u = T*u'
 * It takes the 6x6 entries from (row, col) on; the others stay as they are.
 **/
template <typename RealT>
void symmetricTensor2RotationMatrix(const CoordinateT& iNormal,
                                    const CoordinateT& iTangent1,
                                    const CoordinateT& iTangent2,
                                    yateto::DenseTensorView<2, RealT, unsigned>& oTinv,
                                    std::uint32_t row = 0,
                                    std::uint32_t col = 0);

} // namespace seissol::transformations

#endif // SEISSOL_SRC_CORE_NUMERICAL_TRANSFORMATION_H_
