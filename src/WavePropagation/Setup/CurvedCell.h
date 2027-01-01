// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_CURVEDCELL_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_CURVEDCELL_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/CellTransform.h"
#include "Core/Geometry/FaceTransform.h"
#include "GeneratedCode/init.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <array>
#include <cmath>
#include <cstddef>

namespace seissol::initializer {

/**
 * What a cell of the configuration `Cfg` that may be curved carries of its geometry.
 *
 * The predictor of every cell applies the strong form, whose metric is the inverse Jacobian at a
 * point (CurvedCell::setGradients). The corrector of a straight-sided cell of a configuration
 * without curved cells is tested with the basis alone, so that its face terms take the surface
 * Jacobian over the Jacobian determinant J, both constants of the cell. A cell that may be curved
 * is tested with the weight J W, W the inverse of its medium, and applies the inverse of that mass
 * matrix as a weight-adjusted one (see WeightAdjustable): its faces take the surface Jacobian alone
 * (InterfaceFace::curvedNormals), its inverse weight takes 1 / J at every point
 * (CurvedCell::setWeightScale), and it forms its volume term in the split form, from J there
 * (CurvedCell::setJacobian, see kernels::CurvedSplit).
 */
template <typename Cfg>
struct CurvedCell {
  using real = Real<Cfg>;

  /// The reference coordinates of the point `point` the operator is formed at.
  static auto operatorPoint(std::size_t point) -> geometry::CellTransform::VectorEigenT {
    const auto nodes =
        init::operatorNodes<Cfg>::view::create(const_cast<real*>(init::operatorNodes<Cfg>::Values));
    geometry::CellTransform::VectorEigenT result = geometry::CellTransform::VectorEigenT::Zero();
    for (std::size_t d = 0; d < Cell::Dim; ++d) {
      if (nodes.isInRange(point, d)) {
        result(d) = nodes(point, d);
      }
    }
    return result;
  }

  /// The reference coordinates, on the reference face, of the point `node` the flux of a face is
  /// integrated at.
  static auto facePoint(std::size_t node) -> geometry::FaceTransform::FaceVectorT {
    // (in double precision in every configuration)
    const auto points = init::faceQuadPoints<Cfg>::view::create(
        const_cast<double*>(init::faceQuadPoints<Cfg>::Values));
    geometry::FaceTransform::FaceVectorT result = geometry::FaceTransform::FaceVectorT::Zero();
    for (std::size_t d = 0; d < Face::Dim; ++d) {
      if (points.isInRange(node, d)) {
        result(d) = points(node, d);
      }
    }
    return result;
  }

  /// The reference coordinates, in the cell, of the point `node` of the face `side`.
  static auto faceNode(std::size_t side, std::size_t node)
      -> geometry::CellTransform::VectorEigenT {
    return geometry::ReferenceFaceMap(side).faceToCell(facePoint(node));
  }

  /**
   * The rows of the inverse Jacobian at every point the operator is formed at, in the layout the
   * kernels read referenceGradients(dim) in; `target` is LocalIntegrationData::referenceGradients.
   */
  template <typename TargetT>
  static void setGradients(const geometry::CellTransform& transform, TargetT& target) {
    for (std::size_t point = 0; point < OperatorPointCount<Cfg>; ++point) {
      const auto inverse = transform.refToSpaceJacobianInverse(operatorPoint(point));
      setGradientsOfDirection<0>(target[0], point, inverse);
      setGradientsOfDirection<1>(target[1], point, inverse);
      setGradientsOfDirection<2>(target[2], point, inverse);
    }
  }

  /// The Jacobian determinant of a cell at the point `point` the operator is formed at; positive
  /// for a cell that is not turned inside out, whichever way round its vertices are numbered.
  static auto jacobianDeterminant(const geometry::CellTransform& transform, std::size_t point)
      -> double {
    return std::abs(transform.refToSpaceJacobian(operatorPoint(point)).determinant());
  }

  /// 1 / J at every point the operator is formed at, which the inverse weight of a cell that may be
  /// curved carries; `target` is LocalIntegrationData::weightScale.
  template <typename TargetT>
  static void setWeightScale(const geometry::CellTransform& transform, TargetT& target) {
    for (std::size_t point = 0; point < OperatorPointCount<Cfg>; ++point) {
      target[point] = 1.0 / jacobianDeterminant(transform, point);
    }
  }

  /// J at every point the operator is formed at, which the volume term of a cell that may be curved
  /// reads (see kernels::CurvedSplit); `target` is LocalIntegrationData::jacobian.
  template <typename TargetT>
  static void setJacobian(const geometry::CellTransform& transform, TargetT& target) {
    for (std::size_t point = 0; point < OperatorPointCount<Cfg>; ++point) {
      target[point] = jacobianDeterminant(transform, point);
    }
  }

  /**
   * The rows of a constant inverse Jacobian -- the one of a straight-sided cell -- written into
   * LocalIntegrationData::referenceGradients in whichever layout the build carries them: once, or
   * at every point the operator is formed at.
   */
  template <typename MatrixT, typename TargetT>
  static void setConstantGradients(const MatrixT& inverse, TargetT& target) {
    if constexpr (Curvilinear<Cfg>) {
      for (std::size_t point = 0; point < OperatorPointCount<Cfg>; ++point) {
        setGradientsOfDirection<0>(target[0], point, inverse);
        setGradientsOfDirection<1>(target[1], point, inverse);
        setGradientsOfDirection<2>(target[2], point, inverse);
      }
    } else {
      for (std::size_t dim = 0; dim < Cell::Dim; ++dim) {
        for (std::size_t component = 0; component < Cell::Dim; ++component) {
          target[dim][component] = inverse(dim, component);
        }
      }
    }
  }

  private:
  template <std::size_t Dim, typename TargetT, typename MatrixT>
  static void setGradientsOfDirection(TargetT& target, std::size_t point, const MatrixT& inverse) {
    auto view = init::referenceGradients<Cfg>::template view<Dim>::create(target);
    for (std::size_t component = 0; component < Cell::Dim; ++component) {
      view(point, component) = inverse(Dim, component);
    }
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_CURVEDCELL_H_
