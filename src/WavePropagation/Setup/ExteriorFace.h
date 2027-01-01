// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_EXTERIORFACE_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_EXTERIORFACE_H_

#include "Core/Common/Constants.h"
#include "Core/Common/MultipleSimulations.h"
#include "Core/Common/Real.h"
#include "Core/Geometry/FaceTransform.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/FaceCoupling.h"
#include "WavePropagation/Physics/InterfaceFlux.h"
#include "WavePropagation/Physics/OperatorLayout.h"
#include "WavePropagation/Physics/Quantities.h"
#include "WavePropagation/Setup/BoundaryMappings.h"
#include "WavePropagation/Setup/CurvedCell.h"
#include "WavePropagation/Setup/DirichletCondition.h"
#include "WavePropagation/Solver/CellData.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>

namespace seissol::initializer {

/**
 * What a boundary face of a cell that may be curved keeps of a condition that makes the state
 * outside of it an affine map of the one inside, q_outside = map q_inside + offset: a Dirichlet
 * condition, or the free surface with gravity.
 *
 * Such a condition is mostly stated in the coordinates of the face, which turn along a curved one.
 * So the face keeps, at every point its flux is integrated at, what the state outside has in the
 * interface variables there (model::InterfaceVariables), out of the quantities of the cell in the
 * global coordinates (ExteriorState). The matrix of the face takes them into the flux like those of
 * a neighbor (InterfaceFace::setBoundary, addExteriorFlux in the generator); they carry nothing of
 * the material.
 */
template <typename Cfg>
struct ExteriorFace {
  using MaterialT = model::MaterialOf<Cfg>;
  using Frame = std::array<geometry::FaceTransform::VectorT, Cell::Dim>;

  static constexpr auto Groups = model::RiemannQuantitiesOf<MaterialT>::PrimaryGroups;
  /// the quantities of the Riemann problem, the first ones of a cell; a state outside has no others
  static constexpr std::size_t Quantities = model::totalExtent(Groups);
  /// the stress along the normal of the face, in its coordinates
  static constexpr std::size_t NormalStress = model::roleOffset(Groups, model::FaceRole::Traction);

  /// A boundary condition as an affine map: the state outside is `map` times the one inside, plus
  /// `offset`.
  struct Condition {
    /// The coordinates in which the condition is stated.
    BoundaryFrame frame{BoundaryFrame::Global};
    /// What the state outside takes of the one inside (its column), quantity by quantity.
    Eigen::MatrixXd map{Eigen::MatrixXd::Identity(Quantities, Quantities)};
    /// Its constant part, with a column for every fused simulation.
    Eigen::MatrixXd offset{Eigen::MatrixXd::Zero(Quantities, Cfg::NumSimulations)};
  };

  /// The condition of a free surface with gravity: the normal stress outside is the negative of the
  /// one inside, plus what the constant part weighs, twice the pressure of the displaced surface
  /// (see LocalBoundary); the state at the face then has that pressure.
  static Condition gravity() {
    Condition condition{.frame = BoundaryFrame::FaceAligned};
    condition.map(NormalStress, NormalStress) = -1;
    condition.offset.row(NormalStress).setOnes();
    return condition;
  }

  /// Sets what the face `face` keeps of `condition`.
  static void set(const geometry::FaceTransform& face,
                  const Condition& condition,
                  ExteriorState<Cfg>& target) {
    auto map = init::exteriorMap<Cfg>::view::create(target.map);
    auto offset = init::exteriorOffset<Cfg>::view::create(target.offset);
    map.setZero();
    offset.setZero();
    for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
      const Frame frame = face.faceAlignedBasis(CurvedCell<Cfg>::facePoint(node));
      const Eigen::MatrixXd toFace = rotationToFace(frame);
      const Eigen::MatrixXd fromFace = interfaceVariablesOf(frame);
      Eigen::MatrixXd mapAtNode;
      Eigen::MatrixXd offsetAtNode;
      if (condition.frame == BoundaryFrame::FaceAligned) {
        mapAtNode = fromFace * condition.map * toFace;
        offsetAtNode = fromFace * condition.offset;
      } else {
        mapAtNode = fromFace * toFace * condition.map;
        offsetAtNode = fromFace * toFace * condition.offset;
      }
      for (Eigen::Index k = 0; k < mapAtNode.rows(); ++k) {
        for (Eigen::Index q = 0; q < mapAtNode.cols(); ++q) {
          map(node, q, k) = static_cast<Real<Cfg>>(mapAtNode(k, q));
        }
        for (std::size_t sim = 0; sim < Cfg::NumSimulations; ++sim) {
          multisim::multisimWrap<Cfg>(offset, sim, node, k) =
              static_cast<Real<Cfg>>(offsetAtNode(k, static_cast<Eigen::Index>(sim)));
        }
      }
    }
  }

  /// Sets what the displacement of the free surface with gravity `target`, the face `face`, moves
  /// with: the unit normal at the nodes the displacement is kept at, and the weights there that
  /// make the normal stress of the components of the stress in the global coordinates.
  static void setSurface(const geometry::FaceTransform& face,
                         GravitationalFreeSurfaceFace<Cfg>& target) {
    auto normal = init::surfaceNormal<Cfg>::view::create(target.surfaceNormal);
    auto stress = init::surfaceStress<Cfg>::view::create(target.surfaceStress);
    for (std::size_t node = 0; node < normal.shape(0); ++node) {
      const auto reference = referenceFaceNode<Cfg>(node);
      const Frame frame =
          face.faceAlignedBasis(geometry::FaceTransform::FaceVectorT(reference[0], reference[1]));
      const Eigen::Vector3d unit = frame[0].normalized();
      for (std::size_t d = 0; d < normal.shape(1); ++d) {
        normal(node, d) = static_cast<Real<Cfg>>(unit(static_cast<Eigen::Index>(d)));
      }
      const Eigen::MatrixXd toFace = rotationToFace(frame);
      for (std::size_t q = 0; q < stress.shape(1); ++q) {
        stress(node, q) =
            static_cast<Real<Cfg>>(toFace(NormalStress, static_cast<Eigen::Index>(q)));
      }
    }
  }

  private:
  /// The rotation of the quantities of a state into the coordinates of the face at a point.
  static Eigen::MatrixXd rotationToFace(const Frame& frame) {
    std::array<CoordinateT, Cell::Dim> unit{};
    for (std::size_t i = 0; i < unit.size(); ++i) {
      const Eigen::Vector3d direction = frame[i].normalized();
      unit[i] = {direction(0), direction(1), direction(2)};
    }
    return model::quantityRotation<true>(Groups, unit[0], unit[1], unit[2]);
  }

  /// The interface variables of a state at a point (rows) from its quantities in the coordinates of
  /// the face there. The normal of `frame` has the scale of the flux, as the one of
  /// InterfaceFace::curvedNormals.
  static Eigen::MatrixXd interfaceVariablesOf(const Frame& frame) {
    // the traction and the velocity, turned to the global coordinates
    model::InterfaceMap toGlobal = model::InterfaceMap::Identity();
    for (Eigen::Index i = 0; i < 3; ++i) {
      const Eigen::Vector3d direction = frame[i].normalized();
      toGlobal.block<3, 1>(0, i) = direction;
      toGlobal.block<3, 1>(4, 4 + i) = direction;
    }
    return model::toInterfaceVariables<MaterialT>(frame[0]) * toGlobal *
           model::interfaceIn<MaterialT>();
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_EXTERIORFACE_H_
