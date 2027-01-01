// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTION_H_
#define SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTION_H_

#include "Core/Common/Constants.h"
#include "Features/DynamicRupture/Setup/FacePatch.h"

#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <mutex>
#include <optional>

namespace seissol::dr {

/**
 * What the strength of a fault leaves out of the normal stress where the cells next to it have
 * stress fields of their own (see LTSWeakSymmetry): a part that the cells make up.
 *
 * Slip along a plane fault in one material does not change the normal stress on it. The cells get
 * that right for slip that is smooth across the edges of the faces. Any other slip sets off the
 * fields of the cells, and with them a normal stress, by which the strength would change; from a
 * certain friction coefficient on, such slip grows by itself. The amplitudes a of the fields of
 * both cells at a face tell how much of this normal stress there is: F a, with a matrix F that
 * depends on the shape of the cells only. F follows from the cells around the face (see
 * FacePatch), all of the same material and at rest. Let the face slip and those that share an edge
 * with it, in any way, with polynomials of the degree of the scheme; K is the stiffness of these
 * slips, Y and Z the normal stress on the face and the amplitudes that they make. Then
 *
 *   F = Y K^-1 Z^T (Z K^-1 Z^T + w R)^-1
 *
 * gives the normal stress of the slip which has the amplitudes a with the least energy; R is the
 * inverse of the energy of the fields, so that the small weight w counts amplitudes that no slip
 * makes by their energy, too. The mean of F a over the face is set to zero.
 *
 * At rest, a cell has a stress without a divergence, of degree N and with the further fields, and
 * the least energy of all of these for the displacements of its faces; the tractions of two cells
 * are the same at the face between them, for each polynomial of degree N. That leaves the
 * displacements of the faces as unknowns. They are eliminated cell by cell, in the order that keeps
 * the matrices small.
 */
class StrengthCorrection {
  public:
  /// The lowest order with a correction. At order 2, a cell has three fields, which tell less than
  /// a third of this normal stress; at the orders above, they tell about two thirds of it.
  static constexpr std::size_t MinOrder = 3;

  /// The fields of the four sides of the reference cell for the order `order` of the scheme, N + 1:
  /// the tables `within` and `above` of codegen/kernels/weak_symmetry.py (see
  /// weaksymmetry::tableOfSides()).
  struct Fields {
    std::size_t order{};
    std::array<Eigen::MatrixXd, Cell::NumFaces> within;
    std::array<Eigen::MatrixXd, Cell::NumFaces> above;
  };

  explicit StrengthCorrection(Fields fields);

  /// The matrix F for the face of `patch`, on a plane fault, and for the Poisson's ratio
  /// `poissonsRatio`. The rows are the polynomials on the face in the coordinates of its plus side,
  /// orthonormal on the reference face and in the order of basis_function::tri_dubiner; the columns
  /// the amplitudes of the cell on the plus side, and then those of the one on the minus side (zero
  /// for a cell that has no fields at this face). None if the cells do not determine it.
  [[nodiscard]] std::optional<Eigen::MatrixXd> matrix(const FacePatch& patch,
                                                      double poissonsRatio) const;

  /// The values of the polynomials of matrix() at a point of the reference face.
  [[nodiscard]] Eigen::RowVectorXd polynomialsAt(const Eigen::Vector2d& point) const;

  private:
  /// The stresses that a cell can have at rest, as linear combinations, one per column, if some of
  /// its sides take no traction.
  struct StressSpace {
    /// what they have up to degree N: the coefficients of orthonormal functions, for the components
    /// of a symmetric tensor one after the other
    Eigen::MatrixXd within;
    /// the amplitudes of the fields in them
    Eigen::MatrixXd amplitudes;
    /// the moments of their tractions on the other sides, with the polynomials of matrix() and for
    /// the outward normal as long as twice the area: combinations x polynomials, per component
    std::array<std::array<Eigen::MatrixXd, Cell::Dim>, Cell::NumFaces> tractions;
  };

  class Elimination;

  /// How many kinds of cells there are: by the side that has the fields, if one has, and by the
  /// sides without a traction.
  static constexpr std::size_t SpaceCount =
      (Cell::NumFaces + 1) * (static_cast<std::size_t>(1) << Cell::NumFaces);

  /// The stresses of the cells with the fields at the side `sideOfFields`, and without a traction
  /// on the sides in the bit mask `freeSides`.
  [[nodiscard]] const StressSpace& spaceOf(std::optional<std::uint8_t> sideOfFields,
                                           std::size_t freeSides) const;
  [[nodiscard]] StressSpace makeSpace(std::optional<std::uint8_t> sideOfFields,
                                      std::size_t freeSides) const;

  Fields fields_;
  /// the numbers of the fields of a cell, of the functions of degree N in it and on a face
  Eigen::Index fieldCount_;
  Eigen::Index cellFunctions_;
  Eigen::Index faceFunctions_;
  /// the norms of the functions of basis_function::tri_dubiner on the reference face
  Eigen::RowVectorXd faceNorms_;
  /// the symmetric stresses of degree N without a divergence, as StressSpace::within
  Eigen::MatrixXd still_;
  /// the moments of the functions of a cell, up to the degree N + 1, with the polynomials of each
  /// of its sides: polynomials x functions
  std::array<Eigen::MatrixXd, Cell::NumFaces> moments_;
  /// the same of the polynomials of a face with those in the coordinates of its other cell
  Eigen::MatrixXd swapped_;

  mutable std::array<std::once_flag, SpaceCount> made_;
  mutable std::array<StressSpace, SpaceCount> spaces_;
};

} // namespace seissol::dr

#endif // SEISSOL_SRC_FEATURES_DYNAMICRUPTURE_SETUP_STRENGTHCORRECTION_H_
