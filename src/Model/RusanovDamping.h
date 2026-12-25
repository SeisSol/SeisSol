// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_MODEL_RUSANOVDAMPING_H_
#define SEISSOL_SRC_MODEL_RUSANOVDAMPING_H_

#include "Model/Common.h"
#include "Model/CommonDatastructures.h"
#include "Model/Quantities.h"
#include "Model/RiemannDamping.h"

#include <Eigen/Core>
#include <algorithm>
#include <array>
#include <cstddef>
#include <type_traits>

/**
 * The damping of the Rusanov flux at a face between two materials.
 *
 * Within one material, the Rusanov flux damps the jump of every quantity with half the largest wave
 * speed s. Between two materials, that has two faults. The stresses in the plane of the face jump
 * there in the exact solution as well, and damping their jump is an error that does not go away
 * with the order of the polynomials. And the energy that the damping gives to the one cell can
 * exceed the one that it takes from the other, which lets waves grow.
 *
 * What does not jump at a face are the traction t on it, the velocity v, and the strain e in its
 * plane; in a fluid, the pressure, the normal velocity and the momentum in the plane of the face.
 * In these variables, the energy density of a solid has three separate parts,
 *
 *   (t^T G^-1 t + rho v^T v + e^T K e) / 2
 *
 * with the Christoffel matrix G of the normal, and the stiffness K in the plane of the face while
 * the traction stays as it is. If both cells damp the jump of one of these variables with the same
 * matrix X (symmetric, without negative eigenvalues), both together lose the energy
 * [y]^T X [y] / 2, and an exact solution passes unchanged.
 *
 * Within one material, X is (s G^-1, s rho, s K) for the Rusanov flux, and (Z^-1, Z, 0) with the
 * impedance Z for the Godunov flux, which has such an X at a face between two materials, too. So
 * there, the Rusanov flux is the Godunov flux, and on top of it the difference of the two: each
 * side gives one, with its own wave speed, and the face takes the smaller of them. Thus the
 * damping needs no smaller time step in any of the two cells than the Rusanov flux within its
 * material, and it goes over into that flux as the materials approach each other.
 *
 * In a viscoelastic solid, G and K are the unrelaxed ones, and e is the strain without the part
 * that has relaxed. That part is not the same on both sides if their quality factors differ, so
 * the damping keeps a small error there, of the order of the inverse quality factors. (A cell does
 * not know the memory variables of its neighbor. And to leave the plane of the face undamped would
 * do so at every face of a medium that changes from cell to cell.) What the damping does to the
 * stresses, it does to the strain as well, which the memory variables follow, for the traction by
 * the Riemann state and in the plane of the face by addAnelasticCorrections. Then, both cells lose
 * the energy above; a damping of the stresses alone could add some, also within one material.
 */
namespace seissol::model {

/// What the Rusanov flux damps on top of the Godunov flux at a face between two materials, in the
/// quantities `QuantitiesT` of the Riemann problem and the coordinates of the face.
template <typename QuantitiesT>
struct RusanovDamping {
  static constexpr auto Count = static_cast<int>(totalExtent(QuantitiesT::PrimaryGroups));
  using Matrix = Eigen::Matrix<double, Count, Count>;

  /// The Riemann state gets minus `state` times the jump of the quantities (those of the cell minus
  /// those of the neighbor): the damping of the traction and the velocity, which, being a part of
  /// the state, reaches the memory variables of a cell as well.
  Matrix state = Matrix::Zero();
  /// The flux gets `planeLocal` times the quantities of the cell and `planeNeighbor` times those of
  /// the neighbor: the damping in the plane of the face.
  Matrix planeLocal = Matrix::Zero();
  Matrix planeNeighbor = Matrix::Zero();
};

/**
 * What the Rusanov flux of a cell of the material `local` damps on top of the Godunov flux at the
 * face to the neighbor `neighbor` (see the top of this file). Both materials are of the family
 * whose Riemann problems have the quantities `QuantitiesT` (see RiemannQuantitiesOf). `rotation`
 * turns the materials into the coordinates of the face (cf. getBondMatrix); `localSpeed` and
 * `neighborSpeed` are their largest wave speeds.
 *
 * It is nothing between two poroelastic materials, whose energy has further parts, and between
 * solids of which one has no shear modulus and stands for a fluid: they keep the damping of the
 * Godunov flux.
 */
template <typename QuantitiesT>
RusanovDamping<QuantitiesT> rusanovDamping(const std::array<double, 36>& rotation,
                                           const Material& local,
                                           double localSpeed,
                                           const Material& neighbor,
                                           double neighborSpeed);

/**
 * Turns the Godunov state `qGodLocal`, `qGodNeighbor` of a face between two materials into the
 * state of a flux that consists of the share `godunovShare` of the Godunov flux, whose own damping
 * has the shares `shares`, and of `rusanovFactor` times the damping of the Rusanov flux, with
 * `damping` as what it has on top of the Godunov flux; the rest is the centered flux. What the
 * state cannot hold goes into the corrections of the flux `qCorrLocal`, `qCorrNeighbor`. All of
 * them are transposed: row = the quantity that is taken, column = the component that gets it.
 */
template <typename MaterialT,
          typename StateLocalT,
          typename StateNeighborT,
          typename CorrectionLocalT,
          typename CorrectionNeighborT>
void addRusanovDamping(const RusanovDamping<RiemannQuantitiesOf<MaterialT>>& damping,
                       double godunovShare,
                       const DampingShares& shares,
                       double rusanovFactor,
                       StateLocalT& qGodLocal,
                       StateNeighborT& qGodNeighbor,
                       CorrectionLocalT& qCorrLocal,
                       CorrectionNeighborT& qCorrNeighbor) {
  // the damping of the Rusanov flux includes the one of the Godunov flux, and comes with its
  // impedance-weighted means in place of the centered ones
  const double share = std::min(1.0, godunovShare + rusanovFactor);
  scaleRiemannDamping<MaterialT>(
      qGodLocal, qGodNeighbor, shares, godunovShare / share, rusanovFactor / share);

  const auto set = [](auto& view, std::size_t from, std::size_t to, double value) {
    if (view.isInRange(from, to)) {
      view(from, to) = static_cast<std::decay_t<decltype(view(from, to))>>(value);
    }
  };
  const auto get = [](auto& view, std::size_t from, std::size_t to) {
    return view.isInRange(from, to) ? static_cast<double>(view(from, to)) : 0.0;
  };
  constexpr std::size_t Count = totalExtent(MaterialT::PrimaryGroups);
  for (std::size_t from = 0; from < Count; ++from) {
    for (std::size_t to = 0; to < Count; ++to) {
      const double centered = from == to ? (1 - share) / 2 : 0.0;
      const double state = rusanovFactor * damping.state(to, from);
      set(qGodLocal, from, to, share * get(qGodLocal, from, to) + centered - state);
      set(qGodNeighbor, from, to, share * get(qGodNeighbor, from, to) + centered + state);
      set(qCorrLocal, from, to, rusanovFactor * damping.planeLocal(to, from));
      set(qCorrNeighbor, from, to, rusanovFactor * damping.planeNeighbor(to, from));
    }
  }
}

/// Whether the materials `first` and `second` of the two sides of a face, with the largest wave
/// speeds `firstSpeed` and `secondSpeed`, have the same waves, so that the Rusanov flux at the face
/// is the one within one material.
bool sameWaves(const Material& first,
               double firstSpeed,
               const Material& second,
               double secondSpeed);

} // namespace seissol::model

#endif // SEISSOL_SRC_MODEL_RUSANOVDAMPING_H_
