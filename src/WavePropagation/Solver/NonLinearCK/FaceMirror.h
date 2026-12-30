// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_FACEMIRROR_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_FACEMIRROR_H_

#include "Core/Common/Constants.h"
#include "Core/Common/Real.h"
#include "GeneratedCode/init.h"
#include "GeneratedCode/tensor.h"
#include "WavePropagation/Physics/Common.h"
#include "WavePropagation/Physics/Quantities.h"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>

namespace seissol::model {

/**
 * The state behind a face at the boundary of a damaged solid, as a mirror image of the one in front
 * of it: along the normal and each of the two tangents of the face, either the velocity has the
 * opposite sign and the traction the same one, or the other way round. So the flux between the two
 * finds no velocity at the face in this direction, which holds the solid, or no traction, which
 * lets it move freely.
 */
struct FaceMirror {
  /// Whether the solid is held along the normal and along each of the two tangents of the face: a
  /// free surface holds it nowhere, a plane of symmetry along the normal, a rigid wall everywhere.
  std::array<bool, Cell::Dim> held{};
};

/**
 * The mirror that a Dirichlet condition states at a face of a cell of the configuration `Cfg`, if
 * it is one: the condition makes the state behind the face `map` times the one in front of it, plus
 * `offset`, both in the coordinates of the face (see initializer::DirichletCondition). A mirror has
 * no offset, and its map is the identity, but for the sign of the velocity in the directions in
 * which the solid is held, and in the others for that of the strain between them and the normal,
 * which goes with the traction.
 */
template <typename Cfg>
std::optional<FaceMirror> mirrorOf(const Real<Cfg>* map, const Real<Cfg>* offset) {
  constexpr auto Groups = MaterialOf<Cfg>::PrimaryGroups;
  constexpr std::size_t Velocity = roleOffset(Groups, FaceRole::Velocity);
  constexpr std::size_t Strain = roleOffset(Groups, FaceRole::Traction);
  // what the rotation of a condition into the coordinates of the face may round
  constexpr double Tolerance = 1e2 * std::numeric_limits<Real<Cfg>>::epsilon();

  const auto entry = init::dirichletMap<Cfg>::view::create(map);
  FaceMirror mirror;
  std::array<double, totalExtent(Groups)> sign{};
  sign.fill(1);
  for (std::size_t direction = 0; direction < Cell::Dim; ++direction) {
    mirror.held[direction] = entry(Velocity + direction, Velocity + direction) < 0;
    sign[mirror.held[direction] ? Velocity + direction : Strain + SymTensor2Traction[direction]] =
        -1;
  }
  for (std::size_t i = 0; i < sign.size(); ++i) {
    for (std::size_t j = 0; j < sign.size(); ++j) {
      if (std::abs(entry(i, j) - (i == j ? sign[i] : 0.0)) > Tolerance) {
        return {};
      }
    }
  }
  for (std::size_t i = 0; i < tensor::dirichletOffset<Cfg>::size(); ++i) {
    if (offset[i] != 0) {
      return {};
    }
  }
  return mirror;
}

} // namespace seissol::model

#endif // SEISSOL_SRC_WAVEPROPAGATION_SOLVER_NONLINEARCK_FACEMIRROR_H_
