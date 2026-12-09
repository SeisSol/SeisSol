// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESAMPLES_H_
#define SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESAMPLES_H_

#include "Core/Common/Constants.h"
#include "Core/Memory/Tree/Backmap.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <cstddef>
#include <vector>

namespace seissol::initializer {

/**
 * The material at the points the flux of the faces of the cells is integrated at, where a face
 * carries its flux at those points (NodalFlux). It is queried directly, each point pulled slightly
 * into the cell it is asked for (see InwardPull), so that the two sides of a face see the material
 * of their own cells there. Held only while the operators of the faces are set up.
 *
 * The faces carry their flux at points only in a build of one configuration, the one of the tables
 * of the operators (OperatorLayoutConfig).
 */
struct FaceSamples {
  using MaterialT = seissol::model::MaterialOf<OperatorLayoutConfig>;

  /// Per material file of the simulations, the material at the points of the faces of every queried
  /// cell, cell by cell, face by face.
  std::vector<std::vector<MaterialT>> flux;

  /// Per layer of the storage and cell of the layer, ghost cells included: which queried cell it
  /// is, and which material file its copy of the cells takes.
  std::vector<std::vector<std::size_t>> cellOf;
  std::vector<std::vector<std::size_t>> fileOf;

  /// The material at the points of the face `side` of the cell at `position`.
  [[nodiscard]] const MaterialT* atFace(const StoragePosition& position, std::size_t side) const {
    const auto cell = cellOf.at(position.color).at(position.cell);
    const auto file = fileOf.at(position.color).at(position.cell);
    return &flux.at(file).at((cell * Cell::NumFaces + side) * FluxFaceNodes);
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESAMPLES_H_
