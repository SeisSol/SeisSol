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
#include <tuple>
#include <vector>

namespace seissol::initializer {

/**
 * The material at the points the flux of the faces of the cells is integrated at, where a face
 * carries its flux at those points (NodalFlux), for the cells of the configuration `Cfg`. It is
 * queried directly, each point pulled slightly into the cell it is asked for (see InwardPull), so
 * that the two sides of a face see the material of their own cells there.
 */
template <typename Cfg>
struct FaceSamplesOf {
  using MaterialT = seissol::model::MaterialOf<Cfg>;

  /// Per material file of the simulations, the material at the points of the faces of every queried
  /// cell, cell by cell, face by face.
  std::vector<std::vector<MaterialT>> flux;
};

/// The face samples of every configuration of the build.
template <typename... Cfgs>
struct FaceSamplesOfAll {
  std::tuple<FaceSamplesOf<Cfgs>...> samples;
};

/**
 * The material at the points the flux of the faces is integrated at, for the cells of every
 * configuration (FaceSamplesOf), and where each cell of the storage finds its own. Held only while
 * the operators of the faces are set up.
 */
struct FaceSamples {
  FaceSamplesOfAll<SEISSOL_CONFIG_TYPES> perConfig;

  /// Per layer of the storage and cell of the layer, ghost cells included: which queried cell it
  /// is, and which material file its copy of the cells takes.
  std::vector<std::vector<std::size_t>> cellOf;
  std::vector<std::vector<std::size_t>> fileOf;

  template <typename Cfg>
  [[nodiscard]] FaceSamplesOf<Cfg>& of() {
    return std::get<FaceSamplesOf<Cfg>>(perConfig.samples);
  }
  template <typename Cfg>
  [[nodiscard]] const FaceSamplesOf<Cfg>& of() const {
    return std::get<FaceSamplesOf<Cfg>>(perConfig.samples);
  }

  /// The material at the points of the face `side` of the cell at `position`, a cell of the
  /// configuration `Cfg`.
  template <typename Cfg>
  [[nodiscard]] const FaceSamplesOf<Cfg>::MaterialT* atFace(const StoragePosition& position,
                                                            std::size_t side) const {
    const auto cell = cellOf.at(position.color).at(position.cell);
    const auto file = fileOf.at(position.color).at(position.cell);
    return &of<Cfg>().flux.at(file).at((cell * Cell::NumFaces + side) * FluxFaceNodes<Cfg>);
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESAMPLES_H_
