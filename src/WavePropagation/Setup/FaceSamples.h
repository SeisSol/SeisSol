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
#include "GeneratedCode/operatorlayout.h"
#include "WavePropagation/Physics/Datastructures.h"
#include "WavePropagation/Physics/OperatorLayout.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <map>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace seissol::initializer {

/**
 * The material at the points the flux of the faces of the cells is integrated at, where a face
 * carries its flux at those points (NodalMaterial), for the cells of the configuration `Cfg`. It is
 * queried directly, each point pulled slightly into the cell it is asked for (see InwardPull), so
 * that the two sides of a face see the material of their own cells there.
 */
template <typename Cfg>
struct FaceSamplesOf {
  using MaterialT = seissol::model::MaterialOf<Cfg>;

  /// Per material file of the simulations, the material at the points of the faces of every queried
  /// cell, cell by cell, face by face.
  std::vector<std::vector<MaterialT>> flux;

  /// The same for some of the queried cells, at other points of their faces.
  struct AtOtherPoints {
    /// where among these cells a queried cell is
    std::unordered_map<std::size_t, std::size_t> cellOf;
    std::vector<std::vector<MaterialT>> flux;
  };

  /// The cells next to one of another configuration whose faces carry their flux at other points,
  /// as the ones of another order do, at the points of that cell: each side of the common face
  /// forms its flux at its own points, from the material of both sides there. By the number of
  /// points of a face, which tells the sets of points apart: those of an order are the same in
  /// every configuration, whatever its precision (see the codegen facerule.py).
  std::map<std::size_t, AtOtherPoints> atOtherPoints;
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

  /// The material of the cell at `position`, a cell of the configuration `Cfg`, on its face `side`,
  /// at the points at which the faces of the configuration `PointsCfg` carry their flux.
  template <typename Cfg, typename PointsCfg = Cfg>
  [[nodiscard]] const FaceSamplesOf<Cfg>::MaterialT* atFace(const StoragePosition& position,
                                                            std::size_t side) const {
    const auto cell = cellOf.at(position.color).at(position.cell);
    const auto file = fileOf.at(position.color).at(position.cell);
    const auto at = [&](const auto& flux, std::size_t sampledCell) {
      return &flux.at(file).at((sampledCell * Cell::NumFaces + side) * FluxFaceNodes<PointsCfg>);
    };
    if constexpr (FluxFaceNodes<PointsCfg> == FluxFaceNodes<Cfg>) {
      return at(of<Cfg>().flux, cell);
    } else {
      const auto& others = of<Cfg>().atOtherPoints.at(FluxFaceNodes<PointsCfg>);
      return at(others.flux, others.cellOf.at(cell));
    }
  }

  /// The material of a neighbor at the points of a face of a cell of the configuration `Cfg`. The
  /// neighbor is the cell at `position`, of the configuration `NeighborCfg`, and `relation` its
  /// side of the face and how the two sides are turned against each other
  /// (CellLocalInformation::faceRelations).
  ///
  /// The neighbor was asked for the material at those points inside its own cell, in the numbering
  /// its own parametrisation of the face gives them. The cell sees the face with the other
  /// parametrisation, so the values are renumbered into its ordering; then both give the same
  /// physical point at the same index, which is what the flux of a point is built from.
  template <typename Cfg, typename NeighborCfg>
  [[nodiscard]] auto ofNeighbor(const StoragePosition& position,
                                const std::array<std::uint8_t, 2>& relation) const
      -> std::array<typename FaceSamplesOf<NeighborCfg>::MaterialT, FluxFaceNodes<Cfg>> {
    const auto* samples = atFace<NeighborCfg, Cfg>(position, relation[0]);
    const auto& renumbering =
        generated::OperatorTables<Cfg>::FaceOrientationPermutations[relation[1]];
    std::array<typename FaceSamplesOf<NeighborCfg>::MaterialT, FluxFaceNodes<Cfg>> materials{};
    for (std::size_t node = 0; node < FluxFaceNodes<Cfg>; ++node) {
      materials[node] = samples[renumbering[node]];
    }
    return materials;
  }
};

} // namespace seissol::initializer

#endif // SEISSOL_SRC_WAVEPROPAGATION_SETUP_FACESAMPLES_H_
