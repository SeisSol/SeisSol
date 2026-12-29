// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_EXTRUSION_H_
#define SEISSOL_SRC_CORE_GEOMETRY_EXTRUSION_H_

#include "Core/Common/Constants.h"
#include "Core/Geometry/AbsorbingLayer.h"
#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/PUMLReader.h"

#include <PUML/DataHandle.h>
#include <PUML/Types.h>
#include <cstddef>
#include <optional>
#include <vector>

namespace seissol::geometry {

/// A mesh with more cells than the one it was made of (see extrude()); it is not generated yet.
struct ExtrudedMesh {
  PumlMesh mesh;
  PumlCellArrays arrays;
  /// the cell array of `mesh` with the vertices of the topology of every cell, if the topology is
  /// not the geometry
  std::optional<PUML::DataHandle<PUML::GlobalId>> topology;
};

/**
 * Puts a layer of cells in front of the absorbing boundary of a mesh: the faces of
 * FaceType::Outflow are drawn outwards, along their normals, by the thickness of the layer that
 * their tag has, if that is one of new cells (see AbsorbingLayer::extruded()). Where faces meet at
 * an edge or a corner of the mesh, the layer fills it (a box stays a box), also if it is thicker on
 * one of them; on a boundary that goes on smoothly, one thickness passes into the other within a
 * face. The prism that a face passes through gets cut into cells, three for each step (see
 * extrusionSteps()).
 *
 * The outer end of the layer takes the tag of the face it comes from. Where a boundary without a
 * layer, e.g. the free surface, or absorbing faces with a tag that has none, meets one with a
 * layer, it goes on along the layer with its tag; so do the two sides of a periodic mesh, whose
 * layers match as the sides do. The new cells have the group of the cell they stand on, and are
 * filed after those of the mesh, with ids that do not depend on the number of ranks. Where each
 * comes from is in PumlCellArrays::extruded. Above a curved face, the cells are as curved as the
 * face is.
 *
 * @param geometry the mesh of the geometry; generated, and not partitioned yet
 * @param topology the mesh of the topology, with the same cells; `geometry` itself if they agree
 * @param arrays the arrays of the cells of `geometry`
 * @param faceMap which kind of boundary the tag of a face stands for
 * @param layers the thickness of the layer by the tag of a face, and the cells it is made of
 *
 * It returns nothing if all layers are in the mesh itself. It stops the run if no face of the mesh
 * has a layer, or if the layer would fold over itself. Collective.
 */
std::optional<ExtrudedMesh>
    extrude(const PumlMesh& geometry,
            const PumlMesh& topology,
            const PumlCellArrays& arrays,
            const FaceMap& faceMap,
            const initializer::parameters::AbsorbingLayerParameters& layers);

/// What faces with a layer in front of them add up to.
struct LayerFaces {
  std::size_t count{};
  /// the thicknesses of the layer in front of each
  double thicknesses{};
  /// the lengths of the three edges of each
  double edges{};

  LayerFaces& operator+=(const LayerFaces& other) {
    count += other.count;
    thicknesses += other.thicknesses;
    edges += other.edges;
    return *this;
  }

  /// how many times as thick as the edges are long the layer is, on average
  [[nodiscard]] double aspect() const {
    return thicknesses / (edges / static_cast<double>(Face::NumVertices));
  }
};

/**
 * How deep in the layer (as a share of its thickness) the cells of an extrusion end, step by step:
 * the last one at 1. The layer is `aspect` times as thick as the edges of its faces are long (see
 * LayerFaces); without a number of cells in the parameters, the first step is about as high as the
 * faces are wide.
 */
std::vector<double>
    extrusionSteps(const initializer::parameters::AbsorbingLayerParameters& parameters,
                   double aspect);

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_EXTRUSION_H_
