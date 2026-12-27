// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-LicenseComments: Full text under /LICENSE and /LICENSES/
//
// SPDX-FileContributor: Author lists in /AUTHORS and /CITATION.cff

#ifndef SEISSOL_SRC_CORE_GEOMETRY_EXTRUSION_H_
#define SEISSOL_SRC_CORE_GEOMETRY_EXTRUSION_H_

#include "Core/Geometry/FaceMap.h"
#include "Core/Geometry/MeshParameters.h"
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
 * FaceType::Outflow are drawn outwards, along their normals, by the thickness of the layer. Where
 * faces meet at an edge or a corner of the mesh, the layer fills it (a box stays a box). The prism
 * that a face passes through gets cut into cells, three for each step (see extrusionSteps()).
 *
 * The outer end of the layer takes the tag of the face it comes from. Where another kind of
 * boundary, e.g. the free surface, meets the absorbing one, it goes on along the layer with its
 * tag; so do the two sides of a periodic mesh, whose layers match as the sides do. The new cells
 * have the group of the cell they stand on, and are filed after those of the mesh, with ids that do
 * not depend on the number of ranks. Where each comes from is in PumlCellArrays::extruded. Above a
 * curved face, the cells are as curved as the face is.
 *
 * @param geometry the mesh of the geometry; generated, and not partitioned yet
 * @param topology the mesh of the topology, with the same cells; `geometry` itself if they agree
 * @param arrays the arrays of the cells of `geometry`
 * @param faceMap which kind of boundary the tag of a face stands for
 * @param parameters the thickness of the layer, and the cells it is made of
 *
 * It stops the run if the mesh has no absorbing boundary, or if the layer would fold over itself.
 * Collective.
 */
ExtrudedMesh extrude(const PumlMesh& geometry,
                     const PumlMesh& topology,
                     const PumlCellArrays& arrays,
                     const FaceMap& faceMap,
                     const initializer::parameters::ExtrusionParameters& parameters);

/**
 * How deep in the layer (as a share of its thickness) the cells of an extrusion end, step by step,
 * on faces whose edges are `width` long on average: the last one at 1. Without a number of cells in
 * the parameters, the first step is about as high as the faces are wide.
 */
std::vector<double> extrusionSteps(const initializer::parameters::ExtrusionParameters& parameters,
                                   double width);

} // namespace seissol::geometry

#endif // SEISSOL_SRC_CORE_GEOMETRY_EXTRUSION_H_
